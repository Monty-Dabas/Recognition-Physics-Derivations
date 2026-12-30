#!/usr/bin/env python3
"""Skip only legacy R16–45 runtime replay for independently tested additive GPIC packets."""
import argparse
import os
import re
import subprocess
from pathlib import Path

NAV = {"README.md", "02-relational-response/README.md"}
PACKET = re.compile(r"04-operator-evolution/(gpic-[a-z0-9-]+)/(verify\.py|CERTIFICATE\.json)")
PROOF = re.compile(r"02-relational-response/NATIVE_[A-Z0-9_]+\.md")
WORKFLOW = re.compile(r"\.github/workflows/(gpic-[a-z0-9-]+)\.yml")

def full_replay(changes, read_text):
    """Any unknown, existing scientific file edit, deleted path or config edit => full."""
    if not changes:
        return True
    packets, proofs, workflows = {}, set(), {}
    for status, path in changes:
        if path in NAV and status in {"A", "M"}:
            continue
        if status != "A":
            return True
        packet = PACKET.fullmatch(path)
        workflow = WORKFLOW.fullmatch(path)
        if packet:
            packets.setdefault(packet[1], set()).add(packet[2])
        elif PROOF.fullmatch(path):
            proofs.add(path)
        elif workflow:
            workflows[workflow[1]] = path
        else:
            return True
    if not packets and not proofs and not workflows:
        return False  # navigation only (not frozen evidence)
    if not packets or not proofs or set(packets) != set(workflows):
        return True
    if any(files != {"verify.py", "CERTIFICATE.json"} for files in packets.values()):
        return True
    # Require declared independently scoped proof, certificate directory,
    # and both replay modes in the actual new workflow. New files cannot
    # alter a frozen R1–R46 registered source. This is scope classification,
    # not a test pass: the new workflow must itself run successfully.
    covered = set()
    for name, path in workflows.items():
        text = read_text(path)
        verifier = "04-operator-evolution/" + name + "/verify.py"
        if not all(t in text for t in ("pull_request:", "push:", "python -IB "+verifier+" --check",
                                       "python -OIB "+verifier+" --check", "04-operator-evolution/"+name+"/**")):
            return True
        covered.update(proof for proof in proofs if proof in text)
    return covered != proofs

def changes_from(base):
    if not re.fullmatch(r"[0-9a-f]{40}", base) or base == "0"*40:
        raise ValueError("missing exact comparison base")
    subprocess.run(["git", "merge-base", "--is-ancestor", base, "HEAD"], check=True)
    data = subprocess.check_output(["git", "diff", "--no-renames", "--name-status", "-z", base, "HEAD", "--"])
    pieces = data.decode("utf-8", "strict").split("\0")
    if pieces[-1] != "" or (len(pieces)-1)%2:
        raise ValueError("malformed name-status")
    return list(zip(pieces[:-1:2], pieces[1:-1:2]))

def self_test():
    proof="02-relational-response/NATIVE_NEW_DIRECTION.md"
    wf=".github/workflows/gpic-test.yml"
    v="04-operator-evolution/gpic-test/verify.py"
    c="04-operator-evolution/gpic-test/CERTIFICATE.json"
    text="pull_request:\npush:\n"+proof+"\n04-operator-evolution/gpic-test/**\npython -IB "+v+" --check\npython -OIB "+v+" --check\n"
    four=[("A",p) for p in (proof,wf,v,c)]
    cases=[
        ([],True),([("M","README.md")],False),
        (four,False),(four+[("M","02-relational-response/README.md")],False),
        (four+[("M","04-operator-evolution/R35_VERIFICATION.json")],True),
        (four+[("M",".github/workflows/certificates.yml")],True),
        (four+[("M",".github/scripts/native_replay_scope.py")],True),
        (four+[("D","README.md")],True),
        ([("M",v)],True),(four[:-1],True),
        ([("A",proof)],True),(four+[("A","unrelated.md")],True),
        (four+[("A","04-operator-evolution/gpic-test/extra.py")],True),
    ]
    for row,expected in cases:
        if full_replay(row,lambda p:text)!=expected:raise RuntimeError((row,expected))
    for bad in [text.replace("python -OIB","python -IB"),text.replace(proof,"other"),text.replace("pull_request:","")]:
        if not full_replay(four,lambda p:bad):raise RuntimeError("incomplete dedicated workflow skipped legacy")
    print(f"Native scope policy: {len(cases)+3} exact classification controls passed")

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    event=os.environ.get("GITHUB_EVENT_NAME","")
    full=True
    if event in {"pull_request","push"}:
        try:
            base=os.environ.get("PR_BASE_SHA" if event=="pull_request" else "PUSH_BEFORE_SHA","")
            changes=changes_from(base)
            print("Audited changed paths:",len(changes))
            for status,path in changes:print(status,repr(path))
            full=full_replay(changes,lambda p:Path(p).read_text(encoding="utf-8"))
        except (OSError,ValueError,subprocess.CalledProcessError) as e:
            print("Uncertain scope; retaining full native regression:",e)
    print("Executing full historical replay." if full else "Historical R16–R45 runtime replay not applicable: navigation-only or additive independently checked GPIC scope. No legacy replay claimed.")
    with Path(os.environ["GITHUB_OUTPUT"]).open("a",encoding="utf-8") as f:
        f.write("full_replay="+str(full).lower()+"\n")

if __name__=="__main__":main()
