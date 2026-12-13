"""Reproducibly choose numerical targets and obtain a nearby open box."""
import hashlib
from pathlib import Path
import subprocess
from run import make_groups
R=Path(__file__).resolve().parent
def main():
    words=(R/'output/after40.txt').read_text().splitlines()
    words=sorted(words,key=lambda w:hashlib.sha256(('stage45 fit '+w).encode()).digest())[:5000]
    groups=make_groups(words)
    plan=R/'output/fit.plan'
    plan.write_text(''.join(f'{t} {w} {m}\n' for t,rows in sorted(groups.items()) for w,m in rows))
    with (R/'output/fit_seeds.txt').open('w') as stream, (R/'output/fit_seed.log').open('w') as log:
        subprocess.run([R/'seed_cover',plan,'30',R/'output/fit_unexpected.txt','search'],stdout=stream,stderr=log,check=True)
    assert not (R/'output/fit_unexpected.txt').read_text().strip()
    print('Target boxes:',len(words),flush=True)
if __name__=='__main__':main()
