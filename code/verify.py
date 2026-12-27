"""Recompute all twenty proof checks. Use Python 3.9+ with assertions enabled.
--jobs N runs N programs at a time. --record writes the outputs to results/.
--compare checks the outputs against the saved ones in results/."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys, subprocess, argparse
if not __debug__: raise RuntimeError("Disable -O and PYTHONOPTIMIZE")
base=Path(__file__).resolve().parent
programs=['phase_extrema_audit','runenv','additional_regions','sign','audit_local',
          'cycle','unique','twenty_certificate','amplitudes','annual','annual_audit',
          'phase','phase_audit','six','capital_output','Six_matrix_audit','FourierAudit',
          'SpellLong','Spell38','IndependentSpell']
def check(script):
    run=subprocess.run([sys.executable,'-I','-B','-c',
        'import runpy,sys; sys.path.insert(0,sys.argv[1]); runpy.run_path(sys.argv[2],run_name="__main__")',
        str(base/'certificates'),str(base/'certificates'/(script+'.py'))],
        check=True,stdout=subprocess.PIPE,text=True)
    saved=base.parent/'results'/(script+'.txt')
    text='# python3 code/certificates/'+script+'.py\n'+run.stdout
    if args.record:saved.write_bytes(text.encode())
    if args.compare:assert saved.read_bytes().decode()==text,script
    print(script,run.stdout.splitlines()[-1],flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,default=1)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--record',action='store_true')
    mode.add_argument('--compare',action='store_true')
    args=parser.parse_args()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(check,programs))
    print("All twenty checks passed.")
