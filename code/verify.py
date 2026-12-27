"""Run all proof checks. Use Python 3.9+ with assertions enabled.
With --record the outputs are written to results/."""
from pathlib import Path
import sys, subprocess, os
if not __debug__: raise RuntimeError("Disable -O and PYTHONOPTIMIZE")
base=Path(__file__).resolve().parent
for script in ['sign','audit_local','cycle','unique','twenty_certificate','amplitudes']:
    run=subprocess.run([sys.executable,'-I','-B','-c',
        'import runpy,sys; sys.path.insert(0,sys.argv[1]); runpy.run_path(sys.argv[2],run_name="__main__")',
        str(base/'certificates'),str(base/'certificates'/(script+'.py'))],
        check=True,stdout=subprocess.PIPE,text=True)
    print(script,run.stdout.splitlines()[-1])
    if '--record' in sys.argv:
        (base.parent/'results'/(script+'.txt')).write_bytes(
            ('# python3 code/certificates/'+script+'.py\n'+run.stdout).encode())
print("All six checks passed.")
