"""Recompute all proof checks: 37 programs in certificates/ and 11 runs in four_state/.
Use Python 3.11+ with assertions enabled. g++ with C++17 is needed for the seven
programs with a C++ kernel, SymPy for two programs in four_state/.
--jobs N runs N programs at a time. --record writes the outputs to results/.
--compare checks the outputs against the saved ones in results/.
--part certificates or --part four_state runs one group only."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys, subprocess, argparse
if not __debug__: raise RuntimeError("Disable -O and PYTHONOPTIMIZE")
base=Path(__file__).resolve().parent
programs=['check10','moving','seventeen','runenv','phase_extrema_audit','duration',
          'additional_regions','further','check5','phase','lag','capital_output',
          'sign','audit_local','cycle','unique','twenty_certificate','amplitudes',
          'annual','annual_audit','phase_audit','six','Six_matrix_audit','FourierAudit',
          'SpellLong','Spell38','IndependentSpell','sixcheck','long4','slowcheck','order',
          'weighted','weighted_audit','persist','newton_persist','predictor','predcheck']
fixture='exact_spell_large_independent.json'
four=[('first_cycle/verify_finite_cycle','--self-test'),
      ('first_cycle/verify_finite_cycle',fixture,'--summary'),
      ('first_cycle/rebuild_main_certificate',),
      ('first_cycle/exact_spell_jacobian',fixture),
      ('first_cycle/exact_stationary_uniqueness',fixture),
      ('partition_check/independent_large_cycle_audit',),
      ('partition_check/stationary_partition_descartes',),
      ('stationary_check/stationary_unique_large',),
      ('sign_check/spell_sign_audit',),
      ('four',),('second',)]
jobs=[('certificates/'+p,) for p in programs]
def check(job):
    script,*options=job
    path=base/(script+'.py')
    values=[str(path.parent/x) if x==fixture else x for x in options]
    run=subprocess.run([sys.executable,'-I','-B','-c',
        'import runpy,sys; p=sys.argv[1]; sys.argv=sys.argv[1:]; sys.path.insert(0,p.replace(chr(92),"/").rpartition("/")[0]); runpy.run_path(p,run_name="__main__")',
        str(path),*values],
        check=True,stdout=subprocess.PIPE,text=True)
    name=path.stem
    if script.startswith('four_state/'):name='four_state_'+path.stem+('_self_test' if '--self-test' in options else '')
    saved=base.parent/'results'/(name+'.txt')
    shown=['code/'+script.rpartition('/')[0]+'/'+x if x==fixture else x for x in options]
    text='# '+' '.join(['python3 code/'+script+'.py',*shown])+'\n'+run.stdout
    if args.record:saved.write_bytes(text.encode())
    if args.compare:assert saved.read_bytes().decode()==text,script
    print(name,run.stdout.splitlines()[-1],flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--part',choices=['certificates','four_state','all'],default='all')
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--record',action='store_true')
    mode.add_argument('--compare',action='store_true')
    args=parser.parse_args()
    four=[('four_state/'+x[0],*x[1:]) for x in four]
    todo=(jobs if args.part!='four_state' else [])+(four if args.part!='certificates' else [])
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(check,todo))
    print("All "+str(len(todo))+" checks passed.")
