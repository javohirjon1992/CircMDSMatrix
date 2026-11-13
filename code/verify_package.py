#!/usr/bin/env python3
"""Portable verification, without hardware synthesis or external SLP tools.
Run from any directory: python3 code/verify_package.py [--full]
Outputs go to verification_run/, never overwrite archived data.
"""
from pathlib import Path
import csv, json, re, subprocess, sys, shutil
from linmap import SELECTED,build,binary_rows,parse_kranz,parse_xiang,parse_verilog,verify_program,mat_inverse
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'verification_run';OUT.mkdir(exist_ok=True)
CODE=ROOT/'code';DATA=ROOT/'data'
report={'slp':[], 'rtl':[], 'comparisons':{}}
if (OUT/'verification.json').exists():
    report['comparisons']=json.loads((OUT/'verification.json').read_text()).get('comparisons',{})
def run(args, log):
    with (OUT/log).open('w') as f:
        subprocess.run([str(x) for x in args],stdout=f,stderr=subprocess.STDOUT,check=True)
for name,(field,family,row) in SELECTED.items():
    rows=binary_rows(build(family,row),field)
    targets=[(DATA/'slp/best'/f'{name}.slp',parse_kranz)]
    targets += [(DATA/'slp/paar'/f'paar_best_{name}_fwd.slp',parse_kranz)]
    targets += [(p,parse_kranz) for p in sorted((DATA/'slp/bp').glob(f'{name}_s*.txt'))]
    targets += [(p,parse_xiang) for p in sorted((DATA/'slp/xiang').rglob(f'{name}.out'))]
    for p,parser in targets:
        ins,outs=parser(p.read_text(),rows)
        count,depth=verify_program(ins,outs,rows)
        report['slp'].append({'file':str(p.relative_to(ROOT)), 'xor':count,'depth':depth})
    inverse_rows=binary_rows(mat_inverse(build(family,row),field),field)
    p=DATA/'slp/paar'/f'paar_best_{name}_inv.slp'
    ins,outs=parse_kranz(p.read_text(),inverse_rows)
    count,depth=verify_program(ins,outs,inverse_rows)
    report['slp'].append({'file':str(p.relative_to(ROOT)), 'xor':count,'depth':depth})
    ident=name.lower().replace('-','_')
    p=DATA/'rtl'/f'{ident}_fwd_slp.v'
    ins,outs=parse_verilog(p.read_text())
    count,depth=verify_program(ins,outs,rows)
    report['rtl'].append({'file':str(p.relative_to(ROOT)), 'xor':count,'depth':depth})
# Symbolic certificate regeneration.
run([sys.executable,CODE/'symbolic_minors.py',OUT/'symbolic'],'symbolic.log')
for name in ['minors_69.csv','minors_summary.json']:
    assert (OUT/'symbolic'/name).read_bytes()==(DATA/'symbolic'/name).read_bytes(),name
report['comparisons']['symbolic']='byte-identical'
if '--full' in sys.argv:
    if not shutil.which('gcc'): raise RuntimeError('GCC is required for --full')
    run(['gcc','-O2','-std=c11','-o',OUT/'census_program',CODE/'census.c'],'compile_census.log')
    (OUT/'census').mkdir(exist_ok=True)
    run([OUT/'census_program',OUT/'census'],'census.log')
    for p in (DATA/'census').glob('*.csv'):
        assert p.read_bytes()==(OUT/'census'/p.name).read_bytes(),p.name
    report['comparisons']['census']='all five CSV files byte-identical'
    run([sys.executable,CODE/'field_checks.py',OUT/'census',OUT/'field_checks.json'],'field_checks.log')
    assert json.loads((OUT/'field_checks.json').read_text())==json.loads((DATA/'field_checks.json').read_text())
    report['comparisons']['independent_python']='JSON-equivalent'
    for name in ['active_sbox','aes_like']:
        run(['gcc','-O2','-o',OUT/name,CODE/f'{name}.c'],f'compile_{name}.log')
        run([OUT/name]+(['10000'] if name=='aes_like' else []),f'{name}.log')
    run([sys.executable,CODE/'related_diff.py',OUT/'related_differentials.json'],'related_diff.log')
    assert json.loads((OUT/'related_differentials.json').read_text())==json.loads((DATA/'security/related_differentials.json').read_text())
    report['comparisons']['related_differentials']='JSON-equivalent'
(OUT/'verification.json').write_text(json.dumps(report,indent=2))
with (OUT/'verified_slp_counts.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['file','xor','depth']);w.writeheader();w.writerows(report['slp']+report['rtl'])
print(json.dumps({'verified_slp':len(report['slp']), 'verified_rtl':len(report['rtl']),**report['comparisons']},indent=2))
