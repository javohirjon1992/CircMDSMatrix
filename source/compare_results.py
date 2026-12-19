import csv,sys,json
from pathlib import Path
p=Path(sys.argv[1]); ref=Path(__file__).parent/'reference'/'original_per_basis_minima_4_16.csv'
r={int(x['f_hex'],0):x for x in csv.DictReader(open(ref))}
a={int(x['f_hex'],0):x for x in csv.DictReader(open(p/'linear_certificates.csv'))}
b={int(x['f_hex'],0):x for x in csv.DictReader(open(p/'pair_benchmark.csv'))}
assert set(a)==set(b)==set(r)
for f,x in a.items():
 z=r[f]; y=b[f]
 assert int(x['c2'])==int(y['c_linear'])==int(y['c_sorted'])==int(y['c_old'])==int(z['c2'])
 assert int(x['W'])==int(y['W'])==int(z['Sigma_min'])
 assert int(x['margin'])>0
assert len(a)==8795
print('PASS: all 8795 new certificates agree with previous certificates and both pair kernels')
