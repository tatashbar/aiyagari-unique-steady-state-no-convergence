"""Recompute six-year affine certificates by evaluating each row on basis inputs.
Place next to six.py and six.json, and use unoptimized Python.
"""
from itertools import product
import json
import six
from phase import Q
if not __debug__:raise RuntimeError
rows=list(six.patterns())
patterns=set()
for r in range(1,6):
    for s in product([-1,1],repeat=6):
        if (s[0],s[1],s[r],s[(r+1)%6])!=(-1,1,1,-1):continue
        for i,j in product(range(6),repeat=2):
            if s[i]==1 and s[j]==-1:patterns.add((r,s,i,j))
assert patterns==set(rows) and len(patterns)==len(rows)==230
def values(case,C,inp):
    k,w,u=inp[:6],inp[6:12],inp[12:]
    r,s,i,j=case
    P,V,W,L,H,A,B,E=C
    T=10**8
    z=[k[q]-k[q-1] for q in range(6)]
    out=[k[0]*T,(1-k[r])*T]
    for t in range(6):
        y=(t+1)%6
        d=s[t]*z[t]
        a=u[y]-u[t]
        out.extend([-T*d,T*(z[t]-z[i]),T*(z[j]-z[t]),T*(s[t]*w[t]-d),H*d-T*s[t]*w[t],
        T*a-P*d+V*z[j]-W*k[t]-L*(1-k[t]),T*(a+w[t]-w[y])-P*d-V*z[i]-W*(1-k[t])-L*k[t],
        T*z[y]-(B if s[t]==1 else A)*z[t]-E])
    return out
groups=json.loads(six.path.read_text())
cuts=list(map(Q,['1','1.25','1.5','1.75','2','3']))
count=0
for g,G in zip(cuts,cuts[1:]):
    cells=list(six.bounds(g,G))
    while cells:
        n,comb=groups[count]
        assert 0<n<=len(cells)
        C=six.envelope(cells[:n])
        for cell in cells[:n]:
            assert all((C[q]-10**8*a)*(-1 if q in [4,5] else 1)>=0 for q,a in enumerate(cell))
        cells=cells[n:]
        assert len(comb)==230
        for case,weights in zip(rows,comb):
            def eval_at(x):
                v=values(case,C,x)
                return sum(v[i]*a for i,a in weights)
            assert all(a>=0 and 0<=i<50 for i,a in weights)
            base=eval_at([0]*18)
            low=base
            for j in range(18):
                delta=eval_at([int(i==j) for i in range(18)])-base
                low+=min(delta*(0 if j<6 or j>=12 else -1),delta*(1 if j<12 else 24))
            assert low>0
        count+=1
assert count==len(groups)
print('PASS',count*230,'independent affine row combinations')
