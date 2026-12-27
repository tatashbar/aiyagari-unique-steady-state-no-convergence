"""Independent certificate cross-check on the original six-bit state space."""
import itertools,json
from pathlib import Path
from fractions import Fraction as F
if not __debug__:raise RuntimeError('assertions required')
states=list(itertools.product((0,1),repeat=6))
cnt=list(map(sum,states))
weights=[18**i*13**(6-i) for i in cnt]
trans=[]
for x in states:
    row=[19**sum(a==b for a,b in zip(x,y)) for y in states]
    assert sum(row)==20**6
    trans.append(row)
for k,row in enumerate(trans):
    assert [r[k] for r in trans]==row
    assert 10*sum(d*(j-3) for d,j in zip(row,cnt))==9*(cnt[k]-3)*20**6
def trial(inputs,cert):
    B,A,d,g,l=inputs
    X,D=cert
    assert len(X)==len(D)==7 and min(X)>0
    assert all(D[j]>D[j+1] for j in range(6))
    XX=[X[i] for i in cnt]
    DD=[D[i] for i in cnt]
    ww=F(sum(w*b for w,b in zip(weights,DD)),sum(weights))
    assert ww<0
    ratios=[]
    for i,row in enumerate(trans):
        U=max(0,XX[i]**(g+1)-DD[i]*(10**9)**g)
        # Raise both sides to g and clear powers of 10^9 and state probabilities
        assert U**g * 10**8 * 20**(6*(g+1))< B*(10000+l)*sum(t*x**g for t,x in zip(row,XX))**(g+1)
        E=F(sum(t*b for t,b in zip(row,DD)),20**6)
        for R in (F(10000+l,10000),F(10000,B)):
            q=F(10000-A,A)*(R-1+F(d,10000))
            assert q>0
            ratios.append((DD[i]-R*E)-ww*q)
    assert min(ratios)>3000
def run():
    witnesses=json.loads(Path(__file__).with_name('weighted.json').read_text())
    assert len(witnesses)==29
    rows=[(9400,2500,1200,[590,495,380,260,155]),(9600,3600,800,[400,365,325,285,245]),
          (9800,2500,1200,[170,105,30,-50,-115]),(9900,3600,800,[99,93,85,75,66])]
    cases=[(b,a,d,i+1,c) for b,a,d,caps in rows for i,c in enumerate(caps)]
    cases.extend([(9900,3000,1200,3,0),(9880,2500,1100,3,0),(9800,2700,1100,4,0),
                  (9850,3000,1100,4,0),(9900,3200,1100,4,0),(9750,2700,1100,5,0),
                  (9800,3000,1100,5,0),(9850,3200,1100,5,0),(9900,3500,1200,5,0)])
    assert len(cases)==len(witnesses)
    for case,wit in zip(cases,witnesses):trial(case,wit)
    print('PASS 29 earnings-weighted witnesses across 64 states, margin > 3 millionths')
if __name__=='__main__':run()
