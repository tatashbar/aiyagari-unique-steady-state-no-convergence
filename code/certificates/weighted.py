"""Persistence-sensitive return ceilings. Standard library only; use without -O."""
from fractions import Fraction as Q
from math import comb
import json
from pathlib import Path
if not __debug__:raise RuntimeError('enable assertions')
N=6
pi=[Q(comb(N,i),2**N) for i in range(N+1)]
e=[Q(18,13)**i for i in range(N+1)]
def dot(a,b):
    assert len(a)==len(b)
    return sum(x*y for x,y in zip(a,b))
e=[x/dot(e,pi) for x in e]
P=[[Q(0)]*(N+1) for _ in pi]
for i,row in enumerate(P):
    for j in range(i+1):
        for k in range(N-i+1):
            row[j+k]+=Q(comb(i,j)*comb(N-i,k)*19**(j+N-i-k),20**N)
    assert sum(row)==1 and min(row)>0
assert [dot(pi,col) for col in zip(*P)]==pi and dot(pi,e)==1
def rows():
    # beta lower, share upper, depreciation lower (basis points), g lower, min net return upper (bp)
    for B,A,d,caps in [
            (9400,2500,1200,[590,495,380,260,155]),
            (9600,3600,800,[400,365,325,285,245]),
            (9800,2500,1200,[170,105,30,-50,-115]),
            (9900,3600,800,[99,93,85,75,66])]:
        for g,r in enumerate(caps,1):
            yield B,A,d,g,r
    for B,A,d,g in [(9900,3000,1200,3),(9880,2500,1100,3),(9800,2700,1100,4),
                    (9850,3000,1100,4),(9900,3200,1100,4),(9750,2700,1100,5),
                    (9800,3000,1100,5),(9850,3200,1100,5),(9900,3500,1200,5)]:
        yield B,A,d,g,0
def check(row,wit):
    B,A,d,g,r=row
    B,A,d,r=[Q(k,10000) for k in (B,A,d,r)]
    X,D=([Q(v,10**9) for v in vec] for vec in wit)
    assert len(X)==len(D)==len(pi) and min(X)>0
    assert all(left>right for left,right in zip(D,D[1:]))
    y=[x**g for x in X]
    for i,x in enumerate(X):
        assert max(0,x**(g+1)-D[i])**g<B*(1+r)*dot(P[i],y)**(g+1)
    m=dot(pi,[a*b for a,b in zip(e,D)])
    assert m<0 and -d<r<1/B-1
    return max((1-A)/A*(s+d)*m+(1+s)*dot(p,D)-k for p,k in zip(P,D) for s in (r,1/B-1))
if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('weighted.json').read_text())
    assert len(data)==len(list(rows()))
    for row,wit in zip(rows(),data):
        t=check(row,wit)
        assert t<0,row
        print(*row,'margin in billionths >=',(-t*10**9).__floor__())
    print('PASS weighted Euler return ceilings')
