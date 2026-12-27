"""Exact positive-interest obstruction for a range of persistence values."""
from math import comb
from pathlib import Path
import json
if not __debug__:raise RuntimeError('assertions required')
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def add(a,b):
    c=[0]*max(len(a),len(b))
    for i,x in enumerate(a):c[i]+=x
    for i,x in enumerate(b):c[i]+=x
    return c
def power(a,n):
    v=[1]
    for i in range(n):v=mul(v,a)
    return v
def scale(a,k):return [k*x for x in a]
def positive(a):
    n=len(a)-1
    return all(sum(a[j]*comb(n-j,i-j) for j in range(i+1))>0 for i in range(n+1))
def check(r,w1,w2):
    X,D=([[a,b-a] for a,b in zip(l,h)] for l,h in zip(w1,w2))
    assert len(X)==len(D)==7 and all(positive(x) for x in X)
    assert all(positive(add(u,scale(v,-1))) for u,v in zip(D,D[1:]))
    T=2000;W=31**6
    m=[sum(comb(6,i)*18**i*13**(6-i)*d[j] for i,d in enumerate(D)) for j in range(2)]
    assert positive(scale(m,-1))
    for i in range(7):
        t=[0];u=[0]
        for j in range(i+1):
            for k in range(7-i):
                P=scale(mul(power([1000+r,1],j+6-i-k),power([1000-r,-1],i-j+k)),comb(i,j)*comb(6-i,k))
                t=add(t,mul(P,power(X[j+k],4)))
                u=add(u,mul(P,D[j+k]))
        h=add(power(X[i],5),scale(D[i],-10**36))
        assert positive(add(scale(power(t,5),98),scale(power(h,4),-100*T**30)))
        for R in (98,100):
            F=add(scale(m,73*(100*R-89*98)*T**6),scale(add(scale(u,R),scale(D[i],-98*T**6)),27*100*W))
            assert positive(scale(F,-1))
def verify():
    data=json.loads(Path(__file__).with_name('persist.json').read_text())
    assert len(data)==51
    for i in range(50):check(900+i,data[i],data[i+1])
    print('PASS log persistence [.90,.95], beta>=.98, alpha<=.27, delta>=.11, gamma>=4')
if __name__=='__main__':verify()
