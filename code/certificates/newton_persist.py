"""Independent check of persistence witnesses by integer Newton interpolation."""
from pathlib import Path
from json import loads
from math import factorial
from collections import Counter
if not __debug__:raise RuntimeError("run with assertions enabled")
def positive(values):
    # Recover n! times the power coefficients in u from values at 0,...,n.
    n=len(values)-1
    coeff=[0]*(n+1)
    basis=[1]
    for k in range(n+1):
        a=factorial(n)//factorial(k)*values[0]
        for j,b in enumerate(basis):
            coeff[j]+=a*b
        values=[y-x for x,y in zip(values,values[1:])]
        basis=[x-k*y for x,y in zip([0]+basis,basis+[0])]
    assert min(coeff)>0
def run():
    data=loads(Path(__file__).with_name('persist.json').read_text())
    assert len(data)==51
    count=[bin(i).count('1') for i in range(64)]
    w=Counter(count)
    W=[w[j]*18**j*13**(6-j) for j in range(7)]
    for X,D in data:
        assert len(X)==len(D)==7 and min(X)>0
        assert all(x>y for x,y in zip(D,D[1:]))
        assert sum(x*y for x,y in zip(W,D))<0
    # Full six-bit conditional distribution for one representative per count.
    pairs=[Counter((count[x^y],count[y]) for y in range(64)) for x in (0,1,3,7,15,31,63)]
    for k in range(50):
        polynomials=[[] for _ in range(21)]
        for u in range(51):
            # rho=(900+k+u/(1+u))/1000; X,D in units of 1/(10^9*(1+u)).
            d=1+u
            X,D=[[x+u*y for x,y in zip(v,w)] for v,w in zip(data[k],data[k+1])]
            r=(900+k)*d+u
            denom=(2000*d)**6
            mass=sum(x*y for x,y in zip(W,D))
            for i,p in enumerate(pairs):
                row=[0]*7
                for (changes,j),mult in p.items():
                    row[j]+=mult*(1000*d-r)**changes*(1000*d+r)**(6-changes)
                assert sum(row)==denom
                fourth=sum(y*x**4 for y,x in zip(row,X))
                term=X[i]**5-D[i]*(10**9*d)**4
                polynomials[i].append(49*fourth**5-50*denom**5*term**4)
                if u<=7:
                    pd=sum(a*b for a,b in zip(row,D))
                    for col,R in enumerate((49,50)):
                        polynomials[7*(col+1)+i].append(
                            2700*sum(W)*(49*denom*D[i]-R*pd)
                            -73*(100*R-89*49)*denom*mass)
        for p in polynomials:positive(p)
    print('PASS: 350 degree-50 and 700 degree-7 polynomial checks via Newton interpolation')
if __name__=='__main__':run()
