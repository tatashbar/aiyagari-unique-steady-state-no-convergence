"""Exact Bernstein positivity check for the local deterministic-spell theorem."""
from fractions import Fraction as F
from math import comb, lcm
from itertools import product
if not __debug__: raise RuntimeError("enable assertions")
zero=(0,0,0,0)

class Poly(dict):
    def __neg__(self):return Poly((i,-c) for i,c in self.items())
    def __add__(self,other):
        ans=Poly(self)
        for i,c in cast(other).items():
            ans[i]=ans.get(i,0)+c
        return ans
    __radd__=__add__
    def __sub__(self,other):return self+(-other)
    def __rsub__(self,other):return (-self)+other
    def __mul__(self,other):
        ans=Poly()
        for i,c in self.items():
            for j,d in cast(other).items():
                k=tuple(a+b for a,b in zip(i,j))
                ans[k]=ans.get(k,0)+c*d
        return ans
    __rmul__=__mul__
    def __pow__(self,n):
        assert n>=0
        ans=cast(1)
        for _ in range(n):ans=ans*self
        return ans

def cast(x):return x if isinstance(x,Poly) else Poly({zero:F(x)})
def linear(i,a,b):
    x=Poly({tuple(int(j==i) for j in range(4)):F(1)})
    return F(a)+(F(b)-F(a))*x

def bernstein(p):
    scale=lcm(*(c.denominator for c in p.values()))
    p={i:int(c*scale) for i,c in p.items()}
    degrees=[max(k) for k in zip(*p)]
    for axis,n in enumerate(degrees):
        q={}
        for i,c in p.items():
            for k in range(i[axis],n+1):
                j=i[:axis]+(k,)+i[axis+1:]
                q[j]=q.get(j,0)+c*comb(n-i[axis],k-i[axis])
        p=q
    for i in product(*(range(n+1) for n in degrees)):
        assert p.get(i,0)>=0
        if i[2]==degrees[2]:assert p.get(i,0)>0
    print("verified",degrees,len(p),sum(c>0 for c in p.values()))

A=linear(0,".25",".4")
D=linear(1,".04",".12")
R=linear(2,"1","50/47")
# phi0 is the constant in the linearized clearing target z-1+(1-alpha)*delta.
r=R-1;u=A*R;phi=(1-A)*(r+D);phi0=(1-A)*D;psi=F(5,19)*phi
t=linear(3,"0","1")
for k,a in enumerate([t*r*r*F(1,3),r*r*F(1,3)+t*F(".052")]):
    U=phi*psi+2*a*u*(psi+u)-r*u*(phi-psi)
    N=phi0*psi+psi*r+2*a*u*R-u*phi0*r
    W=u*(phi-psi)*(2*a*R+r*r)
    B=(r+a)*U+W
    quadratic=2*(N-U)*(N*r*r+a*(2-a)*U)-(B-r*N+N*r*r*F(1,2))**2
    if not k:
        bernstein(N)
        bernstein(B)
        bernstein(a*U+B)
        bernstein(N+R*U)
        bernstein(quadratic)
        bernstein(4*(N-U)*(N*r*r*F(1,2)+U*a)-(N*(r-r*r*F(1,2))-B)**2)
        bernstein(F(8,3)*(2-a)*(a*U+B)*N-r*((2-a)*U-B)**2)
    else:
        bernstein(U)
        bernstein(quadratic)
print('PASS local spell result for every fixed period through curvature 3.8')
