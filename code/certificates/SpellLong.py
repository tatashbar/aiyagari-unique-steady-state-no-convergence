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

def bernstein(p,threshold=0):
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
        assert p.get(i,0)>=0,(degrees,i)
        if i[2]>=threshold:assert p.get(i,0)>0,(degrees,i)
    print("verified",degrees,len(p))
A=linear(0,".25",".4")
D=linear(1,".04",".12")
R=linear(2,"1","50/47")
a=linear(3,".00163",".052")
# phi0 is the constant in the linearized clearing target z-1+(1-alpha)*delta.
r=R-1;u=A*R;phi=(1-A)*(r+D);phi0=(1-A)*D;psi=F(1,5)*phi
U=phi*psi+2*a*u*(psi+u)-r*u*(phi-psi)
N=phi0*psi+psi*r+2*a*u*R-u*phi0*r
W=u*(phi-psi)*(2*a*R+r*r)
M=U*(r+a)+W-r*N*R**7
bernstein(U)
bernstein(a*(2-a)*((N*R**7*(1-7*r))**2-U**2)-M**2)
x=F("3.14159")/110
assert 2*(x-x**3/6)**2>F(".00163")
psi=F(4,13)*phi
def coeff(a):
    U=phi*psi+2*a*u*(psi+u)-r*u*(phi-psi)
    N=phi0*psi+psi*r+2*a*u*R-u*phi0*r
    W=u*(phi-psi)*(2*a*R+r*r)
    return U,N,W
t=linear(3,"0","1")
a=t*F(".052")
bernstein(coeff(a)[0])
def quadratic(a):
    # Negative discriminant of the lower bound for the nonnegative powers.
    U,N,W=coeff(a)
    return 2*(N-U)*(N*r*r+a*(2-a)*U)-((a+r)*U+W-r*N+N*r*r*F(1,2))**2
bernstein(quadratic(t*r*r*F(1,3)),4)
bernstein(quadratic(r*r*F(1,3)+t*F(".052")),4)
print("PASS local spell theorem through 110 periods and all periods for gamma <= 13/4")
# The six parameter regions of the table in the proof
for b,abar,dmin in [
    ("50/47",".34",".08"), ("20/19",".36",".08"),
    ("25/24",".36",".06"), ("100/97",".36",".05"),
    ("50/49",".36",".04"), ("25/24",".30",".04"),
]:
    A=linear(0,".25",abar)
    D=linear(1,dmin,".12")
    R=linear(2,"1",b)
    r=R-1;u=A*R;phi=(1-A)*(r+D);phi0=(1-A)*D;psi=F(1,5)*phi
    print("maximum R",b,"maximum alpha",abar,"minimum delta",dmin)
    bernstein(coeff(t*F(".052"))[0])
    bernstein(quadratic(t*r*r*F(1,3)),4)
    bernstein(quadratic(r*r*F(1,3)+t*F(".052")),4)
print("PASS all periods for the six subregions of the local spell theorem")
