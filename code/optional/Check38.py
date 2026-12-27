"""Separate check using SymPy polynomial rings over the rationals."""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from itertools import product
if not __debug__:raise RuntimeError("enable assertions")
P,x,y,t,w=ring("x,y,t,w",QQ)
X=(x,y,t,w)
total=positive=0
def check(f):
    global total,positive
    deg=f.degrees()
    # Homogenize a tensor polynomial via x=v/(1+v) in each coordinate.
    out=P.zero
    for indices,c in f.items():
        term=P(c)
        for v,i,d in zip(X,indices,deg):
            term*=v**i*(1+v)**(d-i)
        out+=term
    assert out.degrees()==deg
    for index in product(*(range(j+1) for j in deg)):
        C=out.get(index,0)
        assert C>=0 and (index[2]!=deg[2] or C>0)
        positive+=int(C>0);total+=1
    print(deg,len(out))
alpha=QQ(1,4)+QQ(3,20)*x
delta=(1+2*y)*QQ(1,25)
r=QQ(3,47)*t
R=1+r
u=alpha*R
phi=(1-alpha)*(r+delta)
phi0=(1-alpha)*delta # constant in the linearized clearing target
psi=phi*QQ(5,19)
for low,a in [(True,r**2*w*QQ(1,3)),(False,r**2*QQ(1,3)+QQ(13,250)*w)]:
    s2=a*(2-a)
    # Pair denotes real and imaginary coefficient before multiplying by sine.
    def multj(h):
        return h[0]*(psi+u*a)+h[1]*s2*u,h[1]*(psi+u*a)-h[0]*u
    h,i=multj((phi+u*a,u))
    h1,i1=multj((phi0-a,1))
    U=h+(r+a)*i
    B=h*(r+a)-i*s2
    N=h1+(r+a)*i1
    quadratic=2*(N-U)*(N*r*r+s2*U)-(B-N*(r-r*r*QQ(1,2)))**2
    if low:
        for v in [N,B,a*U+B,N+R*U]:check(v)
        check(quadratic)
        check((N-U)*(2*N*r*r+4*U*a)-(N*(r-r*r*QQ(1,2))-B)**2)
        check(8*(2-a)*(a*U+B)*N-3*r*((2-a)*U-B)**2)
    else:
        check(U)
        check(quadratic)
print('PASS all nine tests',total,positive)
