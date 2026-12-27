"""Independent exact Bernstein coefficient recovery from a tensor of point values.
Uses no polynomial data or routines from the original certificate.
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import comb
if not __debug__:raise RuntimeError("enable assertions")
@lru_cache(None)
def invert(m):
    L=[]
    for i in range(m+1):
        L.append([F(i**j*(m-i)**(m-j)) for j in range(m+1)]+[F(int(j==i)) for j in range(m+1)])
    for j in range(m+1):
        pivot=L[j][j]
        assert pivot
        L[j]=[v/pivot for v in L[j]]
        for k in range(m+1):
            if k!=j:
                a=L[k][j]
                L[k]=[x-a*y for x,y in zip(L[k],L[j])]
    return [[v*m**m for v in row[m+1:]] for row in L]
def value(test,t):
    l,j,v,w=t
    a=F(1,4)+(alpha_hi-F(1,4))*l
    delta=delta_lo+(F(3,25)-delta_lo)*j
    r=(1/beta_lo-1)*v
    R=1+r
    u=a*R
    f=(1-a)*(R-1+delta)
    f0=(1-a)*delta # constant in the linearized clearing target
    c=f*(F(4,13) if test in (2,3,4) else F(1,5))
    x=[(163+5037*w)/100000]*2+[F(13,250)*w,r*r*w/3,r*r/3+F(13,250)*w, F(13,250)*w, r*r*w/3, r*r/3+F(13,250)*w]
    if test>=8:
        c=f*F(5,19)
        x=(w*r*r/3 if test<15 else r*r/3+F(13,250)*w)
    else:
        x=x[test]
    b2=x*(2-x)
    # Real and imaginary coefficients of H*conj(J), (z−1+(1-alpha)*delta)*conj(J).
    # Coefficient of imaginary part is taken before multiplying by sin(omega).
    Hreal=(f+u*x)*(c+u*x)+u*u*b2
    Himag=u*(c-f)
    Zreal=(f0-x)*(c+u*x)+u*b2
    Zimag=c+u*x-u*(f0-x)
    U=Hreal+(x+r)*Himag
    N=Zreal+(x+r)*Zimag
    coeff=(x+r)*Hreal-b2*Himag
    if test in (3,4,6,7,12,16):
        return (2*N-2*U)*(N*r*r+b2*U)-(coeff-N*(r-r*r/2))**2
    if 8<=test<=15:
        if test==8:return N
        if test==9:return coeff
        if test==10:return coeff+x*U
        if test==11:return N+R*U
        if test==13:
            quad=N*r*r/2+U*x
            return 4*quad*(N-U)-(N*r*(1-r/2)-coeff)**2
        if test==14:return F(8,3)*(2-x)*(x*U+coeff)*N-r*((2-x)*U-coeff)**2
        return U
    if test in (0,2,5):return U
    assert test==1
    return b2*((N*R**7*(1-7*r))**2-U*U)-(coeff-r*N*R**7)**2
def run(test,degrees,threshold):
    axes=[range(m+1) for m in degrees]
    vals={j:value(test,[F(i,m) for i,m in zip(j,degrees)]) for j in product(*axes)}
    for axis,m in enumerate(degrees):
        mat=invert(m)
        for t in product(*(axes[:axis]+[range(1)]+axes[axis+1:])):
            indices=[t[:axis]+(i,)+t[axis+1:] for i in range(m+1)]
            v=[vals[t] for t in indices]
            for k,idx in enumerate(indices):
                vals[idx]=sum(x*y for x,y in zip(mat[k],v))
    assert all(c>=0 and (j[2]<threshold or c>0) for j,c in vals.items())
    print(test,degrees,len(vals),sum(x>0 for x in vals.values()),flush=True)
beta_lo,alpha_hi,delta_lo=F(".94"),F(".4"),F(".04")
for k,(d,t) in enumerate([((2,2,3,1),0),((4,4,20,4),0),((2,2,3,1),0),((4,4,12,4),4),((4,4,12,4),4)]):run(k,d,t)
for box in [(".94",".34",".08"),(".95",".36",".08"),(".96",".36",".06"),(".97",".36",".05"),(".98",".36",".04"),(".96",".30",".04")]:
    print("box",box)
    beta_lo,alpha_hi,delta_lo=map(F,box)
    run(5,(2,2,3,1),0)
    run(6,(4,4,12,4),4)
    run(7,(4,4,12,4),4)
beta_lo,alpha_hi,delta_lo=F(".94"),F(".4"),F(".04")
for i,d in enumerate([(2,2,4,1),(2,2,6,2),(2,2,6,2),(2,2,5,1),(4,4,12,4),
                      (4,4,12,4),(4,4,13,4),(2,2,4,1),(4,4,12,4)],8):
    run(i,d,d[2])
print('PASS independent point-value reconstruction of all local spell bounds')
