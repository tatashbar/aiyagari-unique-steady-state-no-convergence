"""Exact aggregate curvature bounds for the annual Aiyagari region.
Python 3.9+ standard library. Decimal rounding only for printed summaries.
"""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError("assertions required")
def floor(x):return x.numerator//x.denominator
def lower_root(x,n):
    l,h=0,10**9
    assert 0<x<1
    while h-l>1:
        m=(l+h)//2
        if Q(m,10**9)**n<=x:l=m
        else:h=m
    return Q(l,10**9)
def drawdown(a,b,H,n):
    # Build u by affine recurrence, checking its signs and zero sum.
    if not H:return Q(0)
    for k in range(1,n+1): # first k terms nonpositive
        u=[(Q(1),Q(0))]
        for j in range(n-1):
            c=a if j<k else b
            r,s=u[-1]
            u.append((c*r,c*s+1))
        x=-sum(s for r,s in u)/sum(r for r,s in u)
        y=[r*x+s for r,s in u]
        if y[k-1]>0 or (k<n and y[k]<0):continue
        assert sum(y)==0
        assert all(v==max(a*w,b*w)+1 for w,v in zip(y,y[1:]))
        assert all(v>=w for w,v in zip(y,y[1:]))
        return -sum(y[:k])*H
    raise ArithmeticError
def box(beta,alpha,delta,g,n):
    # beta, alpha, g are lower bounds; delta upper bound.
    e=(1-alpha)*delta
    peak=1/beta-1
    def cap(l,h):
        y=beta*(1+l)
        assert y<1
        z=lower_root(y,g)
        a=(1+l)*z
        b=1+h
        s=min(h,max(l,(peak-e)/2))
        H=(1-z)/(1-y)*max(0,(1-beta*(1+s))*(s+e))
        return drawdown(a,b,H,n)
    d0=cap(-delta,peak)
    assert d0<1
    def bins():
        L=-delta
        while L<peak:
            U=min(peak,L+Q(1,200))
            low=(L+delta)*(1-d0)**3-delta
            yield cap(low,U)
            L=U
    return min(d0,max(bins()))
def table(beta,alpha,delta,periods):
    for g,p in enumerate(periods,1):
        vals=[box(Q(beta),Q(alpha),Q(delta),g,n) for n in range(2,p+1)]
        caps=[1+floor(100000*v/(1-v)) for v in vals]
        print(beta,alpha,delta,g,'p=2..'+str(p),caps,flush=True)
        assert max(caps)<=1000
        if beta==".94" and g==1: assert caps[0]<=294 and caps[1]<=600
if __name__=='__main__':
    print('Strict upper bounds in 0.001 percentage points for peak/trough minus one')
    table('.94','.25','.12',[3,5,6,7,8])
    table('.96','.30','.08',[5,8,9,11,12])
    table(".96",".36",".08",[6,8,10,12,13])
