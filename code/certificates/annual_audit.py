"""Independent rational recomputation of annual exclusions.

No imports from the primary certificate. Integer bisection and directed
rounding replace its exact affine solution by sign segment. Decimal strings
are converted directly to fractions. A failure is an uncaught exception.
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError('run with assertions enabled')
S=10**14

def root_lower(y,k):
    assert 0<y<1 and k>=1
    L,H=0,S
    num=y.numerator*S**k
    den=y.denominator
    while H-L>1:
        c=(L+H)//2
        if c**k*den <=num:L=c
        else:H=c
    assert L**k*den<=num
    return F(L,S)

def envelope(L,U,B,e,g,p):
    # L and U bound gross returns. The chord covers the income-independent
    # Euler growth term. All inputs are lower or upper endpoints of boxes.
    Rbar=1/B
    assert 0<L<=U<=Rbar and L<Rbar
    y=L*B
    Z=root_lower(y,g)
    H0=(Rbar+1-e)/2
    r=max(L,min(H0,U))
    intercept=(1-Z)/(1-y)*max(0,(r-1+e)*(1-r*B))
    if intercept==0:return F(0)
    # Upper map of the normalized slope with lattice slopes and ceiling.
    a=(L*Z*S).__floor__()
    b=(U*S).__ceil__()
    assert 0<a<=b
    def high_sum(x):
        t=x
        for i in range(p-1):
            x=S-(-(x*(a if x<0 else b))//S)
            t+=x
        return t
    l=-S
    while high_sum(l)>=0:l*=2
    h=0
    while h-l>1:
        m=(l+h)//2
        if high_sum(m)<0:l=m
        else:h=m
    assert high_sum(l)<0
    # The initial lattice value l/S is below the initial value of the
    # zero-sum orbit of the enlarged map. Floor every following iterate
    # to bound the minimum prefix from below.
    x=l; m=t=0
    for i in range(p):
        t+=x
        m=min(m,t)
        x=S+(x*(a if x<0 else b))//S
    return F(-m,S)*intercept

def prove(B,alpha,d,g,p):
    e=d*(1-alpha)
    d0=envelope(1-d,1/B,B,e,g,p)
    assert 0<d0<1
    m=0
    # Distinct partition: 64 equal cells, with a second localization step.
    edges=[1-d+(1/B-1+d)*i/64 for i in range(65)]
    for l,u in zip(edges,edges[1:]):
        drift=d0
        for j in range(2):
            L=1-d+(l-1+d)*(1-drift)**3
            D=envelope(L,u,B,e,g,p)
            drift=min(drift,D)
        m=max(m,drift)
    assert 101*m<1
    return (100000*m/(1-m)).__floor__()+1

def suite(b,a,d,periods):
    for g,n in enumerate(periods,1):
        values=[prove(F(b),F(a),F(d),g,k) for k in range(2,n+1)]
        print('Parameters',b,a,d,'lower gamma',g,'periods 2 to',n,values,flush=True)
        if b=='.94' and g==1:
            assert values[0]<=294 and values[1]<=600

if __name__=='__main__':
    print('Strict upper bounds in thousandths of a percentage point')
    suite('.94','.25','.12',[3,5,6,7,8])
    suite('.96','.30','.08',[5,8,9,11,12])
    suite('.96','.36','.08',[6,8,10,12,13])
    print('PASS independent annual verification')
