"""Exact arithmetic checks for the log-utility cumulative order and window estimates.
Assumes the model's aggregate Euler bound and the analytic output ratio bound.
No floating point or nonstandard dependencies.  Run python order.py.
"""
from fractions import Fraction as Q
from math import factorial
if not __debug__: raise RuntimeError("Assertions must be enabled")

def reciprocal_exp_bound(s, degree=13):
    assert s>0
    return 1/sum(s**i/factorial(i) for i in range(degree+1))

def verify():
    beta_min,beta_max=Q('.94'),Q('.99')
    a_min,a_max=Q('.25'),Q('.40')
    d_min,d_max=Q('.88'),Q('.96')
    rho_min=1/a_max-1
    assert rho_min==Q('1.5') and 1/a_min-1==3
    speed=Q(1,16000)
    m,n=7800,2000
    price_floor=1-beta_max*d_max
    assert price_floor==Q('.0496')
    elasticity_floor=(1-a_max)*price_floor
    assert elasticity_floor==Q('.02976')
    assert 3*(1-beta_min*d_min)<Q('.52')
    assert d_min+(1/beta_min-d_min)/a_min<Q('1.62')
    F=Q('1.85')
    # 1.85^1.5>2.5 verifies the input to the earlier ratio bound.
    assert F**3>Q('2.5')**2 and F<2
    discount_sum=1/(1-beta_max)
    assert discount_sum==100
    separation=1-2*max(m,n)*speed
    assert separation==Q('.025')
    assert elasticity_floor*separation>2*speed
    # log(1.01)>=1/101, 1-exp(-s)>=s/(1+s).
    s=rho_min/101
    lhs=Q('.0146')
    assert s/(1+s)>lhs
    mass=sum(1-i*speed for i in range(1,m+1))
    assert mass==m-Q(m*(m+1),32000)
    assert price_floor*mass*lhs>Q('4.27')
    assert reciprocal_exp_bound(Q('4.27'))<Q('.0141')
    tail=Q('.0002')
    assert beta_max**n<Q(2,10**9)
    assert F*Q('1.62')*Q('2.52')*discount_sum**2*Q(2,10**9)<tail
    assert Q('.0141')+tail<lhs
    irregular=F*(1+Q('1.62')*discount_sum)
    assert irregular<302
    assert reciprocal_exp_bound(price_floor*100)<Q('.0071')
    assert Q('.0071')+tail+302*Q('.00002')<lhs
    print('PASS: signed order window, 1/16000 speed and irregular-cycle constants')

if __name__=='__main__':verify()
