"""Independent Cauchy cut check. Place next to annual_audit.py.
Does not import phase.py or annual.py. Uses no floating-point arithmetic.
The incidence of output amplitudes below 1% is not a reason to skip a box.
"""
from fractions import Fraction as F
from annual_audit import envelope
if not __debug__: raise RuntimeError('assertions must be enabled')

def check(beta,alpha,delta,p):
    lo=1-delta
    hi=1/beta
    e=delta*(1-alpha)
    start=envelope(lo,hi,beta,e,1,p)
    maximum=F(0)
    for i in range(96):
        left=lo+(hi-lo)*i/96
        right=lo+(hi-lo)*(i+1)/96
        D=start
        for j in range(2):
            lower=lo+(left-lo)*(1-D)**3
            D=min(D,envelope(lower,right,beta,e,1,p))
        assert 0<=D<1 and lo<=lower<=right<=hi
        Q=(1-D)**(-4)
        T=(Q-1)/4
        q=(right-lo)*(1-alpha)
        z=q/lower
        # min reciprocal wealth scale; e_gamma = 4/5
        h=1-F(9,20)*p*z*(Q-1)
        assert h>0
        v=1/max(1,lower)  # 1 minus uniform lower consumption slope
        M=right-1+e+max(0,right-1)*T
        if M<=0:continue
        G=beta*lower
        # alpha times maximum aggregate consumption
        c=min(M+T,M*p*(1-G)/(1-G**p))
        gross=v*q*Q
        net=max(0,v*c-(1-v)*alpha)
        income=z*(1+T)*net/alpha
        preference=z*(1+T)*(1+z*(Q-1))*F(4,5)*c/alpha
        assert p*(gross+net)<4*h
        # Endpoints of the affine function of (sum k - p/2)^2.
        # For the endpoint, sum k=1. For the midpoint, sum k=p/2.
        common=2*(gross+net)+p*preference
        edge=common+(p-1)*(p-2)*net**2/(4*h)
        middle=common+p*(p-2)*net**2/(8*h)+max(0,income-preference)*(p-2)/2
        assert max(edge,middle)*p < 4*h
        maximum=max(maximum, max(edge,middle)*p/(4*h))
    return (10**6*maximum).__ceil__()

if __name__=='__main__':
    for B,A,d,p in [('.94','.25','.12',4),('.96','.36','.08',8)]:
        print('Beta lower', B, 'alpha lower',A,'delta upper',d)
        for k in range(2,p+1):
            print('Period',k,'upper ratio in millionths',check(F(B),F(A),F(d),k))
    print('PASS independent phase comparison')
