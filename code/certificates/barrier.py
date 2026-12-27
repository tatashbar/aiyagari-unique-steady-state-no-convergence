"""Optional arithmetic confirmation for the period-independent amplitude bounds."""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError("enable assertions")
d=Q('.88'); b=Q('.94')
assert (1-b*d)/(b*d)<Q('.21')
assert Q('1.85')**3>Q('2.5')**2
for g,(f,s) in enumerate([('2.58','.077'),('3.23','.055'),('3.81','.043'),('4.35','.035')],2):
    f,s=Q(f),Q(s)
    assert Q('.315')**2<s*s*f**3
    assert f**3>(1+Q('1.5')*((1+s)**g-1)/s)**2
print('PASS coarse amplitude bounds at every duration')
for g,(k,s) in enumerate([('6.35','.16'),('15','.083'),('24','.059'),('35','.044'),('45','.037')],1):
    k,s=Q(k),Q(s)
    assert Q('.63')**4<k**3*s**4
    for rho in [Q(3,2),Q(3)]:
        p=rho/(1+rho)
        assert k**p.numerator>(1+rho*((1+s)**g-1)/s)**p.denominator
print('PASS capital-ratio caps at every duration')
