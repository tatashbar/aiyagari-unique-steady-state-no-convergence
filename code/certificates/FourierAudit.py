"""Optional rational arithmetic for constants in the deterministic-spell proof."""
from fractions import Fraction as F
if not __debug__: raise ValueError("enable assertions")
r=F(50,47)
s=F(156,1000)
x=F(314,2000)
assert x-x**3/6 > s # pi > 3.14 and sin increasing before pi/2
assert r-1 < F('.064')
assert (r-F('.88'))*F('.75') < F('.138')
assert F('.4')*r < F('.426')
assert r-F('.88')-F('.12')*F('.25') < F('.154')
def S(n):
 return sum(F('.94')**j for j in range(n))
assert 6/S(6)<F('1.161') and 1/(s*S(7)) < F('1.161')
assert F('.032')*17/(s*S(18)) < F('.312')
assert (s*S(19))**-2 < F('.312')
l=F('1.842')-F('.154')*F('.312')/s
assert l>0 and l*l > F('1.161')**2*((F('.138')/s)**2+4*F('.426')*F('.564'))
print('PASS constants in deterministic spell nonbifurcation proof')
