"""Check the stochastic tree Fourier bound by rational recurrence."""
from fractions import Fraction as F
q=F('.94')
r=1/q
assert F('.75')*(r-F('.88'))-(r-1)/12<F('.133')
assert F('.75')*(1-q*F('.88'))<F('.130')
assert (r-F('.88'))-F('.25')*F('.12')<F('.154')
L=[F(0)]
for h in range(2,7):
    L.append((1+r*L[-1])*(h-1)/h)
assert L[4]<F('2.132')
w=[q**(5-i) for i in range(6)]
assert sum(x*y for x,y in zip(w,L))/sum(w)<F('1.422')
assert sum(x*y*(i+1)/2 for i,(x,y) in enumerate(zip(w,L)))/sum(w)<F('3.407')
v=F('.133')*F('2.132')+2*F('.154')*F('1.422')+F('.130')*F('.616')*F('3.407')
assert v<1
print('Stochastic tree upper bound',v,float(v))
