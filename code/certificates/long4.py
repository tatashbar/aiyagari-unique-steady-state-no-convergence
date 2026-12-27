from fractions import Fraction as Q
from math import factorial
m=22500
v=Q(".02976")*(m-Q(m*(m+1),100000))/101
upper=101/sum(v**k/factorial(k) for k in range(28))
err=m*Q("1.85")*Q("1.62")*100*Q(".99")**2000*Q(".53")
print(float(v),float(upper),float(err))
assert upper+err<Q(".68")
assert 1+Q(2,3)+Q(2,3)**2/2>Q("1.85")
assert Q(".88")+4*(1/Q(".94")-Q(".88"))<Q("1.62")
assert Q(".60")*(1-Q(".99")*Q(".96"))==Q(".02976")
assert 3*(1-Q(".94")*Q(".88"))<Q(".52")
