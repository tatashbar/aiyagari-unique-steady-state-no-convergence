"""Independent rational enclosures for goods accounting in Tables 1 and 2.
Uses the root box proved by cycle.py. No floating-point acceptance tests.
"""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Keep assertions enabled")

def rounded(lo, hi, target):
    """Prove strict enclosure in the interval rounding to target."""
    half=Q(1,2*10**len(target.split('.')[1]))
    assert Q(target)-half < lo <= hi < Q(target)+half, (lo,hi,target)
    print(target, "verified")

def change(hl,hu,ll,lu,target):
    assert 0 < ll <= lu and 0 < hl <= hu
    rounded(100*(hl/lu-1),100*(hu/ll-1),target)

print("Large example: high output, high consumption, percentage changes")
d=Q(1,100)
p=Q('1.00149898849857146')
q=Q('1.00149898849857148')
assert p**2000 < 20 < q**2000
YL=180
CL=YL+d-20
assert CL==Q('160.01') and 20-d==Q('19.99') and 1-20*d==Q('.80')
rounded(180*p,180*q,"180.26982")
rounded(180*p+20*d-1,180*q+20*d-1,"179.46982")
rounded(d+Q(9,100)*p/20,d+Q(9,100)*q/20,"0.01451")
assert d+Q(9,100)==Q('.1')
change(d+Q(9,100)*p/20,d+Q(9,100)*q/20,Q(1,10),Q(1,10),"-85.4933")
change(1-20*d,1-20*d,20-d,20-d,"-95.9980")
change(Q(20),Q(20),1,1,"1900.0000")
change(p,q,1,1,"0.1499")
change(180*p+20*d-1,180*q+20*d-1,CL,CL,"12.1616")

print("Small example: percentage changes in capital, output, consumption")
a=Q(1968,348743)
r=Q(1,10**12)
l=Q('.996773381639908479725')
h=Q('1.003139902969355721953')
def output(x):
    # Output in units of K_* equals (.24/alpha) x^alpha.
    # Binomial coefficients have absolute value <= 1 since 0 < a < 1.
    z=x-1
    assert 0<a<1 and abs(z)<Q(1,100)
    t=val=Q(1)
    for k in range(1,12):
        t*=z*(a+1-k)/k
        val+=t
    err=abs(z)**12/(1-abs(z))
    return (val-err)*Q(6,25)/a,(val+err)*Q(6,25)/a
yl=output(l-r)[0],output(l+r)[1]
yh=output(h-r)[0],output(h+r)[1]
cl=yl[0]+d*(l-r)-(h+r),yl[1]+d*(l+r)-(h-r)
ch=yh[0]+d*(h-r)-(l+r),yh[1]+d*(h+r)-(l-r)
change(h-r,h+r,l-r,l+r,"0.6387")
change(*yh,*yl,"0.0036")
change(*ch,*cl,"0.0192")
print("PASS: aggregate percentage changes in both examples")
