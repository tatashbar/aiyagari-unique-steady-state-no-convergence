"""One-predictor earnings tests, exact rational endpoint bounds."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError('enable assertions')
def root(x,g):
    # floor of positive g-th root on a 1e-10 lattice
    lo,hi=0,10**11
    assert 0<x<10**g
    while hi-lo>1:
        k=(lo+hi)//2
        if k**g*x.denominator<=10**(10*g)*x.numerator:lo=k
        else:hi=k
    assert Q(lo,10**10)**g<=x<Q(lo+1,10**10)**g
    return Q(lo,10**10)
def test(B,A,d,g,p,t,h,e=Q(1,500)):
    B,A,d,p,t,h=(Q(x,1000) for x in (B,A,d,p,t,h))
    assert 0<t<1 and 0<p<p+e<1
    def upper(f):
        v=root((1-t*f)**(g+1),g)+Q(1,10**10)
        u=root(B*(1-t*(p*f+e))**(g+1),g)
        return v-u
    X,Y=upper(-1),upper(1)
    a,b=(X+Y)/2,(X-Y)/2
    m=a-b*h
    assert b>0 and m<0
    bound=max((1-A)/A*(s+d)*m+s*a+b*((1-(1+s)*p)*x+(1+s)*e) for s in (0,1/B-1) for x in (-1,1))
    assert bound<0
    return (-bound*10**9).__floor__()
if __name__=='__main__':
    for B,A,d,g,L,H,t,h in [(990,250,120,4,940,955,350,390),(990,250,120,5,940,960,350,360),
                     (985,270,110,4,940,960,440,470),(985,270,110,5,940,960,450,430),
                     (990,300,100,5,950,960,380,430),(985,260,115,5,940,960,450,410),
                     (990,250,120,4,900,960,310,450),(980,250,120,4,930,950,460,470)]:
        # Bin width .0001, forecast errors charged at the midpoint
        margin=min(test(B,A,d,g,Q(2*i+1,20),t,h,Q(41,20000)) for i in range(10*L,10*H))
        assert margin>30000
        print(B,A,d,g,L,H,t,h,'separation in billionths >=',margin)
    print('PASS earnings predictors of arbitrary dimension')
