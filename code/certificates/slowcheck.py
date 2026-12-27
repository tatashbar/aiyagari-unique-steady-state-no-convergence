"""Independent exact checks for signed log speed lemma, using a binomial lower bound for exp."""
from fractions import Fraction as r
beta0,beta1,d0,d1,alpha0,alpha1=map(r,['.94','.99','.88','.96','.25','.40'])
a=(1-alpha1)*(1-beta1*d1)
b=(1/alpha0-1)*(1-beta0*d0)
assert a==r('.02976') and b<r('.52')
f=r('1.85')
assert f**3>r(5,2)**2 and f<1+r(2,3)+r(2,9)
c=r('1.62')
assert d0+(1/beta0-d0)/alpha0<c
m,n,L=22500,2000,50000
assert 1-r(2*max(m,n),L)>=r(1,10)
assert a/10>r(2,L) and b+r(2,L)<r('.53')
x=a*sum((1-r(k,L) for k in range(1,m+1)),r(0))/101
# exp(-x)<(1+x/N)^(-N) for any positive integer N.
N=256
term=101/(1+x/N)**N
err=m*f*c*100*beta1**n*r('.53')
assert term+err<r('.68')
assert r(3,2)/(1+r(3,2)*r(2,3))==r('.75')
assert b+2<r('2.52')
forcing=f*r('2.52')*(1+100*c)
assert forcing<761
assert r(2*761,3200)<r('.5')
# e < 68/25 follows from its series to order 5, geometric bound on the tail
assert sum([1,1,r(1,2),r(1,6),r(1,24),r(1,120)])+r(1,720)*r(7,6)<r(68,25)
assert r(68,25)**8<3200 and r(2,3200)<a/2
print('upper bounds',float(term),float(err),float(term+err),float(forcing))
