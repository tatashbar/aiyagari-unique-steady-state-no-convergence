"""Signed adjacent-phase comparison. Exact fractions, no household grid."""
from annual import Q, drawdown, floor
from functools import lru_cache
if not __debug__:raise RuntimeError("assertions required")
def up(x):return Q(-floor(-x*10**10),10**10)
def down(x):return -up(-x)
def root(x,g):
    g=Q(g)
    m,n=g.numerator,g.denominator
    l,r=0,10**9
    assert 0<x<=1
    y=x**n
    while r-l>1:
        k=(r+l)//2
        if k**m*y.denominator<=y.numerator*10**(9*m):l=k
        else:r=k
    return Q(l,10**9)
@lru_cache(None)
def cells(B,A,D,n,g,N):
    e=D*(1-A)
    peak=1/B-1
    def bound(l,h):
        y=B*(1+l)
        z=root(y,g)
        s=min(h,max(l,(peak-e)/2))
        H=(1-z)/(1-y)*max(0,(1-B*(1+s))*(s+e))
        return up(drawdown(down((1+l)*z),up(1+h),H,n)),z
    d0=bound(-D,peak)[0]
    assert d0<1
    out=[]
    for i in range(N):
        a=-D+(D+peak)*i/N
        h=-D+(D+peak)*(i+1)/N
        d=d0
        for _ in range(3):
            l=down((a+D)*(1-d)**3-D)
            v,z=bound(l,h)
            d=min(d,v)
        out.append((l,h,d,z))
    return out
def test(B,A,D,n,g,G,N=48,goal=True):
    worst=Q(0)
    for i,(l,h,d,z) in enumerate(cells(B,A,D,n,g,N)):
        if goal and 101*d<1:continue
        x=up((1-d)**-4-1)
        ax=x/4
        rho=(1-A)*(h+D)
        eta=up(rho/(1+l))
        e=1-1/Q(G)
        H=down(1-n*(1+e)*eta*x/4)
        assert H>0
        m=down(max(Q(0),1-1/(1+l)))
        c0=h+(1-A)*D+max(0,h)*ax
        if c0<=0:continue
        C=up(min(c0+ax,c0*n/sum(z**j for j in range(n))))
        V=up(max(0,(1-m)*C-m*A))
        P=up((1-m)*rho*(1+x))
        W=up(eta*(1+ax)*V/A)
        L=up(eta*(1+ax)*(1+eta*x)*C*e/A)
        assert P+V<4*H/n
        for u in [Q(0),Q(1,2)]:
            Z=1+(n-2)*u
            rhs=2*(P+V)+L*n+max(Q(0),2*(W-L))*(n-2)*u*(1-u)
            rhs+=V*V*(Z*Z+(n-Z)**2-n)/(4*H)
            if goal:
                # At a trough, the absolute values of the two adjoining
                # normalized movements have sum at most c.
                assert n>2
                left=-D+(D+1/B-1)*i/N
                gg=root(B*(1+left),g)
                c=100*(1-gg)*(h+(1-A)*D)/min(1,gg*(1+l))
                rhs-=H*max(0,Q(4,n)-V/H-c)**2/(2-Q(4,n))
            worst=max(worst,rhs*n/(4*H))
    return worst

def suite(b,a,d,periods,cuts,N=48,goal=True):
    top=Q(0)
    for n in periods:
        for g,t in zip(cuts,cuts[1:]):
            w=test(Q(b),Q(a),Q(d),n,Q(g),Q(t),N,goal)
            assert w<1,(b,a,d,n,g,t,w)
            top=max(top,w)
    print(b,a,d,'periods',list(periods),'1% threshold' if goal else 'any amplitude',
          'max ratio <=',-floor(-10**6*top),'millionths',flush=True)
if __name__=='__main__':
    suite('.94','.25','.12',range(2,5),[1,5],goal=False)
    suite('.96','.36','.08',range(2,9),[1,5],goal=False)
    cuts=[Q(i,5) for i in range(5,11)]+[Q(5,2),Q(3),Q(4),Q(5)]
    suite('.94','.25','.12',[5],cuts)
    for b,d in [('.94','.08'),('.96','.10'),('.98','.12')]:
        suite(b,'.25',d,[7],cuts,72)
    for b,a,d in [('.94','.25','.06'),('.96','.25','.08'),('.98','.25','.10'),
                  ('.94','.35','.08'),('.95','.30','.08'),('.96','.35','.10'),('.98','.35','.12')]:
        suite(b,a,d,[7,8],cuts,72)
    fine=[Q(i,40) for i in range(40,73)]+[Q(19,10),Q(2),Q(9,4),Q(5,2),Q(3),Q(5)]
    suite('.94','.25','.12',[6],fine,256)
    print('PASS signed phase and trough tests')
