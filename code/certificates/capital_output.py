"""Necessary trough capital-to-output ratios using the signed phase test."""
from phase import Q,root,cells,down,up,floor
if not __debug__: raise RuntimeError("enable assertions")
def test(B,A,D,n,g,G,cap,N=60):
    worst=Q(0)
    for i,(l,h,d,z) in enumerate(cells(B,A,D,n,g,N)):
        if 101*d<1:continue
        x=up((1-d)**-4-1)
        ax=x/4
        left=-D+(D+1/B-1)*i/N
        if left>=cap:continue
        r=min(h+D,cap)
        rho=(1-A)*r
        eta=up(rho/(1+l))
        e=1-1/Q(G)
        H=down(1-n*(1+e)*eta*x/4)
        assert H>0
        m=down(max(Q(0),1-1/(1+l)))
        net=A*h+(1-A)*r
        c0=net+max(0,h)*ax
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
            if n>2:
                # At a trough, the absolute values of the two adjoining
                # normalized movements have sum at most c.
                assert n>2
                left=-D+(D+1/B-1)*i/N
                gg=root(B*(1+left),g)
                c=100*(1-gg)*net/min(1,gg*(1+l))
                rhs-=H*max(0,Q(4,n)-V/H-c)**2/(2-Q(4,n))
            worst=max(worst,rhs*n/(4*H))
    return worst


if __name__=="__main__":
    cuts=list(map(Q,["1","1.2","1.5","2","2.5","3","4","5"]))
    for n,bound in [(7,Q(11,4)),(8,Q(7,2))]:
        top=Q(0)
        for i in range(25,40):
            cap=Q(i+1,100)/bound
            for g,t in zip(cuts,cuts[1:]):
                w=test(Q(".94"),Q(i,100),Q(".12"),n,g,t,cap)
                assert w<1,(n,i,g,t,w)
                top=max(top,w)
        print("period",n,"K/Y must fall below",bound,"max test ratio in millionths",-floor(-top*10**6))
    print("PASS trough capital-output restrictions")
