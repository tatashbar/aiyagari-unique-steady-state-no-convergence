"""Independent test using a different mesh and direct sums over each directed arc.
Only standard library imports. The variable p is duration, not a price.
"""
from fractions import Fraction as F
from functools import lru_cache
if not __debug__:raise RuntimeError('assertions must be enabled')
B=F(47,50)
d=F(3,25)
S=10**9
def ceil(x):return (S*x).__ceil__()
def floor(x):return (S*x).__floor__()
def upper(a,b):return (a*b+S-1)//S
def expcap(t):
    assert 0<=t<S
    return (S*S+S-t-1)//(S-t)
def root(y,g):
    a,b=g.numerator,g.denominator
    yw=y**b*S**a
    lo,hi=0,S
    while hi-lo>1:
        m=(lo+hi)//2
        if m**a*yw.denominator<=yw.numerator:lo=m
        else:hi=m
    return F(lo,S)
@lru_cache(None)
def depth(p,g,a,lo,hi):
    y=B*lo; z=root(y,g)
    e=(1-a)*d
    x=max(lo,min((1+1/B-e)/2,hi))
    H=max(0,(1-z)*(1-B*x)*(x-1+e)/(1-y))
    if H==0:return F(0)
    M=10**13
    inc=(M*H).__ceil__()
    l=(M*z*lo).__floor__();u=(M*hi).__ceil__()
    def run(start):
        t=0
        for i in range(p):
            t+=start
            start=inc+(start*(l if start<0 else u)+M-1)//M
        return t
    L,R=-M,0
    assert run(L)<0
    while R-L>1:
        y=(L+R)//2
        if run(y)<0:L=y
        else:R=y
    # Floor every step of the enlarged continuous map from the lower bracket.
    t=minsum=0
    for i in range(p):
        t+=L
        minsum=min(minsum,t)
        L=inc+(L*(l if L<0 else u))//M
    return F(-minsum,M)
@lru_cache(None)
def local(p,g,a,left,H):
    D=depth(p,g,a,1-d,1/B)
    for i in range(2):
        lo=1-d+(left-1+d)*(1-D)**3
        D=min(D,depth(p,g,a,lo,H))
    return D,lo

def check(p,g,G,a,A,left,H,r,R):
    if r>A/KY:return True
    R=min(R,A/KY)
    D,lo=local(p,g,a,left,H)
    if threshold and threshold*D<1:return True
    t=(1/(1-D)**4-1)/4
    eta=(1-a)*min(R/lo,(H-1+d)/H)
    small=(1-A)*r*(1-D)**3/H
    assert 0<=small<=eta<1
    nu=eta/a
    coeff=(p-1)
    if p not in (7,8) or threshold!=101:
        weights=[B**i for i in range(1,p)]
        coeff=F(p-1,p)*(p-sum(i*v for i,v in enumerate(weights,1))/sum(weights))
    if max(0,H-1)*coeff*(G-1)+t*nu*(1+F(p,4))>1:return False
    z=root(B*lo,g); z0=root(B*left,g)
    N=a*(H-1)+(1-a)*R
    if N<=0:return True
    V=N+max(0,H-1)*t
    C=min(V+t,V*p/sum(z**k for k in range(p)))
    e=1-1/G
    m=max(0,1-1/lo)*(1-e*t*p*nu/4)
    U=min(V+eta*t*(1+4*t),C)
    P=ceil((1-a)*R*(1+t)*(1-m))
    vi=ceil(max(0,U-m*(U+a)));vd=ceil(max(0,C-m*(C+a)))
    li=ceil(e*U);ld=ceil(e*C)
    thetaLow=floor(small); thetaHigh=ceil(eta)
    ratioLow=floor(small/A);ratioHigh=ceil(nu)
    t=ceil(t)
    cap=ceil(threshold*N*(1-z));cap0=ceil(threshold*N*(1-z0))
    g0=floor(lo*z0);g1=floor(lo*z);g2=ceil(H)
    def search(b,c,budget):
        if budget<1:return False
        nodes[p]+=1
        for step in range(20):
            before=sum(c)-sum(b)
            for i in range(p if threshold else 0):
                low,high,cap_i=(g1,g2,cap) if i else (g0,g2,cap0)
                j=(i+1)%p
                c[j]=min(c[j],cap_i+c[i]+max(upper(v,c[i]-b[i-1]) for v in (low,high)))
                b[i]=max(b[i],min(((b[j]-cap_i)*S+v*b[i-1])//(S+v) for v in (low,high)))
                c[i-1]=min(c[i-1],max(c[i]-((b[j]-cap_i-c[i])*S)//v for v in (low,high)))
            if any(v>u for v,u in zip(b,c)):return True
            # Pair bounds by directly summing over the two parts.
            pairs=[[max(ratioLow*(v-u),ratioHigh*(v-u)) for u in b] for v in c]
            dq=[[0]*p for _ in range(p)]
            from itertools import accumulate
            sums=[[0]+list(accumulate(row*2)) for row in pairs]
            for i,j,first,second in arcs[p]:
                total=sum(sums[h][i+1+len(second)]-sums[h][i+1] for h in first)
                dq[i][j]=(total+p*S-1)//(p*S)
            dy=[[dq[i][j]+(c[i]-b[j] if i!=j else 0) for j in range(p)] for i in range(p)]
            Q=max(map(max,dq));Y=max(map(max,dy))
            T=expcap(upper(t,Y))
            hi=[sum(max(thetaLow*(c[i]-u),thetaHigh*(c[i]-u)) for j,u in enumerate(b) if i!=j) for i in range(p)]
            low=[-sum(max(thetaLow*(v-b[i]),thetaHigh*(v-b[i])) for j,v in enumerate(c) if i!=j) for i in range(p)]
            for i in reversed(range(p)):
                j=(i+1)%p
                q=Q+max(row[i] for row in dq)
                a1=upper(P,max(dy[i]))+upper(T,upper(vi,Y)+upper(expcap(upper(t,q)),upper(li,q)))
                a2=upper(P,upper(T,max(row[i] for row in dy)))+upper(vd,Y)+upper(ld,Q+max(dq[i]))
                a1-=low[i]//(p*S)
                a2+=(hi[i]+p*S-1)//(p*S)
                b[i],c[i],b[j],c[j]=max(b[i],b[j]-a1),min(c[i],c[j]+a2),max(b[j],b[i]-a2),min(c[j],c[i]+a1)
            if any(v>u for v,u in zip(b,c)):return True
            if before==sum(c)-sum(b):break
        w,i=max((v-u,k) for k,(v,u) in enumerate(zip(c,b)))
        if w<2:return False
        mid=(b[i]+c[i])//2
        return search(b[:],c[:i]+[mid]+c[i+1:],budget-1) and search(b[:i]+[mid]+b[i+1:],c[:],budget-1)
    for i in reversed(range(1,p)):
        b=[0]*p;c=[S]*p
        b[i]=S;c[0]=0
        if not search(b,c,10):return False
    return True
nodes={};arcs={}
def suite(p,parts,cap=0,limits=None):
    global B,d,threshold
    threshold=cap
    B,d,amin=(F('.96'),F('.08'),F('.36')) if p>=9 else (F('.94'),F('.12'),F('.25'))
    if limits is not None:B,d,amin=map(F,limits)
    depth.cache_clear();local.cache_clear()
    nodes[p]=0;arcs[p]=[]
    for i in range(p):
        for size in range(1,p):
            h=[(i-j)%p for j in range(p)]
            arcs[p].append((i,(i-size)%p,h[:size],h[size:]))
    tested=[0]
    def cover(g,G,a,A,r,R,count):
        if check(p,g,G,a,A,left,right,r,R):
            tested[0]+=1
            return
        assert count<15,(p,g,G,a,A,r,R,left,right)
        mid=(g+G)/2; share=(a+A)/2; rent=(r+R)/2
        width=max(5*(A-a),10*(R-r),(G-g)/g)
        if width==10*(R-r):
            cover(g,G,a,A,r,rent,count+1);cover(g,G,a,A,rent,R,count+1)
        elif width==5*(A-a):
            cover(g,G,a,share,r,R,count+1);cover(g,G,share,A,r,R,count+1)
        else:
            cover(g,mid,a,A,r,R,count+1);cover(mid,G,a,A,r,R,count+1)
    edges=[1-d+(1/B-1+d)*i/parts for i in range(parts+1)]
    for left,right in zip(edges,edges[1:]):
        for i in range(1,5):
            cover(F(i),F(i+1),amin,F(2,5),max(F(0),left-1+F(1,25)),right-1+d,0)
    print('Period',p,'threshold code',cap,'bounds',B,amin,d,'parameter leaves',tested[0],'capital boxes visited',nodes[p],flush=True)

if __name__=='__main__':
    import sys
    KY=F(sys.argv[1])
    assert KY>0
    suite(int(sys.argv[2]),48,101,(".94",".12",".25"))
