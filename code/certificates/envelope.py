"""Simultaneous phase comparison, all constants and enclosures exact."""
from phase import cells,up,down,root,Q
if not __debug__:raise RuntimeError("enable assertions")
S=10**7
def ceil(x):return -((-x*S).__floor__())
def floor(x):return (x*S).__floor__()
def mul(x,y):return -((-x*y)//S)
def addexp(t):
    assert 0<=t<S
    return -((-t*S)//(S-t))
def prepare(n,a,A,r,s,h,l,g,G,d,z,D,left,B,cap):
    x=up((1-d)**-4-1); ax=x/4
    e=1-1/G
    eta=(1-a)*s/(1+h) if h+D==s else (1-a)*s/(1+l)
    low=(1-A)*r*(1-d)**3/(1+h)
    nu=eta/a
    q=n*nu/4
    assert eta<1
    if max(0,h)*(G-1)*(n-1)/n*sum((n-i)*B**i for i in range(1,n))/sum(B**i for i in range(1,n))>1-ax*(nu+q):return None
    m=down(max(0,1-1/(1+l))*(1-ax*e*q))
    net=a*h+(1-a)*s
    c0=net+max(0,h)*ax
    if net<=0:return ()
    C=min(c0+ax,c0*n/sum(z**j for j in range(n)))
    U=min(C,c0+eta*ax*(1+x))
    f=[(1-a)*s*(1+ax)*(1-m), ((1-m)*U-m*a), e*U, ((1-m)*C-m*a), e*C,ax,eta,nu]
    gg=root(B*(1+left),g)
    return [ceil(max(0,t)) for t in f]+[floor(low),floor(low/A),ceil(cap*(1-z)*net),ceil(cap*(1-gg)*net),ceil(1+h),floor((1+l)*z),floor((1+l)*gg),cap]
def test(n,peak,params,stop=100000,show=False):
    P,V,L,W,M,ax,eta,nu,lo,nlo,E,E0,H,Z,Z0,cap=params
    count=0
    def visit(b,c):
        nonlocal count
        count+=1
        if count>stop:return False
        for step in range(80):
            old=b[:],c[:]
            if cap:  # only when the output threshold is imposed
                c[1]=min(c[1],E0+mul(-Z0,b[-1]))
                c[-1]=min(c[-1],-((b[1]-E0)*S//Z0))
                for i in range(1,n):
                    j=(i+1)%n
                    c[j]=min(c[j],c[i]+E+mul(max(0,c[i]-b[i-1]),H)+mul(min(0,c[i]-b[i-1]),Z))
                    r=b[j]-c[i]-E
                    c[i-1]=min(c[i-1],c[i]-r*S//(H if r>=0 else Z))
                    b[i]=max(b[i],min(((b[j]-E)*S+v*b[i-1])//(S+v) for v in (H,Z)))
                if any(i>j for i,j in zip(b,c)):return True
            qs=[0]*n; qt=[0]*n; ys=[0]*n; yt=[0]*n
            upper=[[max(nu*(v-u),nlo*(v-u)) for u in b] for v in c]
            sums=[sum(row)-row[i] for i,row in enumerate(upper)]
            for i in range(n):
                h=0
                for j in range(1,n):
                    idx=(i+1-j)%n
                    h+=sums[idx]
                    for r in range(i+2-j,i+1):
                        h-=upper[idx][r]+upper[r][idx]
                    t=(i-j)%n
                    q=-((-h)//(n*S))
                    y=q+c[i]-b[t]
                    qs[i]=max(qs[i],q);qt[t]=max(qt[t],q)
                    ys[i]=max(ys[i],y);yt[t]=max(yt[t],y)
            Qm=max(qs);Y=max(ys)
            f=addexp(mul(ax,Y))
            for i in range(n):
                j=(i+1)%n
                dl=-sum(max(eta*(v-b[i]),lo*(v-b[i])) for k,v in enumerate(c) if k!=i)//(S*n)
                dh=-((-sum(max(eta*(c[i]-u),lo*(c[i]-u)) for k,u in enumerate(b) if k!=i))//(S*n))
                I=mul(P,ys[i])+mul(V,mul(S+f,Y))+mul(L,mul(S+f,mul(S+addexp(mul(ax,Qm+qt[i])),Qm+qt[i])))
                J=mul(P,mul(S+f,yt[i]))+mul(W,Y)+mul(M,Qm+qs[i])
                inc=I-dl;dec=J+dh
                c[j]=min(c[j],c[i]+inc)
                b[i]=max(b[i],b[j]-inc)
                c[i]=min(c[i],c[j]+dec)
                b[j]=max(b[j],b[i]-dec)
                if b[i]>c[i] or b[j]>c[j]:return True
            if old==(b,c) or (step>6 and max(v-u for u,v in zip(b,c))>S//5):break
        w,k=max((v-u,i) for i,(u,v) in enumerate(zip(b,c)))
        if w<=3:
            if show: print('fail',peak,[round(t/S,5) for t in b],params,flush=True)
            return False
        mid=(b[k]+c[k])//2
        return visit(b[:],c[:k]+[mid]+c[k+1:]) and visit(b[:k]+[mid]+b[k+1:],c[:])
    b=[0]*n;c=[S]*n;c[0]=0;b[peak]=S
    return visit(b,c),count
