from annual import drawdown
from phase import Q,cells,root
from envelope import ceil,floor
from kernel import load
import ctypes as ct,os
from collections import Counter
os.chdir(os.path.dirname(os.path.abspath(__file__)))
test=load('moving.cpp')
def verify(n,cap=101,beta='.94',alpha='.25',delta='.12',N=48,residual=True):
 B,D=Q(beta),Q(delta)
 hh=Q(n-1,n)*sum((n-i)*B**i for i in range(1,n))/sum(B**i for i in range(1,n))
 counts=Counter()
 def branch(L,h,g,G,a,A,w0,w,l,t=0):
    counts['tests']+=1
    s=h+D;r=max(0,L+(D-Q('.005') if residual else Q('.04')))
    net=h+(1-a)*D
    if net<=0:return True
    l=max(l,L-3*w*s)
    z=root(B*(1+l),g)
    gg=root(B*(1+L),g)
    eta=(1-a)*s/(1+h);nu=eta/a
    lo=(1-A)*r*(1-3*w)/(1+h)
    q=n*nu/4;e=1-1/G
    ub=min(Q('.96' if residual else '.99'),1/(1+L))
    m=max(0,1-(root(ub*(1+l),G)+Q(1,10**9))/(1+l))*(1-w*e*q)
    dr=r*(1-3*w)*(1-A)*w0/A
    assert 0<w<1/3 and 0<=m<1 and eta<1 and w*q<1
    if max(0,h)*(G-1)*hh>1-w*(nu+q):
        y=B*(1+l);wedge=D*(1-a)
        v=min(h,max(l,(1/B-1-wedge)/2))
        force=(1-z)*max(0,(1-B*(1+v))*(v+wedge))/(1-y)
        if cap*drawdown((1+l)*z,1+h,force,n)<1:return True
    if max(0,h)*(G-1)*hh<=1-w*(nu+q):
        E=(1-z)*net/w0 if w0 else 10
        E0=(1-gg)*net/w0 if w0 else 10
        p=[ceil((1-a)*s),ceil(net),floor(a),floor(m),ceil(e),ceil(w),ceil(w/a),ceil(eta),floor(lo),ceil(nu),floor(lo/A),ceil(E),ceil(E0),ceil(nu*net/g),ceil(1+h),floor((1+l)*z),floor((1+l)*gg),floor(dr),floor((1-A)*dr)]
        qu=(root(ub*(1+l),G)+Q(1,10**9))/(1+l)
        p+=[ceil(qu**j/(1-qu**n)/(1-w*e*q)) for j in range(n)] if qu<Q('.99') else [0]*n
        for ramp in (Q(0),Q('.25')):
            pp=p[:]
            if not ramp:
                K=(Q('.25')+max(0,h)*e*q)/(1-w*e*q)
                pp[12]=ceil(min(E0,K*net))
            pp.extend([ceil(A),floor(ramp)])
            assert max(map(abs,pp))<2**62
            res=test(n,(60 if t<6 else 500) if residual else (50 if t<6 else 200),(ct.c_longlong*len(pp))(*pp))
            counts['boxes']+=abs(res)
            if res<0:break
        else:
            counts['pass']+=1
            return True
    if t>=14:
        print('fail',n,list(map(float,[L,h,g,G,a,A,w0,w,l])),flush=True)
        counts['fail']+=1
        return False
    vals=[L,h,g,G,a,A,w0,w]
    factors=[(h-L)*32,(G-g)/g,4*(A-a),(w-w0)*15 if w0 else 0]
    i=2*factors.index(max(factors))
    mid=sum(vals[i:i+2])/2
    v=vals[:];v[i+1]=mid;vals[i]=mid
    return branch(*v,l,t+1) and branch(*vals,l,t+1)
 cuts=list(map(Q,['1','1.5','2','2.5','3','4','5']))
 for g,G in zip(cuts,cuts[1:]):
    for i,(l,h,d,z) in enumerate(cells(B,Q(alpha),D,n,g,N)):
        if cap and cap*d<1:continue
        left=-D+(D+1/B-1)*i/N
        if not branch(left,h,g,G,Q(alpha),Q('.3' if residual else '.40'),Q(1,cap) if cap else Q(0),d/(1-d),l):break
    print('through',G,counts,flush=True)
 print(n,cap,beta,alpha,delta,counts,flush=True)
 assert not counts['fail']
if __name__=='__main__':verify(17,101,'.96','.36','.08',residual=False)
