from envelope import Q,cells,prepare,test
from collections import Counter
def verify(n,cap=101,beta=".94",alpha=".25",delta=".12",N=48):
 counts=Counter()
 def branch(g,G,i,a,A,r,s,t=0):
    counts['tests']+=1
    l,h,d,z=cells(B,a,D,n,g,N)[i]
    if cap and cap*d<1:
        counts['draw']+=1
        return True
    left=-D+(D+1/B-1)*i/N
    if s is None:s=h+D;r=max(0,left+Q('.04'))
    params=prepare(n,a,A,r,s,h,l,g,G,d,z,D,left,B,cap)
    if params==():return True
    if params:
        for peak in sorted(range(1,n),key=lambda i:abs(i-n/2)):
            ok,c=test(n,peak,params,(40 if t<5 else 200) if n<=8 or n>=13 else (120 if t<5 else 600),t>=12)
            counts['boxes']+=c
            if not ok:break
        else:
            counts['pass']+=1
            return True
    if t>=12:
        print('fail',n,list(map(float,[g,G,left,a,A,r,s])),params,flush=True)
        counts['fail']+=1
        return False
    dim=max(((G-g)/g,(A-a)*3,(s-r)*8))
    if dim==(G-g)/g:p=[(g,(g+G)/2,a,A,r,s),((g+G)/2,G,a,A,r,s)]
    elif dim==(A-a)*3:p=[(g,G,a,(a+A)/2,r,s),(g,G,(a+A)/2,A,r,s)]
    else:p=[(g,G,a,A,r,(r+s)/2),(g,G,a,A,(r+s)/2,s)]
    for f,k,b,c,j,m in p:
        if not branch(f,k,i,b,c,j,m,t+1):return False
    return True
 B=Q(beta);D=Q(delta)
 cuts=list(map(Q,['1','1.5','2','2.5','3','4','5']))
 for g,G in zip(cuts,cuts[1:]):
    for i in range(N):
        if not branch(g,G,i,Q(alpha),Q(".4"),None,None):break
 print(n,cap,beta,alpha,delta,counts,flush=True)
 assert not counts['fail']
if __name__=='__main__':
    for p,bound in [(5,0),(6,0),(7,101),(8,101),(7,401)]:verify(p,bound)
    for p in range(9,15):verify(p,0 if p<=12 else 101,'.96','.36','.08')
    verify(9,beta='.96')
    verify(9,alpha='.35')
    verify(9,delta='.10')
    verify(10,delta='.08')
    for p in (10,11):
        verify(p,101,'.96','.25','.08')
        verify(p,101,'.96','.30','.10')
    print('PASS simultaneous phase bounds')
