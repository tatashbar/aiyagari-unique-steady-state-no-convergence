from envelope import Q,cells,prepare,test
from collections import Counter
def verify(n,ratio,cap=101,beta=".94",alpha=".25",delta=".12",N=48):
 counts=Counter()
 def branch(g,G,i,a,A,r,s,t=0):
    counts['tests']+=1
    l,h,d,z=cells(B,a,D,n,g,N)[i]
    if cap and cap*d<1:
        counts['draw']+=1
        return True
    left=-D+(D+1/B-1)*i/N
    if s is None:s=h+D;r=max(0,left+Q('.04'))
    if r>A/ratio:return True
    s=min(s,A/ratio)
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
    for n,k in [(9,'2.5'),(10,'3'),(11,'4'),(12,'5')]:
        verify(n,Q(k))
    print('PASS period-specific capital-output ratio exclusions')
