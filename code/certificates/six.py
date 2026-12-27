"""Six-year exclusion. Standard library + the exact routines in phase.py.
Run python3 six.py for proof. Optional python3 six.py --generate uses SciPy
to find new nonnegative multipliers and tests them with integers.
"""
import sys, json
from pathlib import Path
from itertools import product
from phase import Q,cells,up,down
if not __debug__: raise RuntimeError("enable assertions")
T=10**8
n=6
path=Path(__file__).with_name("six.json")
def bounds(g,G):
    B,A,D=Q('.94'),Q('.25'),Q('.12')
    for l,h,d,z in cells(B,A,D,n,g,48):
        if 101*d<1:continue
        x=up((1-d)**-4-1)
        ax=x/4
        rho=(1-A)*(h+D)
        eta=up(rho/(1+l))
        e=1-1/G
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
        assert max(P,V,W,L)<1
        yield (P,V,W,L,H,(1+l)*z,1+h,100*(1-z)*c0)
def envelope(S):
    return tuple((min(c)*T).__floor__() if j in (4,5)
                 else (max(c)*T).__ceil__() for j,c in enumerate(zip(*S)))
def patterns():
    # Capital minimum is 0 and a maximum is at date r. The signs are
    # weak, so zero increments may receive either sign consistent with extrema.
    for r in range(1,n):
        for s in product([1,-1],repeat=n):
            if s[0]==1 or s[1]==-1 or s[r]==-1 or s[(r+1)%n]==1:continue
            for i in range(n):
                for j in range(n):
                    if s[i]>0>s[j]:yield r,s,i,j
def matrix(pattern,coeff):
    # Each row represents a linear form required to be <=0.
    r,s,i,j=pattern
    P,V,W,L,H,A,B,E=coeff
    rows=[]
    def add(*terms):
        row=[0]*(3*n+1)
        for k,c in terms:
            if k<0:row[-1]+=c
            else:
                row[k]+=c
                # k in 0..5 denotes a coefficient on z_k=k_k-k_{k-1}
                if k<n:row[(k-1)%n]-=c
        rows.append(row)
    # Raw k variables, in [0,1].
    init=[0]*(3*n+1);init[0]=T;rows.append(init)
    peak=[0]*(3*n+1);peak[r]=-T;peak[-1]=T;rows.append(peak)
    for t in range(n):
        t1=(t+1)%n
        add((t,-T*s[t]))
        add((t,T),(i,-T))
        add((j,T),(t,-T))
        # w_t=z_t/h_t
        add((t+n,T*s[t]),(t,-T*s[t]))
        add((t,H*s[t]),(t+n,-T*s[t]))
        # u_t is scaled positive discrepancy shifted by a common constant.
        add((t1+2*n,T),(t+2*n,-T),(t,-P*s[t]),(j,V),(-1,-L))
        rows[-1][t]+=L-W
        add((t1+2*n,T),(t+2*n,-T),(t1+n,-T),(t+n,T),
            (t,-P*s[t]),(i,-V),(-1,-W))
        rows[-1][t]+=W-L
        add((t1,T),(t,-B if s[t]>0 else -A),(-1,-E))
    return rows

def check(rows,weights):
    # Nonnegative integer combination, minimized on the whole bounding box.
    y=[0]*(3*n+1)
    for k,a in weights:
        assert type(k)==type(a)==int and 0<=k<len(rows) and a>=0
        y=[x+a*c for x,c in zip(y,rows[k])]
    low=(y[-1]+sum(min(0,x) for x in y[:n])-sum(abs(x) for x in y[n:2*n])
         +4*n*sum(min(0,x) for x in y[2*n:3*n]))
    return low>0
def generate(rows):
    import numpy as np
    from scipy.optimize import linprog
    M=np.array(rows)/T
    b=[(0,1)]*n+[(-1,1)]*n+[(0,4*n)]*n+[(None,None)]
    res=linprog([0]*(3*n)+[1],A_ub=np.column_stack((M[:,:-1],-np.ones(len(M)))),b_ub=-M[:,-1],bounds=b)
    if not res.success or res.fun<=0:return None
    w=[[j,int(round(-c*10**11))] for j,c in enumerate(res.ineqlin.marginals) if c<0]
    if check(rows,w):return w
    return None

def run():
    make='--generate' in sys.argv
    records=[] if make else json.loads(path.read_text())
    cases=list(patterns())
    assert len(cases)==230
    used=0
    def group(S):
        nonlocal used
        if not S:return
        if make:
            cert=[]
            for case in cases:
                w=generate(matrix(case,envelope(S)))
                if w is None:
                    assert len(S)>1,case
                    group(S[:len(S)//2]);group(S[len(S)//2:])
                    return
                cert.append(w)
            records.append([len(S),cert])
        else:
            size,cert=records[used]
            assert type(size)==int and 1<=size<=len(S)
            if size<len(S):
                group(S[:size]);group(S[size:])
                return
        assert len(cert)==len(cases)
        C=envelope(S)
        for case,w in zip(cases,cert):assert check(matrix(case,C),w)
        used+=1
        print("group",used,"cells",len(S),"verified",len(cert),flush=True)
    cuts=list(map(Q,['1','1.25','1.5','1.75','2','3']))
    for g,G in zip(cuts,cuts[1:]):group(list(bounds(g,G)))
    assert used==len(records)
    if make:path.write_text(json.dumps(records,separators=(',',':'))+'\n')
    print("PASS",used*len(cases),"six-year infeasibility certificates")
if __name__=='__main__':run()
