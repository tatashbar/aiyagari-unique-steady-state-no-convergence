"""Optional floating-point illustration (NumPy). Part of no proof.
Mixes every row of the four-state transition matrix with weight eps on the uniform distribution, renormalizes labor,
solves the household problem by time iteration on a grid (no saving pattern imposed) and follows the two two-cycles.
"""
import numpy as np,json,sys
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
fx=json.load(open(str(__import__('pathlib').Path(__file__).resolve().parents[1])+'/four_state/first_cycle/exact_spell_large_independent.json'))
e0=np.array([float(F(v)) for v in fx['e']]);P0=np.array([[float(F(x)) for x in r] for r in fx['P']])
be,al,A,gam=.16,1/138,6.9,3.
G=np.concatenate([[0],np.geomspace(1e-7,8,2500)])
def setup(eps):
    P=(1-eps)*P0+eps/4; v=np.linalg.solve(np.vstack([(P.T-np.eye(4))[:3],np.ones(4)]),[0,0,0,1]);return P,v,e0/(v@e0)
def supply(K,P,pi,e,d):
    n=len(K);R=[d+al*A*k**(al-1) for k in K];w=[(1-al)*A*k**al for k in K]
    c=[np.array([R[t]*G+w[t]*e[i] for i in range(4)]) for t in range(n)]
    for it in range(400):
        new=[];err=0
        for t in range(n):
            u=(t+1)%n;m=be*R[u]*(P@(c[u]**-gam));cc=m**(-1/gam);out=[]
            for i in range(4):
                x=R[t]*G+w[t]*e[i];y=G+cc[i];o=np.where(x<=y[0],x,np.interp(x,y,cc[i]));out.append(np.minimum(o,x))
            new.append(np.array(out));err=max(err,abs(new[-1]/c[t]-1).max())
        c=new
        if err<1e-13:break
    s=[np.clip(R[t]*G+w[t]*e[:,None]-c[t],0,8) for t in range(n)]
    L=np.zeros((4,len(G)));L[:,0]=pi
    idx=[np.clip(np.searchsorted(G,x,'right')-1,0,len(G)-2) for x in s];wt=[(s[t]-G[idx[t]])/(G[idx[t]+1]-G[idx[t]]) for t in range(n)]
    K_=[0]*n
    for it in range(60):
        for t in range(n):
            N=np.zeros_like(L)
            for i in range(4):
                N[i]+=np.bincount(idx[t][i],L[i]*(1-wt[t][i]),len(G))+np.bincount(idx[t][i]+1,L[i]*wt[t][i],len(G))
            L=P.T@N;K_[(t+1)%n]=L.sum(0)@G
    return np.array(K_)
def cyc(eps,dd,x):
    pr=setup(eps)
    f=lambda x:supply(np.exp(x),*pr,dd)-np.exp(x)
    for it in range(12):
        r=f(x)
        if abs(r).max()<1e-9:break
        J=np.array([(f(x+h)-f(x-h))/2e-5 for h in np.eye(2)*1e-5]).T
        st=-np.linalg.solve(J,r);x=x+st*min(1,.1/abs(st).max())
    return x,abs(r).max()
def stat(eps,dd):
    pr=setup(eps);Rs=np.concatenate([np.linspace(dd+1e-4,.036,15),np.linspace(.0365,.0425,13),np.linspace(.043,.2,20)]);v=[]
    for R in Rs:
        K=((R-dd)/(al*A))**(1/(al-1));w=(1-al)*A*K**al;v.append((R-dd)*supply([K],*pr,dd)[0]/w-1/137)
    v=np.array(v);return int((np.sign(v[1:])!=np.sign(v[:-1])).sum()),bool(v[0]<0<v[-1])

a=np.log([1,1.001**414]);b=np.log([.98878768,1.52213800])
for t in [0,1e-11,3e-11,1e-10,1.5e-10,2e-10,2.5e-10,3e-10,4e-10,5e-10]:
    out=[]
    for q in (0,1):
        y,r=cyc(t,0,[a,b][q]);ok=r<1e-8 and y[1]-y[0]>.05
        if ok and q==0:a=y
        if ok and q==1:b=y
        out.append(round(float(np.exp(y[1]-y[0])),6) if ok else 'none found')
    print('weight',t,'capital ratios of the two cycles',out,'stationary sign changes',stat(t,0)[0],flush=True)
