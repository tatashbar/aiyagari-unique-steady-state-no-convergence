"""Optional floating-point illustration (NumPy, SciPy). Part of no proof.
Mixes every row of the base transition matrix with weight eps on the uniform distribution, renormalizes labor,
solves the household problem on a grid and follows the two-cycle of Theorem 2 as eps rises from zero.
Also locates the stationary clearing returns on a grid of 53 returns between .0101 and .6."""
import numpy as np
from scipy.optimize import fsolve,brentq
b=.1163;gam=1/b;lb=(1-1/b)*np.log(4);al=1968/348743
P0=np.zeros((5,5));P0[0,1]=P0[1,2]=P0[2,3]=1;P0[3,0]=P0[3,4]=.5;P0[4,0]=1
Y0=np.array([8004,2003,819,45,6000])/8000;pi0=np.array([2,2,2,2,1])/9;Yb=pi0@Y0;Ks=.041*2/9
def econ(eps):
    P=(1-eps)*P0+eps/5;w,v=np.linalg.eig(P.T);pi=np.real(v[:,np.argmax(w.real)]);pi/=pi.sum()
    return P,pi,Y0*Yb/(pi@Y0)
s=np.r_[0,np.geomspace(1e-7,2.5,4000)]
def pols(P,Y,R,w,it=60):
    k=len(R);pol=[[(np.r_[0,1e3],np.r_[0,1e3])]*5]*k
    for _ in range(it):
        new=[]
        for p in range(k):
            q=(p+1)%k;cn=np.array([np.interp(R[q]*s+w[q]*Y[j],*pol[q][j]) for j in range(5)]);row=[]
            for i in range(5):
                js=np.nonzero(P[i])[0];L=-gam*np.log(cn[js])+np.log(P[i,js])[:,None];m=L.max(0)
                c=np.exp(-(lb+np.log(R[q])+m+np.log(np.exp(L-m).sum(0)))/gam);row.append((np.r_[0,c+s],np.r_[0,c]))
            new.append(row)
        pol=new
    return pol
def means(P,pi,Y,R,w):
    # exact history tree from zero wealth n dates back, small-probability branches merged by linear splitting on a grid
    k=len(R);pol=pols(P,Y,R,w);g=np.r_[0,np.geomspace(1e-6,2.,6000)]
    T=[]
    for p in range(k):
        rows=[]
        for i in range(5):
            cash=R[p]*g+w[p]*Y[i];sv=np.maximum(cash-np.interp(cash,*pol[p][i]),0)
            j=np.clip(np.searchsorted(g,sv)-1,0,len(g)-2);lam=(sv-g[j])/(g[j+1]-g[j]);rows.append((j,lam))
        T.append(rows)
    mu=np.zeros((5,len(g)));mu[:,0]=pi;p=0;out=[0]*k
    for t in range(60*k):
        new=np.zeros_like(mu)
        for i in range(5):
            j,lam=T[p][i];h=np.zeros(len(g));np.add.at(h,j,mu[i]*(1-lam));np.add.at(h,j+1,mu[i]*lam);new+=P[i][:,None]*h
        mu=new;p=(p+1)%k;out[p]=(mu@g).sum()
    return out
x0=np.array([1.00314,.996773]);last=0
for eps in (0,1e-21,1e-20,2e-20,5e-20,1e-19,1e-16):
    P,pi,Y=econ(eps)
    F=lambda R:(R-.01)*means(P,pi,Y,[R],[1.])[0]*4.5-.00984
    def res(z):
        x=[np.exp(z[0]+z[1]),np.exp(z[0]-z[1])]
        R=[.01+.24*u**(al-1) for u in x];w=[u**al for u in x];m=means(P,pi,Y,R,w);e=[m[i]/Ks-x[i] for i in (0,1)]
        return [(e[0]+e[1])/2,(e[0]-e[1])/2/z[1]]   # divided residual: excludes the stationary solution
    best=None
    for v in (np.log(x0[0]/x0[1])/2,.001,.012):
        try: z,info,ier,_=fsolve(res,[np.log(x0[0]*x0[1])/2,v],full_output=True)
        except Exception: continue
        if np.abs(info['fvec']).max()<1e-8 and abs(z[1])>1e-4: best=z;break
    gr=np.r_[np.linspace(.0101,.24,24),np.linspace(.245,.255,11),np.linspace(.26,.6,18)];v=np.array([F(r) for r in gr])
    ch=np.nonzero(np.sign(v[1:])!=np.sign(v[:-1]))[0]
    rt=[round(brentq(F,gr[c],gr[c+1],xtol=1e-9),7) for c in ch]
    if best is None: print('weight',eps,'stationary returns',rt,'no two-cycle located',flush=True)
    else:
        a=abs(best[1]);x0=np.exp([best[0]+a,best[0]-a]);print('weight',eps,'stationary returns',rt,'two-cycle ratio %.6f'%np.exp(2*a),flush=True)
