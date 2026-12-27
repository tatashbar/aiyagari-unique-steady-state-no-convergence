"""Separate floating-point checks (NumPy, mpmath). Not part of any proof.
A. Household problem solved by policy iteration on the Euler equation (endogenous grid), without the spell formula:
   stationary clearing on a grid of returns, the small cycle, the twentyfold example.
B. Limits in the rank argument of the analytical construction, by finite differences at 60 digits."""
import numpy as np, mpmath as m
P=np.zeros((5,5)); P[0,1]=P[1,2]=P[2,3]=1; P[3,0]=P[3,4]=.5; P[4,0]=1
def policies(R,w,Y,lbR,gam,B,n=3000):
    # R,w,lbR indexed by phase; lbR = log(beta*R). Returns consumption functions on cash grids.
    k=len(R); s=np.r_[0,np.geomspace(1e-7,B,n)]
    pol=[[(np.r_[0,1e3],np.r_[0,1e3]) for i in range(5)] for p in range(k)]
    for it in range(60):
        new=[]
        for p in range(k):
            q=(p+1)%k; cn=np.array([np.interp(R[q]*s+w[q]*Y[j],*pol[q][j]) for j in range(5)]); row=[]
            for i in range(5):
                js=np.nonzero(P[i])[0]
                L=-gam*np.log(cn[js])+np.log(P[i,js])[:,None]
                mx=L.max(0); c=np.exp(-(lbR[q]+mx+np.log(np.exp(L-mx).sum(0)))/gam)
                row.append((np.r_[0,c+s],np.r_[0,c]))
            new.append(row)
        pol=new
    return pol
def path(pol,R,w,Y,start):
    k=len(R);a=0;out=[]
    for i in range(4):
        p=(start+i)%k; cash=R[p]*a+w[p]*Y[i]; a=max(cash-np.interp(cash,*pol[p][i]),0); out.append(a)
    zs=[w[p]*Y[4]-np.interp(w[p]*Y[4],*pol[p][4]) for p in range(k)]
    return out,zs
Y=np.array([8004,2003,819,45,6000])/8000; b=.1163; gam=1/b; lb=(1-1/b)*np.log(4)
print('A1 stationary clearing residual F(R) (target 0 only at .25)')
prev=None
for R in [.0101,.02,.05,.1,.15,.2,.23,.245,.249,.25,.251,.255,.27,.3,.35,.4,.5,.6]:
    pol=policies([R],[1],Y,[lb+np.log(R)],gam,3); o,z=path(pol,[R],[1],Y,0)
    print(R,'%.7f'%((R-.01)*sum(o)-.00984),'saving at 3, Z: %.1e %.1e'%(o[3],z[0]))
al=1968/348743; x=[1.003139902969355721953,.996773381639908479725]
R=[.01+.24*u**(al-1) for u in x]; w=[u**al for u in x]
pol=policies(R,w,Y,[lb+np.log(r) for r in R],gam,3); o=[path(pol,R,w,Y,p)[0] for p in (0,1)]
for i in (0,1): print('A2 small cycle: supply/S, x', (o[1-i][0]+o[i][1]+o[1-i][2])/.041,x[i])
e=np.array([174.901763474982771,4.380190883141016,.127675641876213,.00037,1]); K=[1,20.]
R=[.01+.09*k**(.0005-1) for k in K]; w=[k**.0005 for k in K]
lb=np.log(10)-50*np.log(40); pol=policies(R,w,e,[lb+np.log(r) for r in R],50,200)
oo=[path(pol,R,w,e,p) for p in (0,1)]; o=[q[0] for q in oo]
print('A3 twentyfold supplies',[o[1-i][0]+o[i][1]+o[1-i][2] for i in (0,1)],'last saving',[q[3] for q in o],[q[1] for q in oo])
m.mp.dps=60
def design(M,t):
    M=m.mpf(M);t=m.mpf(t);Kk=[m.mpf(1),M];W=[k**(t*t) for k in Kk];r=[t+(1-t)*W[i]/Kk[i] for i in (0,1)];f=[q**t for q in r]
    def res(*v):
        E,UL,UH,VL,VH,BL,BH=v;U=[UL,UH];V=[VL,VH];B=[BL,BH]
        L=[];D=[];N=[]
        for i in (0,1):
            j=1-i;C=W[i]*E-t*U[i]
            L.append((f[j]*C+V[i]-t*r[j]*U[i])/W[j]);D.append((f[i]*f[j]*C+B[i]-r[i]*V[i])/W[i]);N.append((f[i]*f[j]**2*C-r[j]*B[i])/W[j])
        return [L[0]-L[1],D[0]-D[1],N[0]-N[1],UH-.5,UL+VH+t*BL-M,UH+VL+t*BH-1,E+t*(L[0]+t*D[0]+t*t*N[0]+m.mpf(1)/2)-(1-t)*(1-t*t)],(E,L[0],D[0],N[0])
    z=res(*[0]*7)[0];A=m.matrix(7,7)
    for c in range(7):
        q=res(*[int(c==d) for d in range(7)])[0]
        for d in range(7):A[d,c]=q[d]-z[d]
    s=m.lu_solve(A,-m.matrix(z));return res(*s)[1]
def Fs(X,Yy,t,des):
    E,L,D,N=des;t=m.mpf(t);k=[X,Yy];W=[u**(t*t) for u in k];r=[t+(1-t)*W[i]/k[i] for i in (0,1)];f=[q**t for q in r]
    # solve for U,V,B: linear
    def res(v):
        U=v[:2];V=v[2:4];B=v[4:]
        o=[U[0]+V[1]+t*B[0]-k[1],U[1]+V[0]+t*B[1]-k[0]]
        for i in (0,1):
            j=1-i;C=W[i]*E-t*U[i]
            o+=[f[j]*C+V[i]-t*r[j]*U[i]-W[j]*L,f[i]*f[j]*C+B[i]-r[i]*V[i]-W[i]*D]
        return o
    z=res([m.mpf(0)]*6);A=m.matrix(6,6)
    for c in range(6):
        q=res([m.mpf(int(c==d)) for d in range(6)])
        for d in range(6):A[d,c]=q[d]-z[d]
    v=m.lu_solve(A,-m.matrix(z));Fv=[]
    for i in (0,1):
        j=1-i;C=W[i]*E-t*v[i];Fv.append(X*Yy*(r[j]*v[4+i]+W[j]*N-f[i]*f[j]**2*C))
    return Fv
print('B divided equation: finite t against the printed limit')
for M in (2,5,20):
    t=m.mpf(10)**-20;des=design(M,t);q=(des[2]-des[0])/t
    for X,Yy in ((1,M),(m.mpf('1.1'),M*m.mpf('.8')),(m.mpf('.7'),M*m.mpf('1.3'))):
        X=m.mpf(X);Yy=m.mpf(Yy);F=Fs(X,Yy,t,des);p=X*Yy
        lim=(X-Yy)*(q-1.5-p-1/(2*p)+m.log(p))+(1+p)*m.log(Yy/X)
        print(M,m.nstr(X,4),m.nstr(Yy,4),m.nstr((F[0]-F[1])/t,15),m.nstr(lim,15),'F_L',m.nstr(F[0],10),m.nstr(.5-p/(2*M),10))
