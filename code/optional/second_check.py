"""Second check, written separately from the certificates (SymPy, mpmath). Part of no proof.
A: limits of Section 5.1 by computer algebra. B, C, D: the constructions at 60 digits by shooting.
E: sign of stationary clearing outside [.249,.251] by a second interval program, and sampled slopes inside."""
import sympy as sp, mpmath as mp, itertools
from mpmath import iv
print("== A. Section 5, symbolic")
t,x,y,X,Y,M=sp.symbols('t x y X Y M',positive=True)
E1,L1,D1,N1=sp.symbols('E1 L1 D1 N1')
def Fstart(x,y):
    # first-order expansion in t with E=1+tE1.. (design), eliminate assets numerically in series
    E=1+t*E1; L=sp.Rational(3,2)+t*L1; D=1+t*D1; N=1-1/(2*M)+t*N1
    W=lambda k:k**(t*t); r=lambda k:t+(1-t)*W(k)/k; f=lambda k:sp.exp(t*sp.log(r(k)))
    return E,L,D,N,W,r,f
def F(x,y):
    E,L,D,N,W,r,f=Fstart(x,y)
    ser=lambda e:sp.series(e,t,0,2).removeO()
    # V zero order both starts=1/2: V=W_j L-f_j C+t r_j U, U=y-V_opp-tB
    U0=y-sp.Rational(1,2)
    C=W(x)*E-t*U0
    V=ser(W(y)*L-f(y)*C+t*r(y)*U0)
    B=ser(W(x)*D-f(x)*f(y)*C+r(x)*V)
    return x*y*(r(y)*B+W(y)*N-f(x)*f(y)**2*C)
FL=F(X,Y);FH=F(Y,X)
z0=lambda e:sp.simplify(e.subs(t,0))
print("F_i(0) ok:",sp.simplify(z0(FL)-(sp.Rational(1,2)-X*Y/(2*M)))==0, sp.simplify(z0(FH)-z0(FL))==0)
d=lambda e:sp.simplify(sp.diff(e,t).subs(t,0))
P=X*Y;q=D1-E1
claim=(X-Y)*(q-sp.Rational(3,2)-P-1/(2*P)+sp.log(P))+(1+P)*sp.log(Y/X)
print("divided equation ok:",sp.simplify(sp.expand_log(d(FL)-d(FH)-claim,force=True))==0)
print("== B. Section 5, design at small t, 60 digits, finite-difference Jacobian of clearing")
mp.mp.dps=60
def supplies(K,inc,al,d_,A_a,bg,cZ=None,full=False):
    # inc[h] earnings at wage multiplier 1; A_a = alpha*A ; bg(R)=growth
    W=[k**al for k in K];R=[d_+A_a*k**(al-1) for k in K];G=[bg(r) for r in R]
    S=[mp.mpf(0)]*2;out=[]
    for i in range(2):
        ph=[(i+h)%2 for h in range(4)]
        # shooting solution: assets linear in c0
        def run(c):
            a=mp.mpf(0);A=[]; cs=[]
            for h in range(4):
                if h: c=c*G[ph[h]]
                a=R[ph[h]]*a+W[ph[h]]*inc[h]-c;A.append(a);cs.append(c)
            return A,cs
        e0=run(mp.mpf(0))[0][3];e1=run(mp.mpf(1))[0][3];c=e0/(e0-e1)
        A,cs=run(c);out.append((A,cs))
        for h in range(3):S[1-ph[h]]+=A[h]
    return (S,out,R,G,W) if full else S
def jac(K,args,h=mp.mpf(10)**-25):
    J=mp.matrix(2)
    for j in range(2):
        a=list(K);b=list(K);a[j]+=h;b[j]-=h
        Sa,Sb=supplies(a,*args),supplies(b,*args)
        for i in range(2):J[i,j]=(Sa[i]-Sb[i])/(2*h)-(i==j)
    return J
for MM in (mp.mpf('1.01'),2,20,1000):
  for tt in (mp.mpf('1e-2'),mp.mpf('1e-4'),mp.mpf('1e-6')):
    K=[mp.mpf(1),mp.mpf(MM)];W=[k**(tt*tt) for k in K];r=[tt+(1-tt)*W[i]/K[i] for i in (0,1)];f=[z**tt for z in r]
    def eq(v):
        E,U,V,B=v[0],v[1:3],v[3:5],v[5:7];o=[]
        C=[W[i]*E-tt*U[i] for i in (0,1)]
        L=[(f[1-i]*C[i]+V[i]-tt*r[1-i]*U[i])/W[1-i] for i in (0,1)]
        D=[(f[0]*f[1]*C[i]+B[i]-r[i]*V[i])/W[i] for i in (0,1)]
        N=[(f[i]*f[1-i]**2*C[i]-r[1-i]*B[i])/W[1-i] for i in (0,1)]
        return [L[0]-L[1],D[0]-D[1],N[0]-N[1],U[1]-.5]+[U[i]+V[1-i]+tt*B[i]-K[1-i] for i in (0,1)]+[E+tt*(L[0]+tt*D[0]+tt**2*N[0]+.5)-(1-tt)*(1-tt*tt)],(E,L[0],D[0],N[0])
    b0=mp.matrix(eq([mp.mpf(0)]*7)[0]);A=mp.matrix(7)
    for j in range(7):
        c=mp.matrix(eq([mp.mpf(int(k==j)) for k in range(7)])[0])-b0
        for i in range(7):A[i,j]=c[i]
    v=list(mp.lu_solve(A,-b0));E,L,D,N=eq(v)[1]
    inc=[E/tt,L,tt*D,tt*tt*N]
    args=(inc,tt*tt,tt*tt,tt*(1-tt),lambda R,tt=tt:(tt**(1/tt-1)*R)**tt)
    S,out,R,G,WW=supplies(K,*args,full=True)
    ok=min(inc)>0 and all(min(o[0][:3])>0 for o in out) and all(G[i]*max(o[1][3] for o in out)<min(1,min(o[1][0] for o in out)) and G[i]*max(WW)<min(o[1][0] for o in out) for i in (0,1)) and max(R)<1
    print("M",mp.nstr(mp.mpf(MM),5),"t",mp.nstr(tt,3),"clearing err",mp.nstr(max(abs(S[0]-K[0]),abs(S[1]-K[1])),3),"checks",ok,"det",mp.nstr(mp.det(jac(K,args)),6))
print("== C. Twentyfold example")
al=mp.mpf(1)/2000;bg=lambda R:(10*R)**(mp.mpf(1)/50)/40
base=lambda e:supplies([mp.mpf(1),mp.mpf(20)],e,al,mp.mpf('.01'),mp.mpf('.09'),bg)
e3=mp.mpf('.00037');cols=[base([mp.mpf(int(k==j)) for k in range(4)]) for j in range(4)]
A=mp.matrix([[1,1,1],[cols[j][0] for j in range(3)],[cols[j][1] for j in range(3)]])
s=mp.lu_solve(A,mp.matrix([mp.mpf('179.41')-e3,1-e3*cols[3][0],20-e3*cols[3][1]]));e=list(s)+[e3]
S,out,R,G,W=supplies([mp.mpf(1),mp.mpf(20)],e,al,mp.mpf('.01'),mp.mpf('.09'),bg,full=True)
print("det",mp.nstr(mp.det(A),10),"e",[mp.nstr(z,10) for z in e],"S",[mp.nstr(z,20) for z in S])
for o in out:print([mp.nstr(z,8) for z in o[0]],[mp.nstr(z,8) for z in o[1]])
Jk=jac([mp.mpf(1),mp.mpf(20)],(e,al,mp.mpf('.01'),mp.mpf('.09'),bg));print("det in log K",mp.nstr(mp.det(Jk)*20,10))
print("== D. Small cycle, fixed preferences")
Yv=[mp.mpf(n)/8000 for n in (8004,2003,819,45)];al=mp.mpf(1968)/348743;b=mp.mpf('.1163')
bg=lambda R:(4*R)**b/4;sc=mp.mpf(41)/1000
g=lambda h,l:[u/sc-k for u,k in zip(supplies([h,l],Yv,al,mp.mpf('.01'),mp.mpf('.24'),bg),(h,l))]
rt=mp.findroot(g,(mp.mpf('1.0031'),mp.mpf('.9968')));print([mp.nstr(z,25) for z in rt],"ratio",mp.nstr(rt[0]/rt[1],12))
S,out,R,G,W=supplies(list(rt),Yv,al,mp.mpf('.01'),mp.mpf('.24'),bg,full=True)
for i,o in enumerate(out):print([mp.nstr(z,10) for z in o[0]],[mp.nstr(z,8) for z in o[1]],"resets",all(G[k]*o[1][3]<min(mp.mpf('.75')*W[k],out[k][1][0]) and G[k]*mp.mpf('.75')*W[1-k]<out[k][1][0] for k in (0,1)))
print("== E. Stationary clearing: second interval program (mpmath iv, 30 digits)")
iv.dps=30
Yi=[iv.mpf(n)/8000 for n in (8004,2003,819,45)]
bi=iv.mpf(['0.11628','0.11631'])
def parts():
    for m in range(8):
        cut=[0]+[k+1 for k in range(3) if m>>k&1]+[4];yield list(zip(cut,cut[1:]))
def leaf(lo,hi,sign):
    R=iv.mpf([lo,hi]);kept=0
    if lo==0:return False
    g=iv.exp(bi*iv.log(4*R))/4
    for p in parts():
        prev=None;tot=iv.mpf(0);bad=False
        for s,e in p:
            n=e-s
            C=sum((Yi[s+j]/R**j for j in range(n)),iv.mpf(0))/sum(((g/R)**j for j in range(n)),iv.mpf(0))
            a=iv.mpf(0)
            if prev is not None and (g*prev).a>C.b:bad=True;break
            # assets backward from zero end: a_k=(c_{k}-y_k+a_{k+1})/R
            nxt=iv.mpf(0);A=[]
            for j in range(n-1,0,-1):
                nxt=(C*g**j-Yi[s+j]+nxt)/R;A.append(nxt)
            if any(z.b<0 for z in A):bad=True;break
            tot+=sum(A,iv.mpf(0));prev=C*g**(n-1)
        if bad:continue
        kept+=1
        Fv=(R-iv.mpf('0.01'))*tot-iv.mpf('0.00984')
        if sign<0 and not Fv.b<0:return False
        if sign>0 and not Fv.a>0:return False
    assert kept;return True
def cover(lo,hi,sign):
    st=[(mp.mpf(lo),mp.mpf(hi),0)];n=0;md=0
    while st:
        l,h,dp=st.pop()
        if leaf(l,h,sign):n+=1;md=max(md,dp)
        else:
            assert dp<40;m=(l+h)/2;st+=[(l,m,dp+1),(m,h,dp+1)]
    print(lo,hi,"sign",sign,"leaves",n,"depth",md,flush=True)
cover('.01','.249',-1);cover('.251','.6',1)
# centre: derivative bound by the analytic formula d/dR of each a_k, finite interval quotients
import time
mp.mp.dps=40
def Fpt(R,bb):
    best=None
    g=(4*R)**bb/4
    Y=[mp.mpf(n)/8000 for n in (8004,2003,819,45)];cnt=0
    for p in parts():
        prev=0;tot=0;ok=True
        for s,e in p:
            n=e-s;C=sum(Y[s+j]/R**j for j in range(n))/sum((g/R)**j for j in range(n))
            if g*prev>C:ok=False;break
            a=mp.mpf(0);
            for j in range(n-1):
                a=R*a+Y[s+j]-C*g**j
                if a<0:ok=False;break
                tot+=a
            if not ok:break
            prev=C*g**(n-1)
        if ok:cnt+=1;best=(R-mp.mpf('.01'))*tot-mp.mpf('.00984')
    assert cnt==1,(R,cnt);return best
for bb in ('.11628','.1163','.11631'):
    v=[Fpt(mp.mpf('.249')+mp.mpf(k)*mp.mpf('.000001')*2,mp.mpf(bb)) for k in range(1001)]
    s=[(v[k+1]-v[k])/mp.mpf('.000002') for k in range(1000)]
    print("b",bb,"central slope range",mp.nstr(min(s),8),mp.nstr(max(s),8),"F(1/4)",mp.nstr(Fpt(mp.mpf('.25'),mp.mpf(bb)),3))
g6=(mp.mpf('2.4'))**(mp.mpf('.11628'))/4;print("g(.6)>=",mp.nstr(g6,8),"bound at (.6,.275)",mp.nstr(mp.mpf('.59')*(mp.mpf('.275')*mp.mpf('1.0005')-mp.mpf('.250375'))/mp.mpf('.875'),8))
