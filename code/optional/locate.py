"""High precision location only. The actual proof is in certificates/cycle.py."""
import mpmath as m
m.mp.dps=60
a=m.mpf(1968)/348743
b=m.mpf('0.1163')
Y=list(map(m.mpf,['1.0005','.250375','.102375','.005625']))
def F(h,l):
    x=h,l
    r=[m.mpf('.01')+m.mpf('.24')*u**(a-1) for u in x]
    w=[u**a for u in x]
    E=[-m.mpf('.041')*u for u in x]
    for t in range(2):
        J=[t,1-t,t,1-t]
        p=[m.mpf(1)]
        g=[m.mpf(1)]
        for j in J[1:]:
            p.append(p[-1]*r[j])
            g.append(g[-1]*(4*r[j])**b/4)
        c=sum(Y[i]*w[j]/p[i] for i,j in enumerate(J))/sum(g[i]/p[i] for i in range(4))
        A=0
        for i,j in enumerate(J[:-1]):
            A=r[j]*A+w[j]*Y[i]-c*g[i]
            E[1-j]+=A
    return tuple(E)
v=m.findroot(F,(1.00314,.99677))
print(v)
print(m.inverse(m.mp.jacobian(F,v)))
