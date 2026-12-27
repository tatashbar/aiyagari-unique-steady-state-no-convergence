"""Optional numerical check of the arbitrary-ratio construction. Not part of proof."""
import numpy as np

def system(x,k,t):
    E=x[0]; U=x[1:3]; V=x[3:5]; B=x[5:7]
    W=k**(t*t); r=t+(1-t)*W/k; f=r**t
    C=W*E-t*U
    l=(f[::-1]*C+V-t*r[::-1]*U)/W[::-1]
    m=(f*f[::-1]*C+B-r*V)/W
    n=(f*f[::-1]**2*C-r[::-1]*B)/W[::-1]
    y=np.array([E+t*(l[0]+t*m[0]+t*t*n[0]+.5)-(1-t)*(1-t*t),U[1]-.5,l[0]-l[1],m[0]-m[1],n[0]-n[1],*(U+V[::-1]+t*B-k[::-1])])
    return y,np.r_[l,m,n]

def solve(M,t):
    k=np.array([1.,M])
    y0=system(np.zeros(7),k,t)[0]
    J=np.stack([system(e,k,t)[0]-y0 for e in np.eye(7)],axis=1)
    x=np.linalg.solve(J,-y0)
    print('M,t',M,t,'parameters',x,'normalized incomes',system(x,k,t)[1][::2])
    p,q,d=np.array([1.5,1,1-.5/M])
    print('approx q:', (system(x,k,t)[1][2]-x[0])/t, 'limit:',1.5+M+.5/M-np.log(M)+(1+M)*np.log(M)/(M-1))

if __name__=='__main__':
    for M in (2,5,20,100):
        for t in (1.e-3,1.e-7):
            solve(M,t)
