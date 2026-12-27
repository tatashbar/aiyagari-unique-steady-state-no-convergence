from fractions import Fraction as F
R=h=F(1,4)
X=[h**i for i in range(4)]; A=[F(0),F(1,2000),F(1,2000),F(1,25),F(0)]; S=sum(A)
Y=[X[i]+A[i+1]-R*A[i] for i in range(4)]
d=F(99,100)
for M in [F(3,4)]:
 a=(R+d-1)*S/(sum(X)+M/2+d*S); r=(1-a)*(R+d-1)/R
 def diff(z,b):
  d=[-r*b*sum(z**j for j in range(1,i+1)) for i in range(4)]
  q=sum(R**(-i)*(z**i*(a*Y[i]-r*R*A[i])-d[i]*X[i]) for i in range(4))/4
  B=[F(0)]
  for i in range(4): B.append(z*(R*B[i]+a*Y[i]-r*R*A[i]-z**i*(q+d[i])*X[i]))
  assert B[-1]==0
  return sum(B)-S
 bstar=diff(-1,0)/(diff(-1,0)-diff(-1,1))
 print('M,a,r,Y',M,a,r,Y)
 for z in [-1,1]:
  for b in [0,1,F(1,5),F(1,20),bstar]: print('z,b',z,b,'diff',diff(z,b), float(diff(z,b)))
 print('bstar',bstar,float(bstar),'g',1/bstar,float(1/bstar))
assert bstar==F(329105459,2829684000)
assert diff(1,bstar)==F(-699398057,47429048000)
assert diff(-1,1)-diff(-1,0)==F(-707421,1394972)
print('PASS: benchmark derivatives verified by recurrence')
