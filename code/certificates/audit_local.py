"""Independent check by differentiating the complete household equations.
Run python3 audit_local.py with no dependencies. All divisions are rational.
"""
from fractions import Fraction as Q

def solve(table):
    m = [[Q(x) for x in row] for row in table]
    for k in range(len(m)):
        i = next(i for i in range(k, len(m)) if m[i][k])
        m[k], m[i] = m[i], m[k]
        pivot = m[k][k]
        m[k] = [z / pivot for z in m[k]]
        for i in range(len(m)):
            if i != k:
                m[i] = [x - m[i][k]*y for x,y in zip(m[i],m[k])]
    return [row[-1] for row in m]

R = Q(1,4)
C = [R**i for i in range(4)]
Y = [Q(2001,2000),Q(2003,8000),Q(819,8000),Q(9,1600)]
M = Q(3,4)
A = [Q(0)]
for y,c in zip(Y,C):
    A.append(R*A[-1]+y-c)
assert A[-1]==0 and min(A[1:4])>0 and sum(A)==Q(41,1000)
assert R*C[-1]<min(M,C[0]) and R*M<C[0]
rental = Q(6,25)
alpha = rental*sum(A)/(rental*sum(A)+sum(Y)+M/2)
assert alpha==Q(1968,348743)
dR = rental*(alpha-1)

def response(p, b):
    # Unknowns = 4 consumption log changes and 3 asset level changes
    # in each of two cohorts indexed by their respective start dates.
    table=[]
    for j in range(2):
        for i in range(4):
            row=[0]*15
            row[7*j+i]=C[i]
            if i<3: row[7*j+4+i]=1
            if i>0: row[7*j+3+i]=-R
            row[-1]=p[(i+j)%2]*(alpha*Y[i]+dR*A[i])
            table.append(row)
            if i<3:
                row=[0]*15
                row[7*j+i]=-1
                row[7*j+i+1]=1
                row[-1]=b*dR/R*p[(i+j+1)%2]
                table.append(row)
    sol=solve(table)
    return [sum(sol[7*((t-i)%2)+3+i] for i in [1,2,3])-p[t]*sum(A)
            for t in [0,1]]

p=[1,-1]
d0=response(p,0)[0]
slope=response(p,1)[0]-d0
b=-d0/slope
assert b==Q(329105459,2829684000)
assert slope==Q(-2829684000,5579888000)
assert response(p,b)==[0,0]
assert response([1,1],b)==[Q(-699398057,47429048000)]*2
print("PASS. b* =",b,"alternating slope =",slope,"common response =",response([1,1],b)[0])
