"""Exact period-two certificate. Python 3, standard library only.
All arithmetic is outward rounded on the lattice 10^-36 Z.
The decimal root guesses are checked with integer powers before use.
Income, individual consumption and wealth use units 9/2. Capital uses units 1.
"""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
S = 10**36

class I:
    """Closed interval with integer endpoints scaled by S."""
    def __init__(self, a, b):
        assert type(a) is int and type(b) is int and a <= b
        self.a, self.b = a, b
    def __add__(self, other):
        t = iv(other)
        return I(self.a + t.a, self.b + t.b)
    __radd__ = __add__
    def __neg__(self):
        return I(-self.b, -self.a)
    def __sub__(self, other):
        return self + (-iv(other))
    def __rsub__(self, other):
        return (-self) + other
    def __mul__(self, other):
        t = iv(other)
        z = [a*b for a in (self.a, self.b) for b in (t.a, t.b)]
        return I(min(z)//S, -((-max(z))//S))
    __rmul__ = __mul__
    def __truediv__(self, other):
        t = iv(other)
        assert t.a*t.b > 0, 'division across zero'
        return self * I(S*S//t.b, -((-S*S)//t.a))
    def __rtruediv__(self, other):
        return iv(other)/self
    def __repr__(self):
        def fmt(a):
            return ('-' if a < 0 else '') + f'{abs(a)//S}.{abs(a)%S:036d}'
        return '[' + fmt(self.a) + ', ' + fmt(self.b) + ']'
    def inside(self, lo, hi):
        assert Q(lo)*S < self.a and self.b < Q(hi)*S, (self, lo, hi)

def iv(x):
    if isinstance(x, I):
        return x
    assert type(x) in (int, str, Q)
    t = Q(x)*S
    return I(t//1, -((-t)//1))

def root(x, n, guess):
    z = iv(guess).a - 8
    assert 0 < z**n <= x.a * S**(n-1)
    assert x.b * S**(n-1) <= (z+16)**n
    return I(z, z+16)

class D:
    """A primal value and one directional derivative."""
    def __init__(self, val, der=0):
        self.v = iv(val)
        self.d = iv(der)
    def __add__(self, t):
        t = dual(t)
        return D(self.v+t.v, self.d+t.d)
    __radd__ = __add__
    def __neg__(self):
        return D(-self.v,-self.d)
    def __sub__(self, t):
        return self+(-dual(t))
    def __mul__(self, t):
        t = dual(t)
        return D(self.v*t.v, self.d*t.v+self.v*t.d)
    __rmul__ = __mul__
    def __truediv__(self, t):
        t = dual(t)
        z = self.v/t.v
        return D(z, (self.d-z*t.d)/t.v)

def dual(x):
    return x if isinstance(x, D) else D(x)

share = iv('.0005')
retained = iv('.01')
K = [1, 20]
w = [iv(1), root(iv(20), 2000, '1.001498988498571467010027047041541507')]
R = [retained + iv('.09') * w[i]/K[i] for i in range(2)]
g = [iv('.025'), root(R[1]*10, 50, '.962124778999428694747665833671791369')/40]
assert R[0].a == R[0].b == S//10
R[1].inside('.01450','.01451')
g[1].inside('.024','.025')
print('Wage multipliers, gross returns, consumption growth:',w,R,g)

def evaluate(e, direction=None, check=False):
    # Differentiate with respect to log K_direction, keeping e fixed.
    W, T, G = [], [], []
    for i in range(2):
        dr = (R[i]-retained)*(share-1) if i == direction else iv(0)
        W.append(D(w[i], w[i]*share if i == direction else 0))
        T.append(D(R[i], dr))
        G.append(D(g[i], g[i]*dr/(50*R[i])))
    supply = [D(0), D(0)]
    C, A = [], []
    for start in range(2):
        ages = [(start + j)%2 for j in range(4)]
        income = [W[i]*e[j] for j,i in enumerate(ages)]
        pv, path = [D(1)], [D(1)]
        for i in ages[1:]:
            pv.append(pv[-1]/T[i])
            path.append(path[-1]*G[i])
        c = sum(x*y for x,y in zip(pv,income))/sum(x*y for x,y in zip(pv,path))
        cs = [c*z for z in path]
        a, aa = D(0), []
        for j,i in enumerate(ages):
            a = T[i]*a + income[j]-cs[j]
            aa.append(a)
            if j < 3:
                supply[1-i] += a
        C.append([x.v for x in cs])
        A.append([x.v for x in aa])
        if check:
            print('start', start, 'consumptions', C[-1], 'outgoing assets', A[-1])
            for z in A[-1][:3]:
                z.inside('.003',20)
            for z in C[-1]:
                z.inside('.0001',180)
            C[-1][0].inside(100,180)
            C[-1][3].inside(0,'.003')
            assert a.v.a <= 0 <= a.v.b   # zero exactly by the PV identity
    if check:
        for i in range(2):
            # Global reset: normalized wealth <= 200, all income < 176.
            for z in list(e)+[iv(1)]:
                (z*w[i]).inside(0,176)
            assert R[i].b * 200 + 176*S < 200*S
            # At state 3, successors are state 0 or extra state Z.
            worst3 = (R[i]*200 + w[i]*e[3]) * g[1-i]
            assert worst3.b < min(C[1-i][0].a, w[1-i].a)
            # At Z the successor is 0.
            worstZ = (R[i]*200 + w[i]) * g[1-i]
            assert worstZ.b < C[1-i][0].a
            assert supply[i].v.a <= K[i]*S <= supply[i].v.b
    return supply

def det(M):
    u,v,z = M
    return (u[0]*(v[1]*z[2]-v[2]*z[1])
          + u[1]*(v[2]*z[0]-v[0]*z[2])
          + u[2]*(v[0]*z[1]-v[1]*z[0]))

# Column j = [1, low supply per unit e_j, high supply per unit e_j].
cols = [[iv(1)] + [x.v for x in evaluate([int(j == k) for k in range(4)])]
        for j in range(4)]
e3 = iv('.00037')
rhs = [u-e3*v for u,v in zip([iv('179.41'), iv(1), iv(20)], cols[3])]
delta = det(cols[:3])
delta.inside(-6136,-6135)
print('determinant of income system', delta)
e = [det(cols[:j]+[rhs]+cols[j+1:3])/delta for j in range(3)] + [e3]
print('normalized incomes', e)
for t,lo,hi in zip(e,[174,4,'.12','.00036'],[175,5,'.13','.00038']):
    t.inside(lo,hi)
assert (1-share).a*180 == (iv('179.41')+iv('.5')).a  # exact terminating decimals
evaluate(e, check=True)
# Column directions for excess capital supply, ordered L then H.
J = [[v.d - (K[i] if i==j else 0) for i,v in enumerate(evaluate(e,j))]
     for j in range(2)]
jac = J[0][0]*J[1][1]-J[0][1]*J[1][0]
print('Jacobian columns', J)
print('determinant in log capital',jac)
jac.inside('-.70585e2','-.70584e2')
print('PASS')
