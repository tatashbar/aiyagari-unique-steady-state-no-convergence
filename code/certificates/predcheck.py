"""Independent verification of the eight predictor regions.

Python 3, standard library. Run with python3 predcheck.py.
The proof uses one affine majorant of each score endpoint over the
whole rho interval, then exact maximization of quadratics. No grid
of persistence parameters or floating point computations is used.
"""
from fractions import Fraction as F


# beta0, alpha_max, delta_min, g, rho_lo, rho_hi, t, h in table order.
# All entries except g are in thousandths.
REGIONS = (
    (990, 250, 120, 4, 940, 955, 350, 390),
    (990, 250, 120, 5, 940, 960, 350, 360),
    (985, 270, 110, 4, 940, 960, 440, 470),
    (985, 270, 110, 5, 940, 960, 450, 430),
    (990, 300, 100, 5, 950, 960, 380, 430),
    (985, 260, 115, 5, 940, 960, 450, 410),
    (990, 250, 120, 4, 900, 960, 310, 450),
    (980, 250, 120, 4, 930, 950, 460, 470),
)
# Additional tests at strictly negative lower endpoints, in basis points.
NEGATIVE_CAPS = (-5, -7, -10, -9, -5, -8, -7, -11)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def majorant_root(y, g):
    """Produce an upper bound on y**(1/g). Only the final check matters."""
    require(y > 0 and g >= 1, "root input")
    scale = 10**12
    u = F(1)
    for _ in range(5):
        candidate = ((g - 1)*u + y/u**(g-1))/g
        u = F(-((-candidate*scale)//1), scale)
    require(u > 0 and u**g >= y, "root enclosure")
    return u


def endpoint_majorant(x, t, g, B, eps, center):
    """Return a rational intercept and slope majorizing L(x;r) in r.

    B=beta0*(1+floor). At X=1-t*(r*x+eps), for ANY u>0,
    X*(B*X)**(1/g) >= ((g+1)/g)*u*X - u**(g+1)/(g*B).
    The tangent point u is only selected for tightness.
    """
    A = 1 - t*x
    u = majorant_root(B*(1 - t*(center*x+eps)), g)
    slope = F(g+1, g)*u
    intercept = A*majorant_root(A, g) + u**(g+1)/(g*B)
    return intercept - slope*(1-t*eps), slope*t*x


def maximum(a, b, c, left, right):
    """Exact maximum of a + b*r + c*r**2 on a closed interval."""
    values = [a+r*(b+c*r) for r in (left, right)]
    if c < 0 and left < -b/(2*c) < right:
        values.append(a-b*b/(4*c))
    return max(values)


def verify(region, eps, floor):
    beta, alpha, delta, g, left, right, t, h = (
        v if i == 3 else F(v, 1000) for i, v in enumerate(region)
    )
    require(0 < beta < 1 and 0 < alpha < 1 and 0 < delta < 1, "primitives")
    require(g >= 1 and -delta < floor < 1/beta-1, "return range")
    require(0 < t < 1 and 0 < left < right < 1 and 0 <= eps < 1-right,
            "predictor parameters")
    B = beta*(1+floor)
    require(0 < B < 1, "convexity coefficient")
    center = (left+right)/2
    minus = endpoint_majorant(-1, t, g, B, eps, center)
    plus = endpoint_majorant(1, t, g, B, eps, center)

    # a(r)=a0+a1*r and b(r)=b0+b1*r
    a0, a1 = ((v+w)/2 for v, w in zip(minus, plus))
    b0, b1 = ((v-w)/2 for v, w in zip(minus, plus))
    for r in (left, right):
        a, b = a0+a1*r, b0+b1*r
        require(b > 0 and a-b*h < 0, "affine sign test")

    slacks = []
    for s in (floor, 1/beta-1):
        W = (1-alpha)*(s+delta)/alpha
        for x in (-1, 1):
            # W*(a-h*b)+s*a+b*(x+(1+s)*(eps-r*x))
            c0 = W*(a0-h*b0)+s*a0+b0*(x+(1+s)*eps)
            c1 = W*(a1-h*b1)+s*a1+b1*(x+(1+s)*eps)-b0*(1+s)*x
            c2 = -b1*(1+s)*x
            slacks.append(-maximum(c0, c1, c2, left, right))
    require(min(slacks) > 0, "strict return inequality")
    return min(slacks)


def example():
    f = (-1, 0, 1)
    pi = (F(46, 100), F(8, 100), F(46, 100))
    rho = F(94, 100)
    earnings = tuple(1+F(43, 100)*x for x in f)
    P = [[rho*int(i == j)+(1-rho)*pi[j] for j in range(3)] for i in range(3)]
    require(sum(pi) == 1 and min(earnings) > 0, "example positivity")
    for i in range(3):
        require(sum(P[i]) == 1 and min(P[i]) > 0, "example transition")
        require(sum(pi[j]*P[j][i] for j in range(3)) == pi[i], "invariance")
        require(sum(P[i][j]*f[j] for j in range(3)) == rho*f[i], "forecast")
    require(sum(p*y for p, y in zip(pi, earnings)) == 1, "normalization")
    require(sum(p*y*x for p, y, x in zip(pi, earnings, f)) == F(3956, 10000),
            "earnings moment")


if __name__ == "__main__":
    example()
    require(len(REGIONS) == len(NEGATIVE_CAPS) == 8, "row count")
    print("Exact lower bounds on inequality slack in billionths")
    print("row   zero/eps.00205   net_cap_bp   cap/eps.002")
    for i, (row, cap) in enumerate(zip(REGIONS, NEGATIVE_CAPS), 1):
        base = verify(row, F(41, 20000), F(0))
        require(base > F(3, 100000), "stated uniform slack")
        strong = verify(row, F(1, 500), F(cap, 10000))
        print(f"{i:3d} {base*10**9//1:16d} {cap:12d} {strong*10**9//1:13d}")
    print("PASS all eight intervals and the three-state example")
