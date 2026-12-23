"""Directed fixed-point enclosures for the cylinder estimate. Python 3.9+."""
from itertools import product
from math import isqrt

S = 10**55
N = 256


class Box:
    """Interval [a/S,b/S]. Operations round outwards."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=None):
        self.a = a
        self.b = a if b is None else b

    def __neg__(self):
        return Box(-self.b, -self.a)

    def __add__(self, y):
        if isinstance(y, int):
            y = integer(y)
        return Box(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        if isinstance(y, int):
            return Box(self.a*y, self.b*y) if y >= 0 else (-self)*(-y)
        if self.a >= 0 and y.a >= 0:
            return Box(self.a*y.a//S, -(-self.b*y.b//S))
        p = self.a*y.a, self.a*y.b, self.b*y.a, self.b*y.b
        return Box(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if isinstance(y, int):
            assert y > 0
            return Box(self.a//y, -(-self.b//y))
        if y.b < 0:
            return (-self)/(-y)
        assert y.a > 0
        # Divide directly to keep accuracy even when both inputs are large.
        d = y.b if self.a >= 0 else y.a
        e = y.a if self.b >= 0 else y.b
        return Box(self.a*S//d, -(-self.b*S//e))

    def __rtruediv__(self, y):
        return integer(y)/self

    def sqrt(self):
        return Box(isqrt(self.a*S), isqrt(self.b*S)+1)

    def exp(self):
        if self.b < 0:
            return 1/(-self).exp()
        assert 0 <= self.a <= self.b <= 1024*S
        x = self/1024
        low = high = S
        for i in range(60, 0, -1):
            low = S + (x.a*low)//(i*S)
            high = S - (-x.b*high)//(i*S)
        z = Box(low, high+1)   # 3/61! < 1/S.
        for _ in range(10):
            z = z*z
        return z


def integer(n):
    return Box(n*S)


H = integer(2)/3
C1, C2, C3 = [integer(i)/10000 for i in (120, 308, 462)]
SIGNS = (-1, 1)


def radial(a):
    k = (integer(1)/4+2*a).sqrt()
    e = (H*k).exp()
    return k, e, (1+1/(2*k))*e/2+(1-1/(2*k))/(2*e)


def simplex(k0, e0, k, nu, ell):
    """Integral of the numerator over x,w >= 0, x+w <= H.

    ell=None omits the two cosh factors. Repeated exponents use F'.
    """
    rows = []
    for i, j, r in product(SIGNS, (0,) if ell is None else SIGNS, SIGNS):
        z = i*k + r*k0
        if ell is not None:
            z = z + j*ell
        ez = (z*H).exp()
        F = (ez-1)/z
        p = e0 if r == -1 else 1/e0
        # The two products have the same indices on each side.
        left = (1+i*nu/k)/2
        right = integer(i)/2
        rows.append((z, F, -r*p*left/2, (1-r/(2*k0))*p*right/2,
                     (1+r/(2*k0))*left/2, r*right/2))
    ans = integer(0)
    for z, F, u, _, v, _ in rows:
        for zz, FF, _, U, _, V in rows:
            if z.a <= zz.b and zz.a <= z.b:
                # The divided difference of F is an average of F' in the hull.
                y = Box(min(z.a, zz.a), max(z.b, zz.b))
                e = (H*y).exp()
                integ = (H*e-(e-1)/y)/y
            else:
                integ = (F-FF)/(z-zz)
            ans = ans+(u*U+v*V)*integ
    return ans if ell is None else ans/4


def degree(a, r0, n):
    k0, e0, l0 = r0
    nu = integer(2*n+1)/2
    k = (nu*nu+2*a).sqrt()
    ell = integer(n*(n+1) or 1).sqrt()
    ek = (k*H).exp()
    lk = ((1+nu/k)*ek+(1-nu/k)/ek)/2
    el = (ell*H).exp()
    base = 8*H*(2*n+1)*(H/2).exp()
    den = k0*l0*l0*k*lk
    val = base*simplex(k0,e0,k,nu,ell)/(den*ell*(el-1/el)/2)
    assert val.a >= 0
    if n == 0:
        return C3*val*21/20
    if n <= 2:
        low = base*simplex(k0,e0,k,nu,None)/(den*H*n*(n+1))
        assert low.a >= 0 and low.b <= val.a
        return C3*val-((C3-C1) if n==1 else (C3-C2))*low
    return C3*val


def greedy():
    # c_i (1-lambda/L_i) are increasing. Fill the cheapest bins first.
    M = 2000
    for j in range(1,19*M//20+1):
        b = integer(j)/M
        l = b*(1+b)
        need = 1/l
        cost = integer(0)
        for price, level, cap in ((C1,2,integer(3)/2),
                                  (C2,6,integer(5)/6),
                                  (C3,12,None)):
            x = need*(1-l/level)
            used = x if cap is None else Box(min(x.a,cap.a),min(x.b,cap.b))
            cost = cost+price*used
            rest = need-used/(1-l/level)
            need = Box(max(rest.a,0),max(rest.b,0))
        assert (cost*(integer(11*(j-1))/M).exp()).a > S
    print("Three-price inequality certified on 1900 intervals.")


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions by running without -O.")
    greedy()
    assert (integer(1)/3).exp().b < 14*S//10
    assert (integer(12).exp()-1).a * 3 * 23**2 > 2*100**2*10000*S
    assert (integer(694)/1000).exp().a > 2*S
    # Positive dyadic quadrature, using 0.694 > log(2).
    ans = integer(0)
    for j in range(-9,12):
        a = integer(2**j) if j>=0 else integer(1)/2**(-j)
        rho = radial(a)
        part = sum(degree(a,rho,n) for n in range(N+1))
        ans += a*a*part
    ans = ans*694/1000
    print("Weighted finite Laplace sum, upper millionths:", -(-ans.b*10**6//S))
    # Add omitted dyadic points, divide by the universal lower factor,
    # remove the constant radial mode, add angular tail and cap term.
    p = (ans+integer(1)/10000)*10000/9997-C3*21/20
    p += C3*integer(17)/(N+1)+1/(integer(209)/20).exp()
    goal = 1/(integer(127)/60).exp()
    print("Probability factor, upper millionths:", -(-p.b*10**6//S))
    print("Target exp(-127/60), lower millionths:", goal.a*10**6//S)
    assert p.b < goal.a
    print("PASS: xi_3(1,1) < 17/20.")


if __name__ == "__main__":
    main()
