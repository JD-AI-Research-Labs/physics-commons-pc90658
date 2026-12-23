"""Exact rational certificate for the constants in proof.md. Python 3.9+."""
from fractions import Fraction as F

N = 20
TERMS = 12
SCALE = 10**12


def log12(x):
    """Enclose log x for rational 1 <= x <= 2 by the atanh series."""
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    lo = 2*sum(z**(2*j+1)/(2*j+1) for j in range(TERMS))
    tail = 2*z**(2*TERMS+1)/((2*TERMS+1)*(1-z*z))
    return lo, lo+tail


def log_bounds(x):
    assert x >= 1
    x = F(x)
    k = 0
    while x > 2:
        x /= 2
        k += 1
    a,b = log12(x)
    c,d = log12(F(2))
    return a+k*c, b+k*d


def ceil_units(x):
    return -((-x*SCALE)//1)


def degree_bound(n):
    z = F(2*n+1,3)/(1-F(2,3)**(2*n+1))
    assert z > 1
    _, upper_log = log_bounds(z)
    return F(2*n+1,n*(n+1))*2*(z*upper_log-z+1)/(z-1)**2


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    prefix = F(sum(ceil_units(degree_bound(n)) for n in range(1,N+1)),SCALE)
    a = N-F(1,2)
    tail = 6*(1+F(1,4*N*(N+1)))*(log_bounds(2*a/3)[1]/a+F(3,2)/a**2)
    M = F(949,200)
    assert prefix + tail < M
    print('Degrees 1 to 20, upper bound in trillionths:',ceil_units(prefix))
    print('Remaining degrees, upper bound in trillionths:',ceil_units(tail))
    print('Expected angular energy < 949/200')
    q = 22
    hlo,hhi = log_bounds(F(3,2))
    # Tangency of log(1+v) at v=1/7.
    A = F(9,8)+log_bounds(F(7,8)*(q*hlo-F(7,8))/(M+F(1,2)))[0]
    target = F(7,8)
    gap = A-(1+(1-target)*(q-2))*hhi
    assert gap > F(1,10000)
    print('Logarithmic slack exceeds 1/10000')
    print('PASS: xi_3(1,1) < 7/8 = 0.875')


if __name__ == '__main__':
    main()
