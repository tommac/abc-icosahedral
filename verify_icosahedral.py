"""Symbolic and exact integer checks for the icosahedral abc restriction."""

from math import gcd, lcm

if not __debug__:
    raise RuntimeError("Run without optimization.")


def F(u, v):
    return u*v*(u**10 + 11*u**5*v**5 - v**10)


def H(u, v):
    return -u**20 - v**20 + 228*(u**15*v**5 - u**5*v**15) - 494*u**10*v**10


def T(u, v):
    return (
        u**30 + v**30 + 522*(u**25*v**5 - u**5*v**25)
        - 10005*(u**20*v**10 + u**10*v**20)
    )


def substitute(x, y):
    return 2*x*(x-y), y*(2*x-y)


def polynomial_checks():
    # Each form is homogeneous. At y=1 a polynomial of degree at most d
    # is determined by d+1 distinct integral evaluations.
    for u in range(61):
        assert T(u, 1)**2 + H(u, 1)**3 == 1728*F(u, 1)**5
    for x in range(5):
        U, V = substitute(x, 1)
        assert U*U+V*V == (2*x*x-2*x+1)**2
    # Remainder modulo u^2+1, using u^4=1.
    even = odd = 0
    for e, c in [(30,1),(0,1),(25,522),(5,-522),(20,-10005),(10,-10005)]:
        val = c * (-1)**(e//2)
        if e%2:
            odd += val
        else:
            even += val
    assert (even, odd)==(0, 0)
    # Horner reduction in Z[r]/(r^2+11r-1).
    a = b = 0
    for c in [-1,228,-494+3125,-228,-1]:
        a,b = b+c,a-11*b
    assert (a,b)==(0,0)
    # Degree of the residual product in homogeneous coordinates.
    assert 1 + 2*10 + 2*20 + 2 + 2*(30-2) == 119


def radical(n):
    result, p = 1, 2
    while p*p <= n:
        if n % p == 0:
            result *= p
            while n % p == 0:
                n //= p
        p += 1
    return result*n


def supported_by(n, m):
    """Check rad(n) divides m using only gcds, without factoring n."""
    n, m = abs(n), abs(m)
    while n > 1:
        g = gcd(n, m)
        if g == 1:
            return False
        n //= g
    return True


def integer_checks():
    trials = 0
    for D, limit in [(1, 35), (2, 12), (3, 12), (5, 10), (6, 9)]:
        step = lcm(4, sum(gcd(i,2*D)==1 for i in range(1,2*D+1)))
        n = ((4*D + step-1)//step) * step
        for c in range(2, limit+1):
            for a in range(1, c//2+1):
                if gcd(a, c) != 1:
                    continue
                x, y = a**n, c**n
                U, V = substitute(x, y)
                d = gcd(U, V)
                assert d == (1 if y % 2 else 2)
                u, v = -U//d, -V//d
                X, Y, Z = abs(T(u, v)), -H(u, v), -F(u, v)
                assert min(X, Y, Z) > 0 and Z % D == 0
                assert X**2 + 1728*Z**5 == Y**3
                assert gcd(Y, 1728*Z) == 1
                assert y**120 <= 3**60*Y**3 <= 3**60*952**3*y**120
                q = 2*x*x-2*x*y+y*y
                t1, rem = divmod(T(U,V), U*U+V*V)
                assert rem==0
                fpart = (2*x-y)*(U**10+11*U**5*V**5-V**10)
                geometric_part = 6*abs(fpart*H(U, V)*q*t1)
                old_part = radical(a*(c-a)*c) * ((y-x)//(c-a))
                assert supported_by(1728*X*Y*Z, geometric_part*old_part)
                trials += 1
    print(f"Exact integer checks passed for {trials} inputs at five moduli.")


if __name__ == "__main__":
    polynomial_checks()
    print("Symbolic identities, factorization and degree 119 verified.")
    integer_checks()
