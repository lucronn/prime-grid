"""Test the ternary additive equation, a one-pole relaxation, and an elliptic quotient."""

from collections import Counter
from math import isqrt
from time import process_time

from flint import ctx, nmod_poly

X = nmod_poly([0, 1], 3)
ONE = X**0
CUBIC = X**3+X**2+X+1


def reference_prime(n):
    return n > 1 and all(n % k for k in range(2, isqrt(n)+1))


def orbit_tests(n):
    """Evaluate the two independent orbit-sum conditions by the coefficient rule."""
    seen = bytearray(n)
    one_pole = True
    for start in range(1, n):
        if seen[start]:
            continue
        x = start
        total = 0
        while not seen[x]:
            seen[x] = 1
            total += 2*x-n
            x = 3*x % n
        if start == 1:
            exact = bool(seen[n-1])
        if total % 3:
            one_pole = False
            break
    return exact, one_pole


def pair_power(d):
    """Return z^d in the basis (1,z) where z^2=Xz-1."""
    a, b = ONE, X*0
    for digit in bin(d)[2:]:
        a, b = a*a-b*b, (2*a+X*b)*b
        if digit == "1":
            a, b = -b, a+X*b
    return a, b


def elliptic(n):
    """Test for a root of the cubic in each component of the real quotient."""
    half = (n-1)//2
    a, b = pair_power(half)
    real = a+(X+1)*b
    assert real.degree() == half
    count = 0
    for factor, multiplicity in real.factor()[1]:
        assert multiplicity == 1
        coeffs = factor.coeffs()
        even = nmod_poly(coeffs[::2], 3)
        odd = nmod_poly(coeffs[1::2], 3)
        norm = (even**2-X*odd**2).compose(CUBIC)
        assert norm.degree() == 3*factor.degree()
        exists = any(factor.degree() % part.degree() == 0
                     for part, _ in norm.factor()[1])
        count += 1
        if not exists:
            return False, count
    verify_point(n, real)
    return True, count


def integrate(rhs):
    """Solve the coefficient differences around each orbit."""
    n = len(rhs)
    values = [None]*n
    for i in range(n):
        if values[i] is not None:
            continue
        values[i] = 0
        j = i
        while True:
            target = 3*j % n
            value = (values[j]-rhs[target]) % 3
            if values[target] is not None:
                assert value == values[target]
                break
            values[target] = value
            j = target
    return values


def verify_point(n, real):
    """Build the solution by the signed orbit, then evaluate on the elliptic curve."""
    rhs = [0]*n
    rhs[1], rhs[-1] = 1, 2
    raw = integrate(rhs)
    y = nmod_poly([(2*(raw[j]-raw[-j])) % 3 for j in range(n)], 3)
    assert (y**3-y) % (X**n-1) == X-X**(n-1)
    square = y**2 % (X**n-1)
    point = ONE*square[0]
    prev, current = 2*ONE, X
    for j in range(1, (n+1)//2):
        assert square[j] == square[n-j]
        point += square[j]*current
        prev, current = current, X*current-prev
    point %= real
    assert (CUBIC.compose(point)-X**2) % real == 0
    assert 3*point.degree()+2 >= real.degree()


def one_pole_replay(n):
    """Verify the rational function at every nontrivial n-th root at once."""
    rhs = [0]+[((2*i-n)*n) % 3 for i in range(1, n)]
    y = nmod_poly(integrate(rhs), 3)
    modulus = nmod_poly([1]*n, 3)
    assert ((X-1)*(y**3-y)-(X+1)) % modulus == 0


def main():
    ctx.threads = 1
    controls = set()
    for m in range(4, 12):
        for h in range(1 if m%2 == 0 else 2, min(1 << m, 100), 3):
            controls.add(1+(h << m))
    start = process_time()
    truth = Counter()
    escaped = []
    for n in sorted(controls):
        prime = reference_prime(n)
        exact, one_pole = orbit_tests(n)
        assert exact == prime
        assert not prime or one_pole
        truth[prime, one_pole] += 1
        if not prime and one_pole:
            escaped.append(n)
            one_pole_replay(n)
    assert truth == {(False, False): 68, (True, True): 43, (False, True): 7}
    assert escaped == [161, 2369, 3521, 6785, 20225, 33281, 157697]
    print("Trial division, single-pole outcomes", truth, "escapes", escaped,
          "CPU", process_time()-start, flush=True)
    assert 161 in escaped and 161 == 7*23
    small = [n for n in controls if n < 1024]
    outcomes = Counter()
    for n in sorted(small):
        start = process_time()
        passes, tested = elliptic(n)
        assert passes == reference_prime(n)
        outcomes[passes] += 1
        if n in (17, 161, 257, 353, 641, 929):
            print("Cubic", n, "pass", passes, "components tested", tested,
                  "CPU", process_time()-start, flush=True)
    assert outcomes == {True: 7, False: 6}
    print("All cubic checks", outcomes)


if __name__ == "__main__":
    main()
