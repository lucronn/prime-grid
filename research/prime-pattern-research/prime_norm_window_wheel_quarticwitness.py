"""Two signed Euler certificates for the N = 1 mod 24 quartic rows.

With X = 2^a, L = X^2 and N = L^2 + (tX + v)L + 1, a minus-one
endpoint forces every prime divisor to be 1 mod L. Distinct or repeated
factors would give N = (1+L)^2 or N >= (1+L)(1+2L). Both are impossible
since tX+v differs from 2 and has magnitude below L. At a prime, Euler's
criterion gives the endpoint at any nonresidue. The bounded witness list
is a selection rule. A miss provides no compositeness certificate.
"""

from collections import Counter
from itertools import product

from flint import fmpz, fmpz_poly

from prime_norm_window_wheel_narrowfold import primes_to


BASES = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61)
ROWS = tuple(v for v in range(-239, 240) if v%3 != 2 and v not in (-3, -2, 0, 2))


def witness(a, t, v):
    """Return the first negative Jacobi symbol using only small residues."""
    for b in BASES:
        x = pow(2, a, b)
        n = (x*x*(x*x+t*x+v)+1)%b
        # Reciprocity has positive sign since N is 1 mod 4.
        if pow(n, b//2, b) == b-1:
            return b
    return None


def centered(r, n):
    r %= n
    return r-n if 2*r > n else r


def divide(r, base, n):
    """Use the nearest correction, breaking a tie opposite to r."""
    c = (-r*pow(n, -1, base))%base
    if 2*c > base or (2*c == base and r > 0):
        c -= base
    quotient, rem = divmod(r+c*n, base)
    assert rem == 0 and 2*abs(quotient) < n
    return quotient


def signed_endpoint(a, t, v, n, base):
    # Encode u as L*u. Square at unit scale and handle the sparse
    # nonzero signed digits only after reduction to the centered interval.
    scale = 1 << (2*a)
    inverse = pow(scale, -1, n)
    r = base*scale
    corrections = {3*a-1: t}
    for bit in range(abs(v).bit_length()):
        if (abs(v) >> bit) & 1:
            corrections[2*a-1+bit] = 1 if v > 0 else -1
    assert len(corrections) == 1+abs(v).bit_count() <= 8
    for bit in range(4*a-2, -1, -1):
        r = centered(r*r*inverse, n)
        if bit in corrections:
            r = centered(r*base, n) if corrections[bit] > 0 else divide(r, base, n)
    return r


def trace(q, b, c, k):
    """Newton sum for Z^4 - q Z^3 + b Z^2 - c Z + 1."""
    terms = [4, q, q*q-2*b, q**3-3*q*b+3*c]
    for _ in range(4, k+1):
        terms.append(q*terms[-1]-b*terms[-2]+c*terms[-3]-terms[-4])
    return terms[k]


def power_exclusions():
    """Check the finite steps in the binomial irreducibility criterion.

    Reflection reduces either cubic sign to t=1. The quartic has no
    rational root on this grid. Monic quadratic factors would have equal
    unit constants, forcing a nonzero linear term. A square up to sign
    would force f(±Y²) to split, also excluding the exceptional −4 times
    a fourth power. Verify each of these three polynomials directly.

    If a reciprocal root is β^p, p odd prime, the unit β generates the
    same quartic field and has norm one. Write its polynomial as in trace().
    Both |β| and |1/β| are below 16^(1/p) on every embedding by the two
    triangle inequalities at radius 16. Frobenius gives q=0, c=−1 mod p
    from the traces of β^p and β^(−p). No assumption on v mod 3 occurs.
    """
    y = fmpz_poly([0, 1])
    for v in ROWS:
        for z in (y, y*y, -y*y):
            f = z**4+z**3+v*z**2+1
            _, factors = f.factor()
            assert len(factors) == 1 and factors[0][1] == 1

    assert 16**4 > 16**3+239*16**2+1
    assert 16**4 > 239*16**2+16+1
    # Four conjugates bound q,c and six pair products bound b.
    assert 4**3*16 < 11**3 and 6**3*16**2 < 39**3
    tested = 0
    for p in (3, 5, 7, 11, 13):
        qs = [q for q in range(-10, 11) if q%p == 0]
        cs = [c for c in range(-10, 11) if (c+1)%p == 0]
        for q, b, c in product(qs, range(-38, 39), cs):
            assert trace(q, b, c, p) != 0 or trace(c, b, q, p) != -1
            tested += 1

    # p >= 17 forces q=0 and c=-1. The second trace -2b gives |b|<3.
    # b=-1 would give the rational root -1. Each remaining b has a
    # power sum larger than the triangle bound for four conjugates.
    assert 2**17*16**2 < 3**17
    for b, k in ((-2, 5), (0, 128), (1, 14), (2, 5)):
        assert abs(trace(0, b, -1, k))**17 > 4**17*16**k
    print("irreducible polynomials, small-prime triples", 3*len(ROWS), tested)


def replay():
    assert len(ROWS) == 316
    labels = Counter()
    bases = Counter()
    for v, a in product(ROWS, range(9, 19)):
        x = 1 << a
        t = (1 if v%3 else -1)*(-1)**a
        n = x**4+t*x**3+v*x*x+1
        assert n%24 == 1 and abs(t*x+v) < x*x and t*x+v != 2
        modulus = fmpz(n)
        prime = bool(modulus.is_prime())
        labels["primes" if prime else "composites"] += 1
        b = witness(a, t, v)
        direct = next((p for p in BASES if fmpz(p).jacobi(modulus) == -1), None)
        assert b == direct
        if b is None:
            labels["missed primes" if prime else "missed composites"] += 1
            continue
        bases[b] += 1
        for base in (b, 2*b):
            assert fmpz(base).jacobi(modulus) == -1
            result = signed_endpoint(a, t, v, n, base)
            assert result == centered(x*x*pow(base, (n-1)//2, n), n)
            assert (result == -x*x) == prime
            labels["endpoints"] += 1
    print("toy primes, composites, missed primes, missed composites, endpoints",
          labels["primes"], labels["composites"], labels["missed primes"],
          labels["missed composites"], labels["endpoints"])
    print("first nonresidue counts", sorted(bases.items()))

    # An actual TF18 survivor exercises the no-witness branch absent
    # from the toy labels. Evaluate the polynomial directly modulo p.
    a = 83_050_360
    assert witness(a, 1, 1) is None
    for p in primes_to(1 << 18):
        n = (pow(2, 4*a, p)+pow(2, 3*a, p)+pow(2, 2*a, p)+1)%p
        assert n and (p not in BASES or fmpz(n).jacobi(fmpz(p)) == 1)
    print("TF18 survivor with no selected witness, a t v", a, 1, 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    power_exclusions()
    replay()
