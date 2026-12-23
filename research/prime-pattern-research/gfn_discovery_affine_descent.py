"""Real branch tuples and three finite-field tests for two conjugate branches."""

from collections import Counter
from itertools import permutations, product
from math import isqrt, prod

from flint import fmpz_poly

from gfn_discovery_grid_fivecycle import compose, generated_order
from structure import primes_through


MODES = ("trace", "torus", "split")


def inverse(p):
    return tuple(p.index(j) for j in range(5))


def real_descent():
    slopes = {tuple((a*x+b) % 5 for x in range(5)): a
              for a in range(1, 5) for b in range(5)}
    normalizer = []
    for p in permutations(range(5)):
        pinv = inverse(p)
        images = {x: compose(compose(p, x), pinv) for x in slopes}
        if set(images.values()) == slopes.keys():
            assert all(slopes[x] == slopes[y] for x, y in images.items())
            normalizer.append(p)
    assert set(normalizer) == slopes.keys()
    primitive = [p for p, a in slopes.items() if a in (2, 3)]
    counts = Counter()
    for x, y in product(primitive, repeat=2):
        z = inverse(compose(x, y))
        if slopes[z] != 4 or generated_order((x, y)) != 20:
            continue
        assert slopes[x] == slopes[y] != slopes[inverse(y)]
        counts[slopes[x]] += 1
    assert counts[2] == counts[3] > 0
    print("Normalizer, ordered branch tuples by slope", len(normalizer), dict(counts))


def fields(size, mode, limit, small):
    for k in range(1, limit+1):
        if mode == "trace" and k % 2 == 0:
            continue
        q = size*k+1 if mode == "trace" else 2*size*k+(-1 if mode == "torus" else 1)
        if q % 5 != 1 or (size-10)**2 <= 25*q:
            continue
        prime = True
        for p in small:
            if p*p > q:
                break
            if q % p == 0:
                prime = False
                break
        if prime:
            yield q, k


def inventory():
    limit = 6000
    small = primes_through(isqrt(2*(1 << 23)*limit+1))
    assert 220**8*2**(16*159) < 125**2*2**(8*325)
    assert 10*(1 << (5*326)) < 1 << 1640
    for size in (1 << 21, 1 << 23):
        for mode in MODES:
            total = 1
            seen = []
            for q, k in fields(size, mode, limit, small):
                seen.append(q)
                total *= q
                if total > 1 << 1640:
                    break
            assert total > 1 << 1640 and len(seen) == len(set(seen))
            assert prod(seen[:-1]) <= 1 << 1640
            print("D, mode, count, last k and q, bits", size, mode, len(seen), k,
                  seen[-1], total.bit_length())


def rational_maps():
    variable = fmpz_poly([0, 1])
    for center, d in ((1, 2), (0, 2), (0, -1), (2, 3)):
        u = variable-center
        bottom = 5*u**4+10*d*u**2+d**2
        top = center*bottom+u**5+10*d*u**3+5*d**2*u
        assert top.gcd(bottom).degree() == 0
        derivative = top.derivative()*bottom-top*bottom.derivative()
        assert derivative == 5*(u**2-d)**4
        for size in (2, 4, 8, 16):
            composition = top**size+bottom**size
            scalar, factors = composition.factor()
            rebuilt = prod(factor**e for factor, e in factors)*scalar
            assert rebuilt == composition
            print("Map, D, degrees and multiplicities", center, d, size,
                  [(factor.degree(), e) for factor, e in factors])


def panel(size, mode, q):
    # Represent a+b*u by (a,b), with u² equal to a nonsquare.
    d = next(a for a in range(2, q) if pow(a, (q-1)//2, q) == q-1)

    def multiply(x, y):
        return ((x[0]*y[0]+d*x[1]*y[1]) % q, (x[0]*y[1]+x[1]*y[0]) % q)

    def power(x, exponent):
        result = (1, 0)
        while exponent:
            if exponent & 1:
                result = multiply(result, x)
            x = multiply(x, x)
            exponent >>= 1
        return result

    group = q-1 if mode == "split" else q*q-1
    for a in range(2, q):
        root = power((a, int(mode != "split")), group//(2*size))
        if power(root, size) == (q-1, 0):
            break
    else:
        raise ArithmeticError("primitive dyadic root missing")
    step = multiply(root, root)
    roots = [root]
    for _ in range(size-1):
        roots.append(multiply(roots[-1], step))
    assert len(set(roots)) == size and multiply(roots[-1], step) == root

    def norm_difference(x, a):
        return ((x[0]-a[0])**2-d*(x[1]-a[1])**2) % q

    pairs = [
        ("ordinary", (2, 0), (3, 0)),
        ("opposite", (2, 0), (q-2, 0)),
        ("reciprocal", (2, 0), (pow(2, -1, q), 0)),
        ("conjugate", (1, 1), (1, q-1)),
        ("pure", (0, 1), (0, q-1)),
    ]
    if mode == "split":
        imag = pow(d, (q-1)//4, q)
        assert imag*imag % q == q-1
        pairs = [("imaginary", (imag, 0), (q-imag, 0))]
    for label, alpha, beta in pairs:
        classes = Counter()
        for z in roots:
            if mode == "trace":
                assert z[0] == 0
            if mode == "torus":
                assert norm_difference(z, (0, 0)) == 1
            numerator = norm_difference(z, alpha)
            denominator = norm_difference(z, beta)
            assert numerator and denominator
            norm = numerator*pow(denominator, -1, q) % q
            symbol = pow(norm, (q-1)//5, q)
            top = (z[0]-alpha[0], z[1]-alpha[1])
            bottom = (z[0]-beta[0], z[1]-beta[1])
            quotient = multiply(top, power(bottom, q*q-2))
            assert power(quotient, (q*q-1)//5) == (symbol, 0)
            classes[symbol] += 1
        exception = (mode, label) in (("trace", "opposite"), ("torus", "reciprocal"))
        assert (len(classes) == 1) == exception
        print(size, mode, q, label, len(classes), max(classes.values()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all finite checks")
    real_descent()
    inventory()
    rational_maps()
    trial = primes_through(isqrt(2*8192*100+1))
    for field_type in MODES:
        chosen = [(1 << b, q) for b in range(10, 14)
                  for q, _ in fields(1 << b, field_type, 100, trial)][:2]
        assert len(chosen) == 2
        for level, prime in chosen:
            panel(level, field_type, prime)
