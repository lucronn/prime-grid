"""Small controls for the fixed point on 65 y² = x³ + 1."""

from collections import Counter
import json
from math import gcd, isqrt
from pathlib import Path
import sys

from flint import arb, ctx, fmpz

TARGET = 166_096_404
COUNT = 1 << 27
BASE = (4, 1)


def double(point, n):
    x, z = point
    g = x*(x-2*z) % n
    h = z*(x+z) % n
    return g*(g+4*h) % n, 4*h*(g+h) % n


def short_ladder(u, n):
    """Maintain the abscissas of [a]P and [a+1]P. Their difference has x=4."""
    left, right = (1, 0), BASE
    for bit in bin(u)[2:]:
        x, z = left
        y, w = right
        delta = (x*w-z*y)**2 % n
        trace = 2*(x*y*(x*w+z*y)+2*(z*w)**2) % n
        total = ((trace-4*delta) % n, delta)
        if bit == "0":
            left, right = double(left, n), total
        else:
            left, right = total, double(right, n)
    return left


def check(s, j):
    """Decide the small instances using projective arithmetic over Z/n."""
    u = 3+390*j
    if s <= 0 or s % 12 or j < 0 or u >= (1 << s)-2:
        raise ValueError("outside the fixed-twist family")
    X = u << s
    n = X*X-X+1
    x, z = short_ladder(u, n)
    for _ in range(s-1):
        x, z = double((x, z), n)
    return gcd(z, n) == 1 and (x-(1-X)*z) % n == 0


def add(p, r, q):
    """Independent affine group law on 65 y² = x³ + 1 over F_q."""
    if p is None:
        return r
    if r is None:
        return p
    x, y = p
    v, w = r
    if x == v and (y+w) % q == 0:
        return None
    if x == v:
        slope = 3*x*x*pow(130*y, -1, q) % q
    else:
        slope = (w-y)*pow(v-x, -1, q) % q
    a = (65*slope*slope-x-v) % q
    b = (slope*(x-a)-y) % q
    assert (65*b*b-a**3-1) % q == 0
    return a, b


def multiply(k, point, q):
    result = None
    while k:
        if k % 2:
            result = add(result, point, q)
        point = add(point, point, q)
        k //= 2
    return result


def signs(point, roots, q):
    if point is None:
        return [1, 1, 1]
    x, _ = point
    result = []
    for root in roots:
        entry = 65*(x+root)
        if entry % q == 0:
            entry = 3*root*root
        result.append(fmpz(entry).jacobi(q))
    return result


def factored_checks(X, n, stats):
    """Compute each whole descent product by resolving all prime factors."""
    products = {}
    for factor, exponent in fmpz(n).factor():
        q = int(factor)
        assert factor.is_prime()
        w = -X % q
        roots = [1, w, w*w % q]
        torsion = [None]+[((-r) % q, 0) for r in roots]
        rotate = (4*w % q, 1)
        for a in range(4):
            for b in range(4):
                point = add(multiply(a, BASE, q), multiply(b, rotate, q), q)
                for index, t in enumerate(torsion):
                    values = signs(add(point, t, q), roots, q)
                    product = products.setdefault((a, b, index), [1, 1, 1])
                    for i, value in enumerate(values):
                        product[i] *= value**exponent
                    stats["local_triples"] += 1
        stats["prime_components"] += 1
        stats["multiplicity_sum"] += exponent
    for (a, b, _), product in products.items():
        assert product == [(-1)**(a+b), (-1)**b, (-1)**a]
    stats["whole_triples"] += len(products)
    stats["factored_inputs"] += 1


def controls():
    stats = Counter()
    primes = []
    for s in range(12, 97, 12):
        for j in range(128):
            u = 3+390*j
            if u >= (1 << s)-2:
                break
            X = u << s
            n = X*X-X+1
            assert (n % 24, n % 65) == (1, 7)
            assert signs(BASE, [1, -X, X-1], n) == [-1, 1, -1]
            prime = bool(fmpz(n).is_prime())
            assert check(s, j) == prime
            stats["inputs"] += 1
            if prime:
                point = multiply(u, BASE, n)
                x, z = short_ladder(u, n)
                assert z % n and x == point[0]*z % n
                for _ in range(s-1):
                    point = add(point, point, n)
                    x, z = double((x, z), n)
                    assert z % n and x == point[0]*z % n
                    stats["affine_doublings"] += 1
                assert point == ((1-X) % n, 0)
                primes.append([s, j])
                stats["prime"] += 1
            else:
                stats["composite"] += 1
            if s <= 24 and j < 32:
                factored_checks(X, n, stats)
            v = isqrt(u//3)
            if u == 3*v*v:
                y = v << (s//2)
                assert 1 < X+1-3*y and (X+1-3*y)*(X+1+3*y) == n
                stats["explicit_factorizations"] += 1
    return dict(counts=dict(stats), prime_s_j=primes)


def target():
    """Bound the decimal size using (3X/4)² < n < X² without expanding n."""
    top = 3+390*(COUNT-1)
    assert top < 2**36 and TARGET > 36
    lower = 2*((TARGET-2)*arb(2).log()+arb(9).log())/arb(10).log()
    upper = 2*(TARGET*arb(2).log()+arb(top).log())/arb(10).log()
    assert lower > 100_000_000 and upper < 100_000_021
    assert fmpz(TARGET).factor() == [(2, 2), (3, 2), (19, 1), (37, 1), (6563, 1)]
    assert 3**19 < top < 4**19 and pow(3, 19, 5) != 3
    return dict(s=TARGET, indices=COUNT, largest_u=top, ladder_bits=top.bit_length(),
                digit_bounds=[100_000_001, 100_000_021], doublings=TARGET-1,
                modular_products=4*(TARGET-1))


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions and run with no arguments to replay")
    ctx.threads = 1
    ctx.prec = 128
    result = dict(target=target(), small=controls())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["target"], result["small"]["counts"])


if __name__ == "__main__":
    main()
