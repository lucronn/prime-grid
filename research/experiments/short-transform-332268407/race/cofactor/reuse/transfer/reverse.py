"""Small, standard-library replay for reverse Lucas–Lehmer witnesses."""
from collections import Counter
from itertools import product
import json
from math import isqrt
from pathlib import Path
import sys


def sparse_bound(p, s, n, height):
    w = 1 << (s - 3)
    # Four times the height bound B, rounded up in quarter bits.
    four_b = (w // 2) * ((5 * n**2 * height**2)**4 - 1).bit_length()
    return 2 * four_b * (2 * w * p)**(n - 1) < 4 * (p - 1)**n


def shifts(p, s, height):
    n = 1
    while sparse_bound(p, s, n, height):
        n += 1
    return n - 1


def coset_limit(p, s, height):
    w = 1 << (s - 3)
    # Least integer C with 5 p² A² / (p-1) <= 2^C.
    bits = ((5 * p**2 * height**2 - 1) // (p - 1)).bit_length()
    return (p - 2) // (w * bits)


def target(p):
    assert all(p % j for j in range(2, isqrt(p) + 1))
    order_bits = (p + 3) // 4
    prefix = p - order_bits
    # At 20 saved levels both probability terms fit over 2^27 for s >= 9.
    assert order_bits >= 9 and 1_000_000 * (2**6 + 1) < 2**26
    height = 2**64 - 1
    rows = []
    for s in (4, 5, 6, 8, 12, 20, 23, 24, 25):
        rows.append([s, shifts(p, s, 1), shifts(p, s, height),
                     coset_limit(p, s, height)])
    return dict(p=p, order_bits=order_bits, prefix=prefix, suffix=order_bits-2,
                minimum_depth_at_half_with_million_each=prefix-19,
                columns=["s", "unit_shifts", "64_bit_shifts", "64_bit_index"],
                limits=rows)


def trace_check(p):
    modulus = 2**p - 1
    expected = {}
    a, b = 1, 0
    for e in range(1, 2**p + 1):
        # Multiply a + b sqrt(3) by 2 + sqrt(3).
        a, b = (2*a + 3*b) % modulus, (a + 2*b) % modulus
        assert ((a, b) == (1, 0)) == (e == 2**p)
        s = p - ((e & -e).bit_length() - 1)
        if s >= 2:
            x = 2*a % modulus
            assert expected.setdefault(x, s) == s
    observed = {}
    for x in range(modulus):
        y = x
        for s in range(2, p + 1):
            if y == 0:
                observed[x] = s
                break
            y = (y*y - 2) % modulus
    assert expected == observed
    assert Counter(observed.values()) == {s: 2**(s-2) for s in range(2, p+1)}
    root = 2**((p+1)//2)
    assert {x for x in observed if observed[x] == 3} == {root, modulus-root}
    return dict(p=p, traces_checked=modulus, hits=len(observed))


def group_check(p):
    """Enumerate depth closures and conditional linear forms for small groups."""
    tests = 0
    for gap in range(1, p-1):
        goal = 2**gap
        period = 2*goal
        reached = {0, 1, period-1}
        for depth in range(gap):
            assert goal not in reached
            reached = {(u+v) % period for u in reached for v in reached}
            for b in range(gap - depth):
                # Translations cover every known residue and additive offset.
                seeds = range(0, 2**p, 2**b)
                for c in range(1, 2**(depth+1) + 1):
                    values = [c*x for x in seeds]
                    collisions = Counter(v % 2**p for v in values)
                    assert max(collisions.values()) <= 2**(depth+1)
                    if c <= 2**depth:
                        outputs = Counter(v % period for v in values)
                        assert max(outputs.values()) <= 2**(p+depth-gap-1)
                    tests += 1
        assert goal in reached
    return tests


def small_norms(p):
    """Specialize successful witnesses, then take exact quadratic norms."""
    modulus = 2**p - 1
    root = 2**((p+1)//2)
    gauss = sum((1 if pow(j, (p-1)//2, p) == 1 else -1) * 2**j
                for j in range(1, p)) % modulus
    count = 0
    for delta, t in ((2, root), ((-1)**((p-1)//2)*p, gauss)):
        assert t*t % modulus == delta % modulus

        def square(x):
            a, b = x
            return a*a + delta*b*b, 2*a*b

        for s in range(4, min(p, 7)+1):
            y = 4
            for _ in range(p-s):
                y = (y*y-2) % modulus
            # P = a+t and Q = 1+t specialize to a ratio with trace y.
            a = (y*(1+t)-t) % modulus
            assert (1+t) % modulus
            r, q = (a, 1), (1, 1)
            for _ in range(s-3):
                q = square(q)
                u, v = square(r)
                r = u - 2*q[0], v - 2*q[1]
            sign = (r[0]+r[1]*t) * pow(root*(q[0]+q[1]*t), -1, modulus) % modulus
            assert sign in (1, modulus-1)
            w = 2**(s-3)
            height = max(a, 1)
            if delta == 2:
                sign = 1 if sign == 1 else -1
                u, v = r[0]-sign*2*q[1], r[1]-sign*q[0]
                limit = (20*height**2)**w * 2**w
            else:
                # Pair the two sqrt(2) embeddings first.
                u, v = square(r)
                c, d = square(q)
                u, v = u-2*c, v-2*d
                limit = (5*p**2*height**2)**(2*w) // (p-1)**(2*w)
            norm = abs(u*u - delta*v*v)
            assert 0 < norm <= limit and norm % modulus == 0
            count += 1
    return count


def exclusion_check(p, s):
    """Directly enumerate signed-unit ratios in two different families."""
    modulus = 2**p - 1
    assert sparse_bound(p, s, 2, 1) and coset_limit(p, s, 1) >= 2
    squares = {j*j % p for j in range(1, p)}
    first = sum(2**j for j in squares)
    bases = [(1, 2**j) for j in range(1, p)]
    bases.append((1, first, modulus-1-first))
    tested = 0
    for basis in bases:
        forms = {sum(c*x for c, x in zip(coeffs, basis)) % modulus
                 for coeffs in product((-1, 0, 1), repeat=len(basis))}
        for denominator in forms - {0}:
            inverse = pow(denominator, -1, modulus)
            for numerator in forms:
                x = numerator * inverse % modulus
                for _ in range(s-2):
                    x = (x*x-2) % modulus
                assert x
                tested += 1
    return dict(p=p, s=s, ratios=tested)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    examples = (5, 7, 13)
    result = dict(targets=[target(p) for p in (332268407, 337223773)],
                  enumeration=[trace_check(p) for p in examples],
                  linear_forms=sum(group_check(p) for p in (5, 7)),
                  exact_norms=sum(small_norms(p) for p in examples),
                  exclusions=[exclusion_check(61, 4), exclusion_check(521, 5)])
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["enumeration"], result["linear_forms"], result["exact_norms"],
          result["exclusions"])


if __name__ == "__main__":
    main()
