"""Exact resultant checks for sparse jumps past the known dyadic roots."""

import json
from math import gcd
from pathlib import Path
from random import Random
import sys

from flint import fmpz_poly

from orientation import seed, target_exponent
from uniform import M, prime_support

HERE = Path(__file__).resolve().parent


def bit_bound(jump, terms):
    """For B>2^79 the sum of absolute coefficients can be at most 2^bound."""
    remaining = 20 - (jump+1)*(terms-1)
    if remaining < 0:
        return None
    return (79*(1 << remaining)-1) // (1 << jump)


def find_lift(shifts, m, w):
    """Exhaust the short multiplier for a small control only."""
    c = m // (2*w)**(len(shifts)-1)
    assert c >= 1
    for d in range(1, m//c+1):
        offsets = [d*(h-shifts[0]) for h in shifts]
        qs = [(v+w*m//2)//(w*m) for v in offsets]
        rs = [v-w*m*q for v, q in zip(offsets, qs)]
        span = max(rs)-min(rs)
        if span+c*d <= m:
            return d, qs, rs.index(min(rs)), span
    raise AssertionError("missing closed-body lattice point")


def norm_control(b, m, w, a, top, bottom):
    """Use a univariate resultant, clearing every negative power of beta."""
    terms = top+bottom
    shifts = [w*e for _, e in top] + [w*e+5*a for _, e in bottom]
    d, qs, lowest, span = find_lift(shifts, m, w)
    x = b**m
    n = x**4-x**3+x**2-x+1
    beta = fmpz_poly([0, 1])
    p = beta**d
    defining = p**4-x*p**3+x**2*p**2-x**3*p+x**4
    assert defining(1) == n
    highest = max(qs)
    parts = [coef*b**e*beta**(highest-q) for (coef, e), q in zip(terms, qs)]
    f = sum(parts[:len(top)])
    g = sum(parts[len(top):])
    assert gcd(int(g(1)), n) == 1
    z = f**w-b**(5*a)*g**w
    denominator = x**(4*w*(highest-qs[lowest])) * b**(4*d*shifts[lowest])
    norm, remainder = divmod(abs(int(defining.resultant(z))), denominator)
    assert not remainder and norm > 0
    weight = sum(abs(v) for v, _ in terms)
    assert norm <= weight**(4*w*d)*b**(4*span)
    match = int(z(1)) % n == 0
    direct = (pow(sum(v*b**e for v, e in top), w, n) -
              b**(5*a)*pow(sum(v*b**e for v, e in bottom), w, n)) % n == 0
    assert match == direct
    if match:
        assert norm % n == 0
    else:
        assert 2*weight**w <= b**(m//(2*w)**(len(terms)-1))
        assert norm < n
    return d


def controls():
    rng = Random(1048576)
    results = []
    for level, multiplier in ((4, 104), (5, 241), (6, 214)):
        b = multiplier << (level+2)
        assert any(p > 5 and b % (p*p) for p in prime_support(b))
        h = 1 << level
        m = h//2
        x = b**m
        n = x*(x-1)*(x*x+1)+1
        a = target_exponent(b, level)//5
        assert a % 2
        for w in (2, 4, 8):
            for size in (2, 3):
                c = m // (2*w)**(size-1)
                if c == 0:
                    continue
                max_weight = max(v for v in range(1, 9) if 2*v**w <= b**c)
                assert max_weight >= size
                degrees = []
                for _ in range(8):
                    positions = rng.sample(range(2*m), size)
                    weight = rng.randint(1, max_weight-size+1)
                    top = [(weight, positions[0])]
                    if size == 3:
                        top.append((-1, positions[1]))
                    bottom = [(1, positions[-1])]
                    degrees.append(norm_control(b, m, w, a, top, bottom))
                # Force a match outside the coefficient bound and check N | norm.
                root = pow(seed(b, level, n), (n-1)//(w*h), n)
                assert pow(root, w, n) == pow(b, 5*a, n)
                bottom = [(1, 1)]
                top = [(root*b % n, 0)]
                if size == 3:
                    top = [((root*b-b**3) % n, 0), (1, 3)]
                assert 2*top[0][0]**w > b**c
                positive = norm_control(b, m, w, a, top, bottom)
                results.append(dict(m=m, w=w, terms=size, negative_degrees=degrees,
                                    positive_degree=positive))
    return results


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    assert M == 1 << 20
    ledger = json.loads((HERE/"paired/summary.json").read_bytes())["result"]
    axes = ledger["axes"]
    factors = [prime_support(x) for x in axes]
    odd = {p for support in factors for p in support if p != 2}
    assert len(odd) == len(axes) and all(len(s) == 2 for s in factors)
    assert all(x % (p*p) for x, support in zip(axes, factors) for p in support if p != 2)
    assert min(axes)**4 > 2**79
    limits = {}
    for j in range(1, 14):
        limits[str(j)] = {}
        for t in range(2, 13):
            bound = bit_bound(j, t)
            if bound is not None and bound >= (t-1).bit_length():
                limits[str(j)][str(t)] = bound
    result = dict(limits=limits, controls=controls())
    path = HERE/"reverse.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(len(result["controls"]), result["limits"])


if __name__ == "__main__":
    main()
