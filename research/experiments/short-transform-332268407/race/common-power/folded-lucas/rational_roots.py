"""Recover all short rational roots and check the collision bound on small moduli."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
import json
from math import ceil, gcd, isqrt
from pathlib import Path
import sys
from time import perf_counter, process_time


HERE = Path(__file__).resolve().parent


def convergents(numerator, denominator):
    """Finite continued fraction, including the final exact fraction."""
    p0, p1 = 0, 1
    q0, q1 = 1, 0
    while denominator:
        quotient, remainder = divmod(numerator, denominator)
        p0, p1 = p1, quotient*p1+p0
        q0, q1 = q1, quotient*q1+q0
        yield p1, q1
        numerator, denominator = denominator, remainder


def recover(n, z):
    """Return signed reduced pairs (u,v) for all admissible roots of z."""
    pairs = set()
    for j, denominator in convergents(z, n):
        v = isqrt(denominator)
        if v*v != denominator or gcd(v, n) != 1:
            continue
        residual = z*denominator-j*n
        if residual < 0 or 2*residual*denominator >= n:
            continue
        u = isqrt(residual)
        if u*u == residual and gcd(u, v) == 1:
            pairs.update(((u, v), (-u, v)))
    return pairs


def enumerate_roots(n):
    """Enumerate rational inputs first and bucket their actual modular squares."""
    table = defaultdict(set)
    limit = isqrt((n-1)//2)
    for v in range(1, limit+1):
        if gcd(v, n) != 1:
            continue
        inverse = pow(v, -1, n)
        for u in range(-(limit//v), limit//v+1):
            if gcd(u, v) == 1:
                root = u*inverse % n
                table[root*root % n].add((u, v))
    return table


def check_collision(n, first, second):
    """Rebuild the second continued fraction, this time for a root of unity."""
    u, v = first
    other_u, other_v = second
    x, y = abs(u)*other_v, abs(other_u)*v
    assert 2*x*y < n
    h = x*pow(y, -1, n) % n
    assert h*h % n == 1 and h not in (1, n-1)
    d = gcd(x, y)
    x0, y0 = x//d, y//d
    j, remainder = divmod(h*y0-x0, n)
    assert remainder == 0 and (j, y0) in set(convergents(h, n))
    assert (x0*x0-y0*y0) % n == 0 and (x0*y0)**2 >= n
    assert d**4 < n


def verify(n):
    table = enumerate_roots(n)
    counts = Counter(moduli=1, labels=n, occupied_labels=len(table),
                     unit_roots=0, unit_roots_with_alias=0, unit_alias_pairs=0,
                     factor_checks=0)
    for z in range(n):
        pairs = recover(n, z)
        assert pairs == table.get(z, set())
        roots = {u*pow(v, -1, n) % n: (u, v) for u, v in pairs}
        assert len(roots) == len(pairs)
        unit = gcd(z, n) == 1
        if unit:
            counts["unit_roots"] += len(roots)
            if len(roots) > 2:
                counts["unit_roots_with_alias"] += len(roots)
        for t, r in combinations(roots, 2):
            if (t+r) % n == 0:
                continue
            assert 1 < gcd(t-r, n) < n
            counts["factor_checks"] += 1
            if unit:
                check_collision(n, roots[t], roots[r])
                counts["unit_alias_pairs"] += 1
    assert sum(map(len, table.values())) <= 1+2*sum(
        isqrt((n-1)//2)//v for v in range(1, isqrt((n-1)//2)+1))
    return counts


def target_bounds():
    sieve = json.loads((HERE/"sieve.json").read_bytes())
    assert sieve["trial_limit"] == 2**27
    assert 2**30 < sieve["k0"] < sieve["k0"]+sieve["count"]*sieve["stride"] < 2**31
    bits = sieve["m"]+31
    assert bits == 332_192_839

    # H < 2^half. The trivial harmonic sum bound uses ln(H) < half.
    half = (bits-1)//2
    assert bits-1 == 2*half
    density_bits = half-(2*(1+half)+1).bit_length()

    # tau(m) <= 2^(5 * 2^16) m^(1/16) for every positive integer m.
    assert 2*31**16 > 32**16
    power = Fraction(1, 4)+Fraction(1, 16)+Fraction(1, 27)
    alias_bits = (2*(2*bits+2)).bit_length()+2*5*2**16+ceil(bits*power)
    entropy = 120_000_000
    assert alias_bits < 116_770_000 and density_bits == 166_096_390

    # alpha - sqrt(alpha beta) for the index, alpha - beta for a pair.
    alpha, beta = 866_000, 346_000
    required = alpha-isqrt(alpha*beta)-1
    assert (alpha-required)**2 > alpha*beta
    return dict(modulus_bits=bits, uniform_density_below_inverse_power=density_bits,
                unit_alias_count_below_power=alias_bits, min_entropy_bits=entropy,
                alias_probability_below_inverse_power=entropy-alias_bits,
                index_factor_probability_above_ppm=required,
                pair_factor_probability_at_least_ppm=950_000-670_000)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    start, cpu = perf_counter(), process_time()
    small = Counter()
    for n in range(3, 256, 2):
        small.update(verify(n))
    examples = {str(n): dict(verify(n)) for n in (1279, 2209, 5119, 27263, 35839)}
    assert recover(15, 4) == {(2, 1), (-2, 1), (1, 2), (-1, 2)}
    assert gcd(2-pow(2, -1, 15), 15) == 3
    result = dict(odd_3_to_255=dict(small), examples=examples, target=target_bounds())
    path = HERE/"rational_roots.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(json.dumps(result, indent=2))
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")


if __name__ == "__main__":
    main()
