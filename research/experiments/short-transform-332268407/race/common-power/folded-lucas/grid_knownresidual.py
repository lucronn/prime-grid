"""Catalog prime candidates left by removing known Mersenne primes only."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
from math import prod
import re
from time import process_time

from flint import arb, ctx, fmpz

from grid_select_conditional import DIGEST, LIST


def exponents():
    source = decompress(LIST.read_bytes())
    assert sha256(source).hexdigest() == DIGEST
    table = source.decode().split('<table id="report1"')[1].split('</table>', 1)[0]
    values = [int(p) for p in re.findall(r'<sup><a href="/M(\d+)"', table)]
    assert sorted(set(values)) == values and len(values) == 52
    assert all(fmpz(p).is_prime() for p in values)
    return values


def components(p, q):
    """Exponents of the known Mersenne factors to remove, with multiplicity."""
    assert p <= q
    if p == q:
        return (p,)
    if p == q.bit_length() and q == (1 << p)-1:
        return p, p, q
    return p, q


def log_mersenne(n):
    return n+(1-arb(2)**(-n)).log()/arb(2).log()


def folded(exponents, r):
    """Canonical residue of a sum of powers of two modulo 2^r−1."""
    bits = set()
    for index in exponents:
        bit = index % r
        while bit in bits:
            bits.remove(bit)
            bit = (bit+1) % r
        bits.add(bit)
    return set() if len(bits) == r else bits


def known_neighbor(p, q, r, sign):
    """Test C = sign (mod M_r) for the quotient C with one copy of each divisor."""
    if r in (p, q):
        other = q if r == p else p
        # Geometric sum modulo M_r, with M_other still in the denominator for p != q.
        left = [bit for bit in range(other.bit_length()) if (other >> bit) & 1]
        right = []
        positive, negative = ([0], []) if p == q else ([other], [0])
    else:
        left, right = [p*q], [0]
        positive, negative = ([p], [0]) if p == q else ([p+q, 0], [p, q])
    if sign < 0:
        positive, negative = negative, positive
    return folded(left+negative, r) == folded(right+positive, r)


def multiplicity(p, q, r, sign):
    """Recover the exact valuation at an archived Mersenne prime already known to occur."""
    assert r <= 107
    prime = (1 << r)-1
    modulus = prime
    for exponent in range(1, 32):
        modulus *= prime
        numerator = pow(2, p*q, modulus)-1
        denominator = pow(2, p, modulus)-1
        if p != q:
            denominator *= pow(2, q, modulus)-1
        if (numerator-sign*denominator) % modulus:
            return exponent-int(r in (p, q))
    raise AssertionError("Raise the valuation search cap")


def neighbors(known, rows):
    for sign in (1, -1):
        best = None
        for digits, p, q, n, log2 in rows:
            found = {r: multiplicity(p, q, r, sign) for r in known if known_neighbor(p, q, r, sign)}
            # v2(C−1) and v2(C+1) are 1 and p for distinct indices, reversed for a square.
            two = p if (p == q) == (sign == 1) else 1
            bits = two+sum(r*e for r, e in found.items())
            assert bits*100000 < 6*log2
            ratio = float(bits/log2)
            if best is None or ratio > best[0]:
                best = ratio, p, q, two, found, bits
        print("Neighbor C−sign, best fraction upper, p, q, v2, known indices, bits upper", sign, best)


def controls(known, maximum):
    tests = primes = composite_passes = 0
    hits = []
    for n in range(4, maximum+1):
        if fmpz(n).is_prime():
            continue
        divisors = [r for r in known if n % r == 0]
        remaining = (1 << n)-1
        removed = []
        for r in divisors:
            value = (1 << r)-1
            while remaining % value == 0:
                remaining //= value
                removed.append(r)
        is_prime = bool(fmpz(remaining).is_prime())
        tests += 1
        pair = next(((p, q) for p, q in combinations_with_replacement(divisors, 2) if p*q == n), None)
        if pair is None:
            assert not is_prime
            continue
        assert tuple(removed) == components(*pair)
        expected = ((1 << n)-1)//prod((1 << r)-1 for r in components(*pair))
        assert remaining == expected
        p, q = pair
        if p > 2 and len(removed) < 3:
            for sign in (1, -1):
                value = remaining-sign
                assert (value & -value).bit_length()-1 == (p if (p == q) == (sign == 1) else 1)
                for r in known:
                    match = r <= value.bit_length() and value % ((1 << r)-1) == 0
                    assert known_neighbor(p, q, r, sign) == match
                    if match:
                        e = multiplicity(p, q, r, sign)
                        prime = (1 << r)-1
                        assert value % prime**e == 0 and value % prime**(e+1) != 0
        if is_prime:
            hits.append(n)
            primes += 1
        if n % 2 and remaining > 1:
            assert (remaining-1) % (2*n) == 0
            odd = (remaining-1)//((remaining-1) & (1-remaining))
            assert pow(2, odd, remaining) == 1
            composite_passes += not is_prime
    print("Small composite exponents, prime residuals, odd-index composite strong passes",
          tests, primes, composite_passes)
    print("Small prime residual indices", hits)


def catalog(known):
    rows = []
    tiers = Counter()
    repeated = []
    for p, q in combinations_with_replacement(known, 2):
        n = p*q
        factors = components(p, q)
        if len(factors) == 3:
            repeated.append((p, q))
        if n == 6:
            continue
        log2 = log_mersenne(n)-sum(log_mersenne(r) for r in factors)
        log10 = log2*arb(2).log()/arb(10).log()
        digits = 1+int(log10.floor().unique_fmpz())
        if digits <= 100_000_000:
            continue
        assert n % 2 and len(factors) <= 2
        assert log2 > 2*arb(2*n+1).log()/arb(2).log()
        tiers[len(str(digits))] += 1
        rows.append((digits, p, q, n, log2))
    rows.sort(key=lambda row: row[0])
    return rows, repeated, tiers


def report():
    known = exponents()
    controls(known, 2000)
    rows, repeated, tiers = catalog(known)
    neighbors(known, rows)
    print("Qualifying pairs, repeated factors, digit count widths", len(rows), repeated, sorted(tiers.items()))
    print("Prime squares, through 200M and 1B digits", sum(p == q for _, p, q, _, _ in rows),
          sum(d <= 200_000_000 for d, *_ in rows), sum(d <= 10**9 for d, *_ in rows))
    for row in rows[:5]+rows[-1:]:
        print("Digits, p, q, n", *row[:4])
    print("Largest guaranteed trial width ceil", max((2*n+1).bit_length() for _, _, _, n, _ in rows))
    base = sum(1/log2 for _, _, _, _, log2 in rows)*arb.const_euler().exp()
    forced = sum(arb(2*n).log()/arb(2).log()/log2 for _, _, _, n, log2 in rows)*arb.const_euler().exp()
    print("Rough-model sums, forced, 128, 2048, 0.5 width", forced, 128*base, 2048*base, arb(1)/(2*base))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    report()
    print("CPU seconds", round(process_time()-start, 3))
