"""Two-term necessary powers and order certificates for Phi10(B^(2^20))."""

from collections import Counter
from hashlib import sha256
from math import comb, gcd, prod
from operator import index
import sys
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_phi10_supply import M, PHI, axes, MASK as QUARTETS, SIZE as QUARTET_SIZE
from grid_phi10_shift import LO, MASK, SIZE, SHIFT

sys.path.insert(0, str(PHI))
from orientation import endpoint_product
from uniform import prime_support, verify_tenth


def rule(base, level, source):
    """Return c0,c1,k,j for (c0+c1*X^k)^((N-1)/H) = B^j at a prime."""
    if level < 4 or base <= 0 or base % 16:
        raise ValueError("expected s >= 4 and a positive base divisible by 16")
    h = 1 << level
    projection = 5*pow(5, -1, h)
    if source == 5 and base % 5:
        log4 = (1, 2, 4, 3).index(base % 5)
        tag = (2+log4)*(h//4)-1
        seed = (1, 1, 1)
    elif source == 11 and base % 11 not in (0, 1, 10):
        sign = 1 if pow(base, 5, 11) == 1 else -1
        fifth = pow(sign*base, h//2, 11)
        k = next(i for i in range(1, 5) if pow(fifth, i, 11) == 9)
        # (-X) has order five. Twisting by its inverse power lets us
        # use only X or X^2, with no effect on the predicted endpoint.
        seed = (2, (-1)**k, k) if k <= 2 else (1, 2*(-1)**(5-k), 5-k)
        tag = h//2-1 if sign == 1 else -1
    else:
        raise ValueError("the chosen source is unavailable at this base")
    residue = (pow(source, h//4, h*h)-1)//h
    j = (projection*tag*residue) % (5*h)
    assert j % 5 == 0 and j % 2
    return (*seed, j)


def verify_binomial(base, witness, source, *, power=M):
    """Certify a supplied residue, allowing only the two proved descent ranges."""
    base, witness, power = index(base), index(witness), index(power)
    if power != M and not (power == 16 and base % 16 == 0 and base < 1 << 34):
        raise ValueError("outside the proved exponent and base ranges")
    primes = tuple(p for p in prime_support(base) if p != 2)
    level = power.bit_length()
    *_, j = rule(base, level, source)
    x = fmpz(base)**power
    n = 1+x*(x-1)*(x*x+1)
    if not 1 < witness < n:
        return False
    value = pow(fmpz(witness), x//(prod(primes) << level), n)
    return bool(endpoint_product(base, level, j, primes, n, value))


def controls(base, level, source, x, n, prime):
    c0, c1, k, j = rule(base, level, source)
    seed = (c0+c1*x**k) % n
    h = 1 << level
    target = pow(fmpz(base), j, n)
    assert seed.jacobi(n) == -1 and pow(target, h//2, n) == n-1
    actual = pow(seed, (n-1)//h, n)
    assert not prime or actual == target
    if not prime:
        if level == 5:
            w = pow(seed, (n-1)//x, n)
            assert not verify_binomial(base, w, source, power=16)
            assert not verify_tenth(base, w, power=16)
        return actual == target, False, False
    # Check the orientation against the order argument without assuming
    # the supplied residue is a valid certificate.
    hits = []
    for twist in range(1, 33):
        start = seed*pow(fmpz(twist), h, n) % n
        w = pow(start, (n-1)//x, n)
        assert pow(w, x//h, n) == target
        passed = all(pow(w, x//p, n) != 1 for p in prime_support(base))
        if level == 5:
            assert verify_binomial(base, w, source, power=16) == passed
            assert verify_tenth(base, w, power=16) == passed
            assert not verify_binomial(base, w+1, source, power=16) or verify_tenth(base, w+1, power=16)
        if passed:
            hits.append(twist)
            break
    assert hits, (base, source)
    return True, hits[0] == 1, True


def catalog(base, x, n):
    # Test sparse starting expressions that would skip the entire first
    # power. Multiplying by any B^j cannot change the necessary 5X-power.
    assert pow(fmpz(base), 5*x, n) == 1 and fmpz(base).jacobi(n) == 1
    catalog = {fmpz(11)}
    for exponent in range(1, 5):
        term = pow(-x, exponent, n)
        for a in range(1, 5):
            for b in range(-4, 5):
                if b and gcd(a, b) == 1:
                    catalog.add((a+b*term) % n)
    seeds = successes = 0
    for g in catalog:
        if g.jacobi(n) != -1:
            continue
        seeds += 1
        first = pow(g, 5*x, n)
        step = first**2 % n
        value = first
        for _ in range(128):
            successes += value == 1
            value = value*step % n
    return seeds, successes


def reduced():
    # The first twelve certified primes include four failed initial
    # base-11 witnesses and five bases divisible by three.
    known = (4807040, 100937984, 187440224, 394652416, 37238656, 40791296,
             434778656, 1488, 12624, 31776, 33888, 35328)
    totals = Counter()
    # Different (level, base) pairs can give the same N. Prefer the
    # certified cases, then level 5 where both verifiers apply.
    seen = set()
    for label, level, bases in (("known", 5, known),
                                ("small", 5, range(16, 16_385, 16)),
                                ("small", 4, range(16, 16_385, 16))):
        results = {5: Counter(), 11: Counter()}
        for base in bases:
            x = fmpz(base)**(1 << (level-1))
            n = x**4-x**3+x*x-x+1
            if n in seen:
                totals["repeated"] += 1
                continue
            seen.add(n)
            prime = bool(n.is_prime())
            if label == "known":
                assert prime
            totals["primes" if prime else "composites"] += 1
            if prime:
                seeds, successes = catalog(base, x, n)
                totals["seeds"] += seeds
                totals["hits"] += successes
            sources = []
            if base % 5:
                sources.append(5)
            if base % 11 not in (0, 1, 10):
                sources.append(11)
            if sources:
                totals["covered_primes" if prime else "covered_composites"] += 1
            for source in sources:
                matches, first, passed = controls(base, level, source, x, n, prime)
                row = results[source]
                row["primes" if prime else "composites"] += 1
                row["composite_matches"] += matches and not prime
                row["direct"] += first
                row["after_retries"] += passed
        print(label, "s", level, results)
        assert all(row["composite_matches"] == 0 for row in results.values())
    print("Distinct examples and short catalog", totals)
    assert (len(seen), totals["repeated"]) == (2050, 10)
    assert (totals["primes"], totals["covered_primes"], totals["covered_composites"]) == (57, 55, 1885)
    assert totals["seeds"] == 2250 and totals["hits"] == 0


def earlier_quartets(values, flags):
    """Count survivors covered by the earlier 4H-divisibility requirement."""
    assert all(a % 3 for a in values)
    shifts = np.array([(a & -a).bit_length()-1 for a in values])
    count = 0
    for k in range(2, len(values)-1):
        i, j = np.triu_indices(k, 1)
        left = shifts[i]+shifts[j]
        right = shifts[k]+shifts[k+1:]
        pairs, offsets = np.nonzero(left[:, None]+right >= 23)
        for pair, offset in zip(pairs, offsets):
            last = k+1+offset
            rank = i[pair]+comb(j[pair], 2)+comb(k, 3)+comb(last, 4)
            count += int(flags[rank])
    return count


def coverage():
    raw = MASK.read_bytes()
    assert sha256(raw).hexdigest() == "05b2987cda82c52a9da74ad2d688ba64f77e86340e8e92464a6f5ea2cd7a04be"
    flags = np.unpackbits(np.frombuffer(raw, np.uint8), bitorder="little")[:SIZE]
    assert flags.sum() == 8_398_166
    for r in (3, 5, 6, 8):
        print("Shift d mod 11, count and rule", r, flags[(r-LO)%11::11].sum(),
              rule(r << SHIFT, 21, 11))
    print("Shift with source 5", int(flags.sum()-flags[-LO%5::5].sum()))
    added_shift = int(flags[-LO%3::3].sum())
    data = QUARTETS.read_bytes()
    assert sha256(data).hexdigest() == "ea318612c16e07f0d50f324479e9093d08408c1703ab3f37916bfd199e9f82b4"
    flags = np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little")[:QUARTET_SIZE]
    values = axes()
    assert all(a % 11 in (3, 8) and a % 2 == 0 and a % 5 for a in values)
    assert flags.sum() == 4_573_468
    print("Quartets with both rules", flags.sum())
    added_quartets = int(flags.sum())-earlier_quartets(values, flags)
    assert (added_shift, added_quartets) == (2_800_210, 4_572_794)
    print("New endpoints vs five-term rule", added_shift+added_quartets)
    for r in range(1, 5):
        print("B mod 5 and rule", r, rule(16*r, 21, 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    ctx.threads = 1
    started = process_time()
    coverage()
    reduced()
    print("CPU seconds", process_time()-started)
