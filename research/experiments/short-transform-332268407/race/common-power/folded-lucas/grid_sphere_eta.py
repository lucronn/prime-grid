"""Inverse Euler masks and sparse recurrence tests for the power-of-two probes."""
from collections import Counter
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from grid_run_theta import odd_pairs
from grid_strip_holdout import small_primes
from grid_translate_family import B, COUNTS, E, J, R, full
from proth_eta import pentagonal


def row(t):
    """Indices of partition bits paired with one E(x^8) row."""
    top = isqrt(3*t+1)
    return {t-(a*a-1)//3: a for a in range(1, top+1) if gcd(a, 6) == 1}


def intersections(inputs, k, e):
    """Check contacts with translated and dilated rows at small scales."""
    contacts = resonances = 0
    for t0, candidates in inputs.items():
        primes = [m for m, a in candidates.items() if fmpz(a).is_prime()]
        for d in (1, 2, 3, 4, 8, 9, 12, 16, 18, 32, 72, 200, 392):
            offsets = []
            for b in range(1, isqrt(24*k//d+1)+1):
                index, remainder = divmod(d*(b*b-1), 24)
                if not remainder:
                    offsets.append(index)
            counts = Counter(m+offset for m in primes for offset in offsets if m+offset <= k)
            split = isqrt(8*d)**2 == 8*d
            for t, count in counts.items():
                if (t, d) == (t0, 8):
                    assert count == len(primes)
                    continue
                norm = 8*(24*(t0-t)+8-d)
                if norm == 0:
                    assert d % 8 == 0 and isqrt(d//8)**2 == d//8 and count == 1
                    resonances += 1
                else:
                    divisors = prod(power+1 for _, power in fmpz(abs(norm)).factor())
                    assert count <= divisors*(1 if split else (e-3)//2+5)
                contacts += 1
    return contacts, resonances


def scaled(r, b):
    e = 2*r+2*b+1
    k = ((1 << e)-8)//24
    start = process_time()
    euler = nmod_poly(pentagonal(1, k+1), 2)
    partition = euler.inverse_series_trunc(k+1)
    prep = process_time()-start
    seven = euler.pow_trunc(7, k+1)
    eight = euler.pow_trunc(8, k+1)
    assert eight.mul_low(partition, k+1) == seven
    bound = isqrt(2 << (2*b))
    contacts = resonances = 0
    for c in (1, 3):
        shifts = []
        truth = 0
        for j in range(-bound, bound+1):
            z = 1+(j << r)
            if j % 4 != c or z % 3 == 0:
                continue
            n = (1 << e)-z*z
            assert n % 24 == 7
            shifts.append((z*z-1)//24)
            truth ^= int(odd_pairs(n))
        if not shifts:
            continue
        tick = process_time()
        inputs = {k-h: row(k-h) for h in shifts}
        mask = set()
        for candidates in inputs.values():
            mask.symmetric_difference_update(candidates)
        actual = sum(int(partition[m]) for m in mask) % 2
        seconds = process_time()-tick
        assert actual == truth

        # Independently expand the numerator, then verify the unique
        # combination of ordinary pentagonal equations.
        gate = nmod_poly([], 2)
        for h in shifts:
            gate[h] = 1
        numerator = eight.mul_low(gate, k+1)
        assert {k-i for i, v in enumerate(numerator) if v} == mask
        multipliers = seven.mul_low(gate, k+1)
        assert multipliers.mul_low(euler, k+1) == numerator
        assert int(multipliers[k]) == actual
        print("r, b, c, prefix, labels, before, after, Euler rows, bit, prep and lookup CPU s",
              r, b, c, k+1, len(shifts), sum(map(len, inputs.values())), len(mask),
              sum(map(int, multipliers)), actual, round(prep, 5), round(seconds, 5))
        if e <= 17:
            count, hits = intersections(inputs, k, e)
            contacts += count
            resonances += hits
    return contacts, resonances


def label_count(c, limit):
    return sum((limit-a)//12-(-limit-1-a)//12 for a in COUNTS if a % 4 == c)


def prize():
    assert (R, B, E) == (166_096_393, 27, 332_192_841)
    s = (E-3)//2
    # For a fixed label, each other label contributes at most 2^contact
    # positions. The same bound covers all nonaligned sparse rows.
    primes = sum(1 for _ in small_primes(1 << 20))
    assert primes == 82_025
    assert s+5 < 2**28
    contact = 5*primes+(E+4+19)//20+28
    assert contact == 17_019_796
    assert J < 2**28 and (1 << (2*B+1))-J*J > (1 << 26)+1
    assert (R+11)*arb(2).log() < 2**27
    assert contact+27 < R-19
    assert R-17-contact == 149_076_580
    # The ordinary recurrence count uses primes in the first support gap.
    assert 9*(2*R+2)*arb(2).log() < 2**31
    assert 2*R+2-31 == 332_192_757
    print("Upper log2 of row contact, lower log2 of other rows and pure Euler rows",
          contact, R-17-contact, 2*R+2-31)

    for c in (1, 3):
        total = label_count(c, J)
        clean = sum(values[0] for a, values in COUNTS.items() if a % 4 == c)
        assert total == 63_270_844 < 2**26
        core = label_count(c, 1 << B)
        assert core > 2**25
        # Count two layers of a-values. Both use 7*2^s/32 additional width.
        inner = clean-total+label_count(c, 5 << (B-2))
        outer = clean-total+label_count(c, 11 << (B-3))
        assert 0 < inner < outer
        assert 7*(inner+outer) > 96*(2**20+1)
        assert contact+55 < s
        for coefficient, denominator, a_units in [(5, 4, 14), (11, 8, 7)]:
            ratio = arb(coefficient)/denominator+arb(1)/1024
            assert ratio**2/2+(arb(a_units)/32)**2 < 1
        print("Class, labels, central count, surviving central lower bounds, log2 mask bounds",
              c, total, core, inner, outer, s+22, s+20)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 144
    started = process_time()
    checks = [scaled(r, b) for r, b in [(4, 1), (6, 2), (7, 2), (8, 3)]]
    tested, aligned = map(sum, zip(*checks))
    assert tested and aligned
    print("Positive intersection checks and exceptional multiples", tested, aligned)
    full()
    prize()
    print("Total CPU seconds including preparation and trial screening",
          round(process_time()-started, 3))
