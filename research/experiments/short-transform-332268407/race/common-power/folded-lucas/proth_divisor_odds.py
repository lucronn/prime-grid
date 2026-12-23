"""Joint small-prime filters for 1 + 2^m times divisors of a 27-prime product."""

from collections import Counter
from fractions import Fraction
from math import comb, exp, expm1, gcd, isqrt, log, log1p, log10, prod

from sieve import EXPONENT, prime_stats


PRIMES = tuple(q for q in range(2, 510) if all(q % d for d in range(2, isqrt(q)+1)))
FACTORS = tuple(q for q in PRIMES if q % 6 == 1)[:27]
COUNT = 1 << len(FACTORS)
H = prod(FACTORS)
SPLIT = 13


def products(factors):
    """The bits of the index specify the selected factors."""
    values = [1]
    for p in factors:
        values.extend([p*x for x in values])
    return values


def distribution(modulus):
    """Count all divisor residues by including or omitting one prime at a time."""
    counts = [0]*modulus
    counts[1] = 1
    for p in FACTORS:
        following = counts.copy()
        for r, count in enumerate(counts):
            following[r*p % modulus] += count
        counts = following
    assert sum(counts) == COUNT
    return counts


def crt_check():
    modulus = prod(q for q in PRIMES if 5 <= q <= 17)
    factor = pow(2, EXPONENT, modulus)
    return sum(count for r, count in enumerate(distribution(modulus))
               if gcd(1+factor*r, modulus) == 1)


def allowed_masks(columns, q, full):
    buckets = [bytearray(len(columns)//8) for _ in range(q)]
    for index, h in enumerate(columns):
        buckets[h % q][index//8] |= 1 << (index % 8)
    bits = [int.from_bytes(data, "little") for data in buckets]
    target = -pow(2, -EXPONENT, q) % q
    allowed = [full]
    for residue in range(1, q):
        banned = target*pow(residue, -1, q) % q
        allowed.append(full ^ bits[banned])
    return allowed, distribution(q)[target]


def forecast(survivors, local):
    probability = 1/(local*EXPONENT*log(2))
    log_empty = survivors*log1p(-probability)
    odds = probability/(1-probability)
    terms = [exp(log_empty)*comb(survivors, j)*odds**j for j in range(1, 5)]
    print("Model p, mean, at least one, one to two, one to four",
          probability, survivors*probability, -expm1(log_empty), sum(terms[:2]), sum(terms))
    return probability


def paired(rows, columns, p):
    """Compare the two memberships at h and ph for all h without p."""
    step = 1 << FACTORS.index(p)
    if step < len(rows):
        without = sum(row.bit_count() for i, row in enumerate(rows) if not i & step)
        both = sum((row & rows[i+step]).bit_count()
                   for i, row in enumerate(rows) if not i & step)
    else:
        shift = step//len(rows)
        low = ((1 << columns)-1)//((1 << shift)+1)
        without = sum((row & low).bit_count() for row in rows)
        both = sum((row & (row >> shift) & low).bit_count() for row in rows)
    included = sum(row.bit_count() for row in rows)-without
    baseline = without*included/(COUNT//2)
    print("Toggle, without, included, both, independence, ratio",
          p, without, included, both, baseline, both/baseline)
    return without, included, both


def residual_model(survivors, probability, columns, row):
    # Pick a surviving pair with a common forbidden residue at the next prime.
    seen = {}
    for index, h in enumerate(columns):
        if row >> index & 1:
            residue = h % 521
            if residue in seen:
                first = seen[residue]
                break
            seen[residue] = h
    else:
        raise AssertionError("expected a residue collision")
    print("Example multipliers", first, h)
    for q, distinct in ((521, 1), (523, 2)):
        assert all(q % d for d in range(2, isqrt(q)+1))
        both = sum(1 for b in range(1, q) if (1+b*first) % q and (1+b*h) % q)
        assert both == q-1-distinct

    assert H < 2**178 < 510**20
    inflation = Fraction(509, 508)**19
    rate = Fraction(48_657, 10**12)
    assert rate < probability*EXPONENT/(EXPONENT+H.bit_length())
    for k, p, floor in ((3, rate, 6638), (2, rate/2, 5041)):
        pairs = inflation*survivors*(survivors-1)*p**2
        lower = (2*k*survivors*p-pairs)/(k*(k+1))
        assert lower > Fraction(floor, 10_000)
        print("Pair model rate, k, lower bound", float(p), k, float(lower))


def run():
    assert EXPONENT == 332_192_808 and COUNT == 134_217_728
    assert prime_stats(509) == (len(PRIMES), sum(PRIMES))
    assert FACTORS[-2:] == (271, 277) and H.bit_length() == 178
    print("Factors", FACTORS)
    print("Product", H)
    print("Approximate log10 values", [EXPONENT*log10(2)+log10(h) for h in (1, 7, H)])
    assert [q for q in PRIMES if pow(2, EXPONENT, q) == q-1] == [97, 257]
    joint_check = crt_check()
    left = products(FACTORS[:SPLIT])
    right = products(FACTORS[SPLIT:])
    full = (1 << len(right))-1
    rows = [full]*len(left)
    local = marginal = 1.0
    checkpoints = {3: COUNT, 17: joint_check, 97: 54_688_974,
                   277: 46_882_437, 509: 42_475_524}
    for q in PRIMES:
        local *= 1-1/q
        if q >= 5:
            allowed, hits = allowed_masks(right, q, full)
            residues = Counter(h % q for h in left)
            assert hits == sum(count*(len(right)-allowed[r].bit_count())
                               for r, count in residues.items())
            marginal *= 1-hits/COUNT
            rows = [row & allowed[h % q] for row, h in zip(rows, left)]
        if q in checkpoints:
            survivors = sum(row.bit_count() for row in rows)
            assert survivors == checkpoints[q]
            print("Cutoff, joint count, marginal prediction, baseline density",
                  q, survivors, COUNT*marginal, local)
            p = forecast(survivors, local)
    assert not rows[0] & 1
    assert paired(rows, len(right), 7) == (19_304_001, 23_171_523, 5_761_635)
    assert paired(rows, len(right), 211) == (21_184_923, 21_290_601, 9_510_100)
    extension = prod(1-1/(q-1) for q in PRIMES if q > FACTORS[-1])
    print("Predicted through 509 from 277", checkpoints[277]*extension)
    print("Mean using upper log size", survivors*p*EXPONENT/(EXPONENT+H.bit_length()))
    print("At least one at half the rate", -expm1(survivors*log1p(-p/2)))
    residual_model(survivors, p, right, rows[0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    run()
