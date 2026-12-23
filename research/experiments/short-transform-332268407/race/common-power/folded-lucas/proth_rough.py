"""Conditioned rough-factor model and controls for the Proth power-label screen."""

from collections import Counter
from hashlib import sha256
import json
from math import exp, expm1, isqrt, lcm, lgamma, log, log1p, log2, prod, sqrt
from pathlib import Path
import struct


HERE = Path(__file__).resolve().parent
GAMMA = 0.57721566490153286061
DEPTHS = range(1, 11)
BITS = 332_192_833
FULL_COUNT = 7_826_559
COUNT = FULL_COUNT-597


def excess(u, alpha):
    """Leading composite-to-prime ratio when each extra factor passes at rate alpha."""
    return expm1(alpha*(log(u)-GAMMA)-lgamma(1+alpha))


def leading(bits=BITS, cutoff=30, count=COUNT):
    """Prime and nested exception means for the nonsquare multiplier pool."""
    u = bits/cutoff
    primes = count*exp(GAMMA)/u
    return primes, [primes*excess(u, 2.0**-h) for h in DEPTHS]


def harmonic_bounds(u, alpha):
    """Analytic bracket for H_alpha(u-1), evaluated in floating point."""
    assert u > 2 and 0 < alpha <= 1
    base = alpha*(log(u-1)-GAMMA)-lgamma(1+alpha)
    correction = alpha**2*log1p(1/(u-2))
    return exp(base), exp(base+correction)


def square_indices():
    limit = 6*2**27-5
    for v in range(1, isqrt(limit)+1):
        if v*v % 6 == 1:
            yield (v*v-1)//6


def square_counts(mask):
    roots = [isqrt(6*i+1) for i in square_indices() if mask[i//8] >> (i % 8) & 1]
    fourth = [isqrt(x) for x in roots if isqrt(x)**2 == x]
    assert not any(isqrt(x)**2 == x for x in fourth)
    return len(roots), len(fourth)


def multiples_of_five(mask):
    """Indices 4 mod 5 correspond to 5 dividing 6j+1."""
    total = 0
    for residue in range(5):
        keep = sum(1 << b for b in range(8) if (8*residue+b) % 5 == 4)
        table = bytes(i & keep for i in range(256))
        total += int.from_bytes(mask[residue::5].translate(table), "little").bit_count()
    return total


def archive():
    pool = json.loads((HERE.parent/"pool.json").read_bytes())
    old = json.loads((HERE.parent/"aggregate-collision/result.json").read_bytes())
    new = json.loads((HERE/"paired_band.json").read_bytes())["result"]
    proth = new["families"]["proth"]
    populations = [pool["native"]["kept"], proth["before"], proth["after"]]
    assert populations == [8_697_880, 8_386_358, FULL_COUNT]
    assert old["composite_indices"] == populations[0]-populations[1]
    assert old["remaining_bitmap_sha256"] == proth["before_sha256"]
    assert proth["excluded"] == populations[1]-FULL_COUNT
    assert new["upper"] == 2**30
    with (HERE.parent/"candidates.bits").open("rb") as stream:
        stream.seek(2**24)
        mask = bytearray(stream.read())
    assert sha256(mask).hexdigest() == pool["native"]["kept_sha256"]
    squares = [square_counts(mask)]
    data = (HERE.parent/"aggregate-collision/factors.u32le").read_bytes()
    assert sha256(data).hexdigest() == old["factors_sha256"]
    for i, _ in struct.iter_unpack("<II", data):
        mask[i//8] &= ~(1 << (i % 8))
    assert sha256(mask).hexdigest() == proth["before_sha256"]
    squares.append(square_counts(mask))
    counts = Counter()
    data = (HERE/"paired_band.u32le").read_bytes()
    assert sha256(data).hexdigest() == new["certificate_sha256"]
    for tagged_index, q in struct.iter_unpack("<II", data):
        if tagged_index >> 31:
            assert 2**28 < q < 2**30 and q % 2
            i = tagged_index ^ (1 << 31)
            mask[i//8] &= ~(1 << (i % 8))
            two_part = (q-1) & -(q-1)
            counts[two_part.bit_length()-1] += 1
    assert sha256(mask).hexdigest() == proth["after_sha256"]
    squares.append(square_counts(mask))
    assert squares == [(662, 5), (642, 5), (597, 5)]
    for i in square_indices():
        mask[i//8] &= ~(1 << (i % 8))
    assert int.from_bytes(mask, "little").bit_count() == COUNT
    assert mask[69//8] >> (69 % 8) & 1 and (6*69+1) % 5 == 0
    print("Nonsquare survivors with 5 dividing u", multiples_of_five(mask))
    total = sum(counts.values())
    assert total == proth["excluded"]+proth["extra_factors"] == 579_469
    print("Cutoff, survivors, square counts, model on nonsquares: primes, exceptions h=1,7")
    for cutoff, number, nested in zip((27, 28, 30), populations, squares):
        primes, means = leading(cutoff=cutoff, count=number-nested[0])
        print(cutoff, number, nested, round(primes, 6), round(means[0], 3), round(means[6], 6))
    print("Archived prime divisors: h, observed, reference")
    for h in DEPTHS:
        hits = sum(n for valuation, n in counts.items() if valuation > h)
        print(h, hits, round(total/2**h, 3))


def forecast():
    u = BITS/30
    primes, means = leading()
    print("Modeled primes omitted by the square filter", leading(count=FULL_COUNT-COUNT)[0])
    total_lo, total_hi = harmonic_bounds(u, 1)
    assert COUNT/total_hi <= primes <= COUNT/total_lo
    assert 0 < COUNT/total_lo-primes < 2e-7
    print("Modeled primes and independent chance of at least one", primes,
          -expm1(COUNT*log1p(-primes/COUNT)))
    print("Depth, nested exceptions, semiprimes, removed by next depth, "
          "stress at 90% and 110% per extra factor")
    for h, mean in zip(DEPTHS, means):
        a = 2.0**-h
        lower, upper = harmonic_bounds(u, a)
        assert abs(COUNT*(lower-1)/total_hi-mean) < 0.0006
        assert abs(COUNT*(upper-1)/total_lo-mean) < 0.0006
        semi = primes*a*log(u-1)
        change = mean-primes*excess(u, a/2)
        assert 0 < semi <= mean and change > 0
        stress = [primes*excess(u, a*factor) for factor in (0.9, 1.1)]
        print(h, *(round(x, 7) for x in (mean, semi, change, *stress)))
    # Variation of bit length, independently of any modeling error.
    for bits in (332_192_813, 332_192_839):
        other_primes, other_means = leading(bits)
        assert abs(other_primes-primes) < 1e-7
        assert max(abs(x-y) for x, y in zip(means, other_means)) < 0.0002
    repeated = COUNT*4/(30*2**30)
    print("Repeated-factor model ceiling", repeated)
    print("Median least semiprime factor, in bits", 30*u/(1+sqrt(u-1)))
    for bits in (64, 128, 1024):
        v = bits/30
        print("Least semiprime factor through", bits, "bits",
              1+log(v/(u-v))/log(u-1))


def ratios(u):
    """Exact integral ratios up to three factors, with a truncated convergent series."""
    assert 1 < u < 4
    two = log(u-1) if u > 2 else 0.0
    three = 0.0
    if u > 3:
        # Integrate 2*atanh(y)/(1-y), y=(v-2)/v, from v=2 to v=u-1.
        y = (u-3)/(u-1)
        odd_sum = 0.0
        for i in range(1, 33):
            if i % 2:
                odd_sum += 1/i
            three += 2*odd_sum*y**(i+1)/(i+1)
    return 1.0, two, three


def small_progression(exponent, cutoffs):
    from flint import ctx, fmpz

    ctx.threads = 1
    common = lcm(*range(1, 4097))
    odd = 3 if exponent == 24 else 7
    powers = {v**odd for v in range(1, 256)}
    assert 256**odd > 25*6*2**16
    controls = []
    for j in range(2**16):
        multiplier = 6*j+1
        if common % multiplier or isqrt(multiplier)**2 == multiplier:
            continue
        if 25*multiplier in powers:
            continue
        n = 1+(25*multiplier << exponent)
        assert 25*multiplier < 2**exponent and n % 12 == 5
        factors = [(int(q), e) for q, e in fmpz(n).factor()]
        assert prod(q**e for q, e in factors) == n
        assert all(fmpz(q).is_prime() for q, _ in factors)
        controls.append((n, factors))
    print("Small progression exponent and eligible count", exponent, len(controls))
    for cutoff in cutoffs:
        counts = Counter()
        prediction = [0.0]*3
        nested = Counter()
        repeats = 0
        for n, factors in controls:
            if min(q for q, _ in factors) <= 2**cutoff:
                continue
            if any(e != 1 for _, e in factors):
                repeats += 1
                continue
            r = len(factors)
            assert r <= 3
            counts[r] += 1
            weights = ratios(log2(n)/cutoff)
            for i, ratio in enumerate(weights):
                prediction[i] += ratio/sum(weights)
            if r > 1:
                for h in DEPTHS:
                    if all(q % (2 << h) == 1 for q, _ in factors):
                        nested[h] += 1
        print("Control cutoff, repeats, counts and model for one to three factors",
              cutoff, repeats, [counts[r] for r in (1, 2, 3)],
              [round(v, 2) for v in prediction])
        print("Depth, observed, reference conditional on factor counts, full model")
        for h in DEPTHS:
            a = 2.0**-h
            observed_reference = counts[2]*a+counts[3]*a*a
            predicted = prediction[1]*a+prediction[2]*a*a
            print(h, nested[h], round(observed_reference, 3), round(predicted, 3))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    archive()
    forecast()
    small_progression(24, (12, 16))
    small_progression(28, (13, 18))
