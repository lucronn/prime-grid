"""Riesel sign screen. Exact small experiments and an interval workload model."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import gcd, isqrt
import sys
from time import perf_counter

from flint import arb, ctx

from all_pairs import negative
from product import trace
from quantum import HERE, M, SIEVE, YEAR, lower_bound, model, unit_power

WORDS = 128
TRIALS = 5_000_000
CAP = 10_100_000


def starts(a, step, bits, pad, count):
    """The high bits of a random affine progression, before reduction modulo n."""
    mask = (1 << (bits+pad))-1
    value = a
    for _ in range(count):
        yield value >> pad
        value = (value+step) & mask


def check_starts():
    bits, pad, count = 3, 2, 8
    limit = 1 << (bits+pad)
    table = [tuple(starts(a, b, bits, pad, count)) for a in range(limit)
             for b in range(limit)]
    for i, j in combinations(range(count), 2):
        frequencies = Counter((row[i], row[j]) for row in table)
        assert len(frequencies) == 1 << (2*bits)
        assert set(frequencies.values()) == {1 << (2*pad)}
    return dict(seeds=len(table), pairs=count*(count-1)//2)


def scan(n, t):
    """Unit-restricted hyperbola parity. Cache the row inverses on small examples."""
    inverses = {}
    for x in range(n//4+1, n//2+1):
        try:
            inverses[x] = pow(x, -1, n)
        except ValueError:
            continue
    word = []
    z = t*t % n
    for _ in range(WORDS):
        parity = negative(t, n)
        for inv in inverses.values():
            parity ^= (z*inv % n) in inverses
        word.append(int(parity))
        if parity:
            break
        z = 4*z % n
        t = 2*t % n
    return word, len(inverses)*len(word)


def check_scan(n, t, word):
    """Independent diagonal counts, no modular inverses."""
    negative_roots = Counter(x*x % n for x in range(n//4+1, n//2+1) if gcd(x, n) == 1)
    for j, bit in enumerate(word):
        v = (t << j) % n
        expected = (negative_roots[v*v % n] + int(n < 4*v < 3*n)) % 2
        assert bit == expected
    assert not any(word[:-1]) and (word[-1] or len(word) == WORDS)


def controls():
    result = Counter()
    seconds = 0
    rows = []
    for m, size in ((6, 8), (8, 16), (10, 8)):
        seeds = list(starts(213_415, 483_291, 18, 3, size))
        # Include a nonunit and zero explicitly in separate replays below.
        trials = []
        for j, seed in enumerate(seeds):
            k = 5+6*j
            n = (k << m)-1
            assert n % 24 == 7 and k < (1 << m)-1
            t = seed % n
            start = perf_counter()
            word, products = scan(n, t)
            seconds += perf_counter()-start
            trials.append((k, n, t, word))
            result["products"] += products
        for k, n, t, word in trials:
            check_scan(n, t, word)
            prime = all(n % d for d in range(2, isqrt(n)+1))
            passed = not word[-1]
            if passed:
                # Deterministic Riesel proof with independent quadratic-ring arithmetic.
                assert (trace(4, (n+1)//4, n) == 0) == prime
                assert (unit_power((n+1)//4, n)[0] == 0) == prime
                result["proofs"] += 1
            assert passed or not prime
            result["primes" if prime else "composites"] += 1
            if not prime:
                result["rejected"] += int(not passed)
                result["composite_signs"] += len(word)
            rows.append(dict(n=n, t=t, prime=prime, signs=len(word), passed=passed))
    for n, t in ((319, 11), (319, 0), (1279, 0), (1087, 1), (735, 21)):
        word, _ = scan(n, t)
        check_scan(n, t, word)
        if t == 0:
            assert not any(word)
    return dict(totals=dict(result), cases=rows), seconds


def workload():
    assert sha256((HERE/"sieve.cpp").read_bytes()).hexdigest() == SIEVE["cpp_sha256"]
    current = model()
    assert current == json.loads((HERE/"quantum.json").read_bytes())["ideal_model"]
    assert SIEVE["noncube_survivors"] == current["survivors"] >= TRIALS
    assert SIEVE["trial_limit"] == 1 << 27 and M == 332192808
    width = M+31
    bits = width+160
    pad = (TRIALS-1).bit_length()-1
    assert TRIALS <= 1 << (pad+1)
    # Verify both ranges of the all-pairs error bound at the Riesel width.
    assert 2047 + WORDS - (width-1)//2048 < -600
    assert 2*(1+width) < 1 << 30 and width > 612
    assert (161**2048 << 640) < 200**2048
    error = Fraction(1, 1 << 600) + Fraction(1, 1 << 160)
    false_pass = TRIALS*(Fraction(2, 1 << WORDS) + error + Fraction(1, 1 << 610))
    assert false_pass < Fraction(1, 1 << 104)
    # Bound the sum of nonunit probabilities using disjoint prime divisors.
    max_factors = TRIALS*(width//27)
    nonunit_sum = (1+arb(max_factors)/(1 << 27)).log() + TRIALS*arb(2)**-160
    assert nonunit_sum < 14
    # Tail sums for the number of readings until the first disagreement.
    mean = 1 + sum(Fraction(1, 1 << j) + error for j in range(1, WORDS))
    centered = 1 - (Fraction(1, 2)-error)
    centered += sum((2*j-3)*(Fraction(1, 1 << j)+error) for j in range(2, WORDS))
    assert mean < 2 + Fraction(1, TRIALS)
    assert centered < 2 + Fraction(1, TRIALS)
    mean_cap = 2*TRIALS + 1 + WORDS*14 + WORDS
    var_cap = 2*TRIALS + 1 + WORDS**2*14
    overrun = Fraction(var_cap, (CAP-mean_cap)**2)
    assert overrun < Fraction(107, 100000)
    p = arb(current["density_per_quadrillion_lower"])/10**15
    hit = 1-(1-p)**TRIALS
    success = hit - arb(overrun.numerator)/overrun.denominator - arb(2)**-104
    assert success > arb("0.514")
    baseline = json.loads((HERE.parents[1]/"broad-screen/cuda/summary.json").read_bytes())
    proof_slot = int(baseline["days"]*86400)+1
    screen_time = YEAR-2*proof_slot
    assert 267*CAP < 100*screen_time
    return dict(positions=TRIALS, modulus_bits=width, seed_bits=2*(bits+pad),
                seed_bytes=(2*(bits+pad)+7)//8, reduction_bias_exponent=-160,
                sum_nonunit_bound=14, any_false_pass_exponent=-104, signs=WORDS,
                mean_ceiling=mean_cap, variance_ceiling=var_cap, sign_cap=CAP,
                overrun_ppb_ceiling=-lower_bound(-arb(overrun.numerator)/overrun.denominator, 10**9),
                iid_hit_ppb_floor=lower_bound(hit, 10**9), success_ppb_floor=lower_bound(success, 10**9),
                seconds_per_proof_slot=proof_slot, screening_seconds=screen_time,
                milliseconds_per_sign_floor=screen_time*1000//CAP,
                direct_rows_log2_lower=width-3)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record only for the initial run")
    ctx.prec = 192
    start = perf_counter()
    small, seconds = controls()
    result = dict(controls=small, seeds=check_starts(), model=workload())
    elapsed = perf_counter()-start
    file = HERE/"stream_signs.json"
    if sys.argv[1:]:
        with file.open("x") as out:
            json.dump(dict(result=result, screen_seconds=seconds, total_seconds=elapsed), out, indent=2)
            out.write("\n")
    assert json.loads(file.read_bytes())["result"] == result
    print(small["totals"], "screen and total seconds", round(seconds, 4), round(elapsed, 4))
    print(result["model"])


if __name__ == "__main__":
    main()
