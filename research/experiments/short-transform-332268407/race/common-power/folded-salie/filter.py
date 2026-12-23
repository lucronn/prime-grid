"""Classical Salié interference screen. Direct summation is only for small inputs."""

from collections import Counter
import json
from math import gcd, isqrt, prod
from pathlib import Path
from random import Random
import sys
from time import perf_counter

from flint import arb, ctx, fmpz

HERE = Path(__file__).resolve().parent
MARGIN_BITS = 44


def cos_phase(t, n):
    return (arb(2*(t % n))/n).cos_pi()


def salie_difference(n, t):
    """Actual additive-character sum with no factorization, for odd n = 3 mod 4."""
    assert n % 4 == 3 and gcd(t, n) == 1
    b = (pow(t, 2, n) * pow(4, -1, n)) % n
    # Pair a with -a. The sine and the Jacobi symbol both change sign.
    total = arb(0)
    for a in range(1, (n+1)//2):
        character = fmpz(a).jacobi(n)
        if character:
            phase = (pow(a, -1, n) + b*a) % n
            total += character * (arb(2*phase)/n).sin_pi()
    return 2*total/arb(n).sqrt() - 2*cos_phase(t, n)


def root_difference(n, t):
    """Independent exact root enumeration for small odd moduli."""
    return 2*sum(cos_phase(t*x, n) for x in range(2, (n+1)//2) if (x*x-1) % n == 0)


def crt_difference(n, t, powers):
    """Factored reference calculation. Not used for screening."""
    angles = [t*pow(n//q, -1, q) % q for q in powers]
    value = prod(2*cos_phase(a, q) for a, q in zip(angles, powers))
    return value - 2*cos_phase(t, n)


def decide(n, t):
    d = gcd(t, n)
    if d != 1:
        return "retry" if d == n else "divisor"
    value = salie_difference(n, t)
    tolerance = arb(2)**-MARGIN_BITS
    assert value.rad() < tolerance
    return "keep" if abs(value.mid()) <= tolerance else "phase"


def controls():
    stats = Counter()
    random = Random(421624)
    for n in range(7, 1024, 4):
        factors = fmpz(n).factor()
        powers = [int(p)**e for p, e in factors]
        stats["moduli"] += 1
        stats["repeated"] += any(e > 1 for _, e in factors)
        for t in (1, 2, random.randrange(1, n)):
            if gcd(t, n) != 1:
                continue
            value = salie_difference(n, t)
            roots = root_difference(n, t)
            assert abs(value - roots) < arb(2)**-100
            assert abs(value - crt_difference(n, t, powers)) < arb(2)**-100
            stats["sum_checks"] += 1
        if len(powers) == 2:
            left, right = (salie_difference(n, t) for t in (1, 2))
            assert abs(right - (left*left - 2)) < arb(2)**-100
            assert max(abs(left), abs(right)) > arb("0.99999")
            stats["two_powers"] += 1
    assert decide(175, 5) == "divisor"
    assert decide(175, 175) == "retry"
    return dict(stats)


def screen():
    random = Random(608712)
    blocks = []
    seconds = 0
    for m, size in ((4, 2), (6, 10), (8, 12), (10, 8)):
        t = random.getrandbits(m+90)
        inputs = [((5+6*j) << m)-1 for j in range(size)]
        assert all(n % 24 == 7 and n < ((1 << m)-1)**2 for n in inputs)
        start = perf_counter()
        decisions = [decide(n, t) for n in inputs]
        seconds += perf_counter() - start
        selected = [j for j, choice in enumerate(decisions) if choice == "keep"]
        # Evaluate deterministic truth only after all the character sums.
        primes = [j for j, n in enumerate(inputs) if all(n % d for d in range(2, isqrt(n)+1))]
        assert primes == selected
        blocks.append(dict(m=m, size=size, t=t, kept=selected, results=dict(Counter(decisions))))
    return blocks, seconds


def upper(value, scale=10**12):
    return int((value*scale).upper().ceil().unique_fmpz())


def scale():
    sieve = json.loads((HERE.parent / "folded-lucas/sieve.json").read_bytes())
    m = sieve["m"]
    limit = sieve["trial_limit"]
    count = sieve["noncube_survivors"]
    assert limit == 1 << 27 and sieve["surviving_cubes"] == 0
    assert (1 << 30) < sieve["k0"] < sieve["k0"] + 6*(sieve["count"]-1) < (1 << 31)
    assert m % 2 == 0 and sieve["k0"] % 6 == 5 and m == 332192808
    pi = arb.pi()
    two = arb(2)
    # Choose one frequency for every index. The residual test allows
    # absolute error h and threshold h, so false passes have |D| <= 2h.
    h = two**-MARGIN_BITS
    continuous = 2/pi * (h.asin() + h*(2/h).log())
    grid = 55*28*two.log()/(m+30) + count/two**55 + count/two**54
    bias = count/two**59
    retry = count/two**(m+30)
    total = count*continuous + grid + bias + retry
    assert total < arb("0.00001729")
    # Alternative schedule with independent shared frequencies and
    # lower precision. Includes the trivial gcd=t=n case as a pass.
    tradeoffs = []
    for bits in (2, 4, 8, 12, 16, 24):
        radius = two**-bits
        bound = 2/pi*(radius.asin()+radius*(2/radius).log()) + 2/two**27
        bound += two**-59 + two**(-m-30)
        rounds = 1
        while count*bound**rounds > arb("0.00002"):
            rounds += 1
        # Adaptive probing stops at first rejection.
        tradeoffs.append(dict(bits=bits, max_rounds=rounds,
                              false_per_trillion_upper=upper(count*bound**rounds),
                              expected_milli_probes_composite_upper=upper(
                                  (1-bound**rounds)/(1-bound), 1000)))
    assert count == 12082520
    return dict(shared_random_bits=m+90, survivors=count, tolerance_bits=MARGIN_BITS,
                continuous_per_trillion=upper(count*continuous), grid_per_trillion=upper(grid),
                bias_per_trillion=upper(bias), any_false_pass_per_trillion=upper(total),
                seconds_full_batch_per_input_milli=365*86400*1000//count,
                min_half_scan_exponent=m+29, lower_precision=tradeoffs)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions and use --record only on first run")
    ctx.prec = 160
    ctx.threads = 1
    checks = controls()
    blocks, seconds = screen()
    results = dict(controls=checks, small=blocks, target=scale())
    path = HERE / "filter.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(dict(**results, direct_seconds=seconds), out, indent=2)
            out.write("\n")
    record = json.loads(path.read_bytes())
    record.pop("direct_seconds")
    assert results == record
    print(checks, blocks, results["target"], seconds)


if __name__ == "__main__":
    main()
