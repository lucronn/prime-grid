"""Centered-distance interval caps and conditional likelihood-ratio campaigns."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from math import ceil, comb, exp, gcd, log
import sys

from flint import arb, ctx, fmpz

from adjacent_mirror import distance
from bin_budget import MAX_PRIMES, SEED_BITS, SHARED_SECONDS, first_two
from free_mirror import involution
from shift_budget import HERE, PPB, lower_bound


PREFIX = 512
UPPER = 100
# Error denominator, fixed centers (0 allows any estimate), prime accuracy %,
# lower barrier magnitude in hundredths, rounds, ranks, total draw cap.
PLANS = (
    (100, 0, 60, 60, 24_000, 10_020_000, 888_000_000),
    (100, 25, 60, 55, 14_000, 10_520_000, 514_000_000),
    (16, 0, 75, 60, 76_000, 10_350_000, 2_709_000_000),
    (16, 4, 75, 45, 6_000, 10_190_000, 178_000_000),
    (16, 0, 80, 50, 11_000, 10_430_000, 358_000_000),
    (32, 0, 75, 45, 5_000, 10_530_000, 159_000_000),
    (100, 0, 75, 29, 2_000, 10_590_000, 66_000_000),
    (8, 2, 80, 55, 29_000, 10_460_000, 920_000_000),
)


def composite_rate(den, centers):
    epsilon = Fraction(1, den)
    delta = Fraction(1, 1 << 30) + Fraction(1, 1 << 256)
    if centers:
        assert den == 4 * centers and centers <= 25
        assert 2 * delta + 2 * centers * delta**2 < Fraction(10, PPB)
        return Fraction(1, 2) + Fraction(1, 2 * centers) + Fraction(10, PPB)
    assert delta / 2 < Fraction(1, PPB)
    return Fraction(1, 2) + 4 * epsilon - 8 * epsilon**2 + Fraction(1, PPB)


def exits(p, gain, loss, barrier, steps):
    """Count prefixes surviving the lower boundary, irrespective of upper exits."""
    width = gain + loss
    ways = [1]
    mean_credit = arb(0)
    risk_credit = arb(0)
    previous = -1
    for j in range(1, steps + 1):
        ways = [a + b for a, b in zip(ways + [0], [0] + ways)]
        cut = int(((j * loss - barrier) / width).floor().unique_fmpz())
        if cut <= previous:
            continue
        assert cut == previous + 1
        previous = cut
        overshoot = j * loss - cut * width - barrier
        assert overshoot > 0 and overshoot < loss
        mass = ways[cut] * p**cut * (1 - p)**(j - cut)
        ways[cut] = 0
        mean_credit += mass * (loss - overshoot)
        risk_credit += mass * (1 - (-overshoot).exp())
    return mean_credit, risk_credit


def crossing_control(p, target, barrier, expected):
    """Independently enumerate full tapes with the likelihood product."""
    gain = target / p
    miss = (1 - target) / (1 - p)
    mean = risk = 0.0
    for tape in product((0, 1), repeat=12):
        value = 1.0
        for win in tape:
            value *= gain if win else miss
            if value <= exp(-barrier):
                mass = p**sum(tape) * (1 - p)**(12 - sum(tape))
                extra = -log(value) - barrier
                mean += mass * (-log(miss) - extra)
                risk += mass * (1 - exp(-extra))
                break
    assert abs(mean - float(expected[0])) < 1e-12
    assert abs(risk - float(expected[1])) < 1e-12


def budget(base, den, centers, accuracy, hundredths, rounds, count, cap):
    p0 = composite_rate(den, centers)
    p = arb(p0.numerator) / p0.denominator
    target, barrier = arb(accuracy) / 100, arb(hundredths) / 100
    assert p < target and rounds >= PREFIX and count <= base["available_positions"]
    gain = (target / p).log()
    loss = ((1 - p) / (1 - target)).log()
    width = gain + loss
    drift0 = loss - p * width
    drift1 = target * width - loss
    assert drift0 > 0 and drift1 * rounds > UPPER
    crossing_control(float(p), float(target), float(barrier), exits(p, gain, loss, barrier, 12))
    mean_credit, risk_credit = exits(p, gain, loss, barrier, PREFIX)
    mean = (barrier + loss - mean_credit) / drift0
    second = ((barrier + loss)**2 + p * (1 - p) * width**2 * mean) / drift0**2
    timeout = (-2 * (rounds * drift1 - UPPER)**2 / (rounds * width**2)).exp()
    keep = lower_bound(1 - (-barrier).exp() * (1 - risk_credit) - timeout, PPB)
    assert keep > 0

    density = base["density_per_quadrillion_floor"]
    tv = arb(rounds) / (1 << 160)
    false = count * ((-arb(UPPER)).exp() + tv)
    assert false < arb(2)**-110
    margin = cap - count * mean - MAX_PRIMES * rounds
    assert margin > 0
    overrun = (count * second + 2 * count**2 * rounds**2 * tv) / margin**2
    high = arb(density + 1) / 10**15
    tail = comb(count, MAX_PRIMES + 1) * high**(MAX_PRIMES + 1)
    success = first_two(count, density, keep) - tail - overrun - false - tv
    assert success > arb("0.502")
    seconds = base["screening_seconds"] - SHARED_SECONDS * rounds
    return dict(error_denominator=den, fixed_centers=centers, prime_percent=accuracy,
                composite_ppb_ceiling=ceil(p0 * PPB), reject_hundredths=-hundredths,
                rounds=rounds, positions=count, draw_cap=cap,
                composite_mean_millidraws_ceiling=-lower_bound(-mean, 1000),
                composite_second_moment_ceiling=-lower_bound(-second, 1),
                prime_timeout_ppb_ceiling=-lower_bound(-timeout, PPB),
                prime_retained_ppb_floor=keep, any_false_pass_log2_ceiling=-110,
                overrun_ppb_ceiling=-lower_bound(-overrun, PPB),
                campaign_success_ppb_floor=lower_bound(success, PPB),
                shared_seconds=SHARED_SECONDS * rounds, microseconds_per_draw=seconds * 10**6 // cap)


def best_window(values, den, n):
    """Maximum number served by one arbitrarily centered closed interval."""
    values.sort()
    left = best = 0
    for right, x in enumerate(values):
        while den * (x - values[left]) > 2 * n:
            left += 1
        best = max(best, right + 1 - left)
    return best


def composite_control(a, b):
    n = a * b
    assert gcd(a, b) == 1
    h = involution(a, b)
    labels = defaultdict(list)
    for t in range(n):
        x, y = distance(t, n), distance(t * h % n, n)
        assert abs(x - y) == min(distance((1 + h) * t % n, n), distance((1 - h) * t % n, n))
        labels[t * t % n].append(x)
    hits = {}
    for den in (8, 16, 32, 100):
        centers = den // 4
        apart = (a - 1 - 2 * (2 * a // den)) * (b - 1 - 2 * (2 * b // den))
        best = sum(best_window(values, den, n) for values in labels.values())
        assert 2 * best <= 2 * n - apart
        if fmpz(a).is_prime() and fmpz(b).is_prime():
            assert 2 * best == 2 * n - apart
            assert gcd(centers, n) == 1
            cells = [2 * centers * distance(t, n) // n for t in range(n)]
            equal = sum(cells[t] == cells[h * t % n] for t in range(n))
            grid_best = sum(max(Counter(2 * centers * x // n for x in values).values())
                            for values in labels.values())
            assert 2 * grid_best == n + equal and grid_best <= best
            delta = Fraction(1, a) + Fraction(1, b)
            assert Fraction(equal, n) <= centers * (Fraction(1, centers) + 2 * delta)**2
        hits[str(den)] = dict(best=best, ceiling=n - apart // 2)
    return dict(a=a, b=b, n=n, windows=hits)


def prime_control(p):
    assert fmpz(p).is_prime() and p % 8 == 7
    errors = {"square_label": [], "one_early": []}
    for t in range(p):
        z = t * t % p
        estimate = pow(z, (p + 1) // 8, p)
        truth = distance(t, p)
        assert distance(estimate * estimate % p, p) == truth
        errors["square_label"].append(abs(truth - distance(z, p)))
        errors["one_early"].append(abs(truth - distance(estimate, p)))
    assert sorted(errors["square_label"]) == sorted(errors["one_early"])
    # Verify the two centered maps are inverses at every available level.
    levels = ((p + 1) & -(p + 1)).bit_length() - 3
    forward = list(range((p + 1) // 2))
    for skipped in range(1, levels + 1):
        forward = [distance(t * t % p, p) for t in forward]
        exponent = (p + 1) >> (skipped + 1)
        for t in range(len(forward)):
            assert forward[distance(pow(t, exponent, p), p)] == t
    return dict(p=p, levels=levels, inverse_checks=levels * len(forward),
                hits={key: {str(den): sum(den * e <= p for e in values)
                            for den in (8, 16, 32, 100)} for key, values in errors.items()})


def run():
    ctx.prec = 192
    base = json.loads((HERE / "screen_band.json").read_bytes())
    assert SEED_BITS == 664385838 and MAX_PRIMES == 16 and SHARED_SECONDS == 10
    assert base["screening_seconds"] == 27023977
    assert base["density_per_quadrillion_floor"] == 160846852
    # Fourth moment and Fourier norm margins for raw and adaptive estimates.
    assert (332192838 - 166096420 - 5) // 4 == 41524103
    assert 41524103 - 59 == 41524044
    assert 41524103 - 30 * (1_300_000 + 1) == 2524073
    splits = [(9, 65), (25, 77), (43, 61), (67, 277), (139, 157), (107, 317)]
    return dict(accept=UPPER, exit_prefix=PREFIX, raw_control_tapes=4096 * len(PLANS),
                schedules=[budget(base, *row) for row in PLANS],
                composites=[composite_control(*row) for row in splits],
                primes=[prime_control(p) for p in (16447, 42751, 41983, 84991)])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    result = run()
    path = HERE / "bin_tolerance.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    for row in result["schedules"]:
        print(row["error_denominator"], row["fixed_centers"], row["prime_percent"],
              row["campaign_success_ppb_floor"], row["microseconds_per_draw"])
