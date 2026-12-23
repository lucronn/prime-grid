"""Small CPU simulations of two conditional phase screens and campaign bounds."""

from fractions import Fraction
from itertools import product
import json
from math import ceil, gcd, isqrt
import sys
from time import perf_counter

from flint import acb, arb, ctx

from erased_bits import window
from readout_root import predictor, probability_ppm
from shift_budget import HERE, M, PPB, SCALE, Rule, chance, lower_bound, walk
from shift_test import negative

INDEX_BITS = 6
BRANCHES = 1 << INDEX_BITS


def cube_average(signs, width):
    """Exact mean probability over base points and independent shifts."""
    n = len(signs)
    first = (n+1-width)//2
    vector = signs
    for _ in range(INDEX_BITS):
        neighbor_sum = window(vector, first, width)
        vector = [width*x-y for x, y in zip(vector, neighbor_sum)]
    return Fraction(sum(x*y for x, y in zip(signs, vector)), n*(2*width)**INDEX_BITS)


def direct_cube(signs, width):
    """Prepare each of the 64 signed branches explicitly on small grids."""
    n = len(signs)
    first = (n+1-width)//2
    total = 0
    for shifts in product(range(first, first+width), repeat=INDEX_BITS):
        locations = [0]
        for s in shifts:
            locations += [(j+s) % n for j in locations]
        parity = [(k, (-1)**u.bit_count()) for u, k in enumerate(locations)]
        for t in range(n):
            amplitude = sum(sign*signs[(t+k) % n] for k, sign in parity)
            total += amplitude**2
    return Fraction(total, n*width**INDEX_BITS*BRANCHES**2)


def classify(k, n, cutoff):
    """Use only the measured frequency and the modulus."""
    if k == 0:
        return "neutral"
    if min(k, n-k) <= cutoff:
        return "hit" if gcd(k, n) == 1 else "factor"
    square = k*k % n
    d = isqrt(square)
    if d*d == square and 0 < d <= cutoff and 1 < gcd(k-d, n) < n:
        return "factor"
    return "neutral"


def example(n, width, split=None, known=False):
    if split:
        a, b = split
        assert a*b == n and a < b and gcd(a, b) == 1
        inv_b, inv_a = pow(b, -1, a), pow(a, -1, b)
        h = (b*inv_b-a*inv_a) % n
        assert h*h % n == 1 and h not in (1, n-1)
    if known:
        signs = [1 if negative(t*inv_b, a) == negative(t*inv_a, b) else -1
                 for t in range(n)]
    else:
        signs = [predictor(t*t % n, n) for t in range(n)]
    values = {}
    for t, sign in enumerate(signs):
        assert values.setdefault(t*t % n, sign) == sign

    cutoff = isqrt(n-1)//2
    assert (2*cutoff)**2 < n
    cube = cube_average(signs, width)
    explicit = n <= 255
    if explicit:
        assert cube == direct_cube(signs, width)

    # Compare the exact shift operator with independent interval Fourier sums.
    spectrum = acb.dft(signs)
    mass = {name: arb(0) for name in ("hit", "factor", "neutral")}
    expected = arb(0)
    checked = 0
    for k, value in enumerate(spectrum):
        category = classify(k, n, cutoff)
        if split and category == "hit":
            mate = h*k % n
            assert classify(mate, n, cutoff) == "factor"
            assert abs(value-spectrum[mate]) < arb(2)**-80
            checked += 1
        probability = (abs(value)/n)**2
        mass[category] += probability
        if k:
            angle = arb.pi()*k/n
            kernel = (-1)**k*(width*angle).sin()/(width*angle.sin())
            expected += probability*((1-kernel)/2)**INDEX_BITS
    assert abs(sum(mass.values())-1) < arb(2)**-80
    ideal = arb(cube.numerator)/cube.denominator
    assert abs(expected-ideal) < arb(2)**-80
    if split:
        assert mass["factor"]+arb(2)**-80 > mass["hit"]
    else:
        assert mass["factor"] == 0
    return dict(n=n, seed_width=width, known_split_control=known,
                full_cutoff=cutoff, checked_mates=checked, explicit_cube=explicit,
                cube_exact=str(cube), cube_ppm=probability_ppm(ideal),
                full_ppm={key: probability_ppm(value) for key, value in mass.items()})


def full_walk_controls():
    """Exhaustive three-outcome tapes for four hits within eight calls."""
    cases = []
    for hits, factors in [(0, 0), (1, 1), (2, 5), (5, 5), (9, 0)]:
        weights = [hits, factors, 10-hits-factors]
        accepted = cost = 0
        for tape in product(range(3), repeat=8):
            weight = 1
            for event in tape:
                weight *= weights[event]
            successes = 0
            for calls, event in enumerate(tape, 1):
                if event == 1 or (calls == 1 and event != 0):
                    break
                successes += event == 0
                if successes == 4:
                    accepted += weight
                    break
            cost += calls*weight
        if factors >= hits:
            assert cost <= 2*10**8 and 16*accepted <= 10**8
        else:
            assert 10*accepted > 8*10**8
        cases.append(dict(hit_tenths=hits, factor_tenths=factors,
                          accepted_per_100m=accepted, calls_per_100m=cost))
    return cases


def campaign(count, cap, rounds, keep_ppb, moments, false, base):
    first, second, fourth = moments
    margin = cap-count*first-4*rounds
    assert margin > 0
    overrun = (2*count*fourth+3*(count*second)**2)/Fraction(margin)**4
    initial = chance(count, base["density_per_quadrillion_floor"], keep_ppb)
    loss = false+overrun
    probability = initial-arb(loss.numerator)/loss.denominator
    assert probability > arb("0.502")
    return dict(count=count, cap=cap, rounds=rounds, keep_ppb=keep_ppb,
                mean_calls_ceiling_millionths=ceil(first*10**6),
                overrun_ppb_ceiling=ceil(PPB*overrun),
                success_ppb_floor=lower_bound(probability, PPB),
                microseconds_per_call_floor=base["screening_seconds"]*10**6//cap)


def budgets():
    base = json.loads((HERE/"shift_budget.json").read_bytes())["result"]
    assert M+31 == 332192839 and base["screening_seconds"] == 27023998
    full_rate = Fraction(36859, 40955)
    # Conditional on a hit in round 1, at least 129 misses among the
    # following 255 trials would be needed to fall short of 128 hits.
    tail = 2**255*(1-full_rate)**129
    assert full_rate*(1-tail) > Fraction(899980, 10**6)
    full_false = Fraction(5_400_000, 2**128)
    assert full_false < Fraction(1, 2**105)
    full = campaign(5_400_000, 11_100_000, 256, 899_980_000,
                    (2, 512, 2*256**3), full_false, base)

    pi = arb.pi()
    assert pi**2 < 10
    assert (1-arb(1)/1000)*arb("0.251") > arb(1)/4
    assert (2*pi/128)**2/6 < arb(1)/1000
    assert 1-arb("0.1")/arb("0.749") > arb("0.866")
    assert Fraction(INDEX_BITS*2, 4**2) <= 1
    assert (arb(2)/pi)**4 > (arb(2)/3)**(INDEX_BITS-1)
    beta = Fraction(33, 64)**INDEX_BITS
    comp = (1+2*beta)/3
    assert comp+Fraction(7, 2**160) < Fraction(346, 1000)
    rule = Rule(3, 5, 0, 420, 1024)
    false, *moments = walk(rule, 346_000_000, True)
    cube_false = Fraction(7_000_000*false, SCALE)
    assert cube_false < Fraction(1, 2**150)
    keep = walk(rule, 865_999_999, False)[0]*PPB//SCALE
    cube = campaign(7_000_000, 12_800_000, rule.rounds, keep,
                    [Fraction(x, SCALE) for x in moments], cube_false, base)
    return dict(full=full, cube=cube, cube_composite_bound=str(comp),
                cube_index_bits=INDEX_BITS, cube_rule=rule._asdict())


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first calculation only")
    ctx.prec = 160
    start = perf_counter()
    examples = [example(127, 2), example(255, 2, (15, 17)),
                example(1279, 10), example(5119, 40),
                example(27263, 212, (137, 199)),
                example(27263, 212, (137, 199), known=True)]
    result = dict(examples=examples, walks=full_walk_controls(), budgets=budgets())
    elapsed = perf_counter()-start
    path = HERE/"phase_screen.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(dict(result=result, seconds=elapsed), out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes())["result"] == result
    print(result["budgets"])
    for row in examples:
        print(row["n"], row["cube_ppm"], row["full_ppm"], row["checked_mates"])
    print(round(elapsed, 4), "seconds")


if __name__ == "__main__":
    main()
