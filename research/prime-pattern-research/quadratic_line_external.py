"""Coverage by external gcd products on a random affine search."""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from quadratic_line_deep import CLASSES, MASS, strike_loss
from quadratic_line_masks import budget, lines
from quadratic_line_rank import ball
from quadratic_line_stride import sample
from quadratic_line_supply import errors
from quadratic_line_visible import partial, prefix
from quadratic_line_window import RAW, WINDOW
from structure import primes_through


LOW, HIGH = Q(".09034256"), Q(".092728")
CUTOFFS = (64, 68, 72, 76, 80)
EXTRA = (84, 88, 92)
SCALE = 10**15
SHORT_CAP = Q(".119391")


def reciprocal_mass(first, last):
    """Upper bound on four times the split prime mass using both theta errors."""
    a = arb(2).log()*first
    b = arb(2).log()*last
    error = (1/a-1/b+3/(2*a*a)+1/(2*b*b))/20
    value = (b/a).log()+error
    rounded = Q(int((value*SCALE).upper().ceil().unique_fmpz()), SCALE)
    assert value <= ball(rounded)
    return rounded


def common_fractions():
    orders = (12, 11, 8, 5, 2)
    wrong = 0
    for s, t in product(range(33), repeat=2):
        terms = [(-1)**j*comb(t, j)*partial(s, d) for j, d in enumerate(orders)]
        assert sum(terms) >= int(s+t == 0)
        wrong += sum(terms[:-1]) < int(s+t == 0)
    assert wrong
    density, lo, hi, count = prefix()
    assert density < Q(".206")
    x = MASS-lo
    loss = sum(x**j*hi**(d+1)/(factorial(j)*factorial(d+1))
               for j, d in enumerate(orders))
    main = Q(".09267034")+Q(".206")*x**5/120+loss
    endpoints = sum(comb(CLASSES, j)*errors(count, d) for j, d in enumerate(orders))
    print("Prefix controls, failed after omission, endpoint bits", 33**2, wrong, endpoints.bit_length())
    remaining = LOW
    previous = 36
    result = {}
    for b in (45, *CUTOFFS, *EXTRA):
        if b == 45:
            upper = Q(".09358311")
        elif b == 64:
            upper = Q(".09485534")
        else:
            upper = main+Q(endpoints, RAW//2**b)
            assert upper < SHORT_CAP
        bound = reciprocal_mass(previous, b)*upper*(1+Q(2**b, RAW))
        remaining -= bound
        remaining = Q(remaining*SCALE//1, SCALE)
        print("Band boundary, density cap, removed fraction, remaining", b,
              float(upper), float(bound), float(remaining))
        if b >= 64 and remaining > 0:
            result[b] = remaining
        previous = b
    return result


def tail(bits, cutoff, refined=False):
    root = Q(1, 2**cutoff)+Q(1, RAW)
    if refined:
        root = max(SHORT_CAP*root, Q(1, 2**92)+Q(1, RAW))
    return 4*(bits//cutoff)*root


def cantelli(variance, gap):
    return variance/(variance+gap*gap) if gap > 0 else Q(1)


def lower_risk(fraction, threshold):
    if WINDOW*fraction <= threshold:
        return Q(1)
    return cantelli(WINDOW*fraction*(1-fraction), WINDOW*fraction-threshold)


def menu(common, bits, threshold, choices, refined=False):
    upper_risk = cantelli(WINDOW*HIGH*(1-HIGH), 6_500_000-WINDOW*HIGH)
    overhead = upper_risk+strike_loss(WINDOW, 165_000_000)
    ordinary = min(choices*lower_risk(common[b]-tail(bits, b), threshold) for b in CUTOFFS)
    union = min(lower_risk(u-tail(choices*bits, b), threshold) for b, u in common.items())
    best = Q(1)
    split = None
    for b, u in common.items():
        h = tail(bits, b, refined)
        gap = WINDOW*(u-h)-threshold
        if gap <= 0:
            continue
        for part in (Q(1, 4), Q(1, 2), Q(3, 4)):
            prefix_risk = lower_risk(u, threshold+WINDOW*h+gap*(1-part))
            tail_risk = cantelli(WINDOW*h, gap*(1-part))
            score = prefix_risk+choices*tail_risk
            if score < best:
                best = score
                split = b, part
    return overhead+ordinary, overhead+union, overhead+best, split


def redraws(common, bits):
    draws = budget(0)*86_400_000//WINDOW
    assert draws == 307
    for threshold in (650_000, 100_000):
        for exponent in range(64):
            risk = menu(common, bits, threshold, 2**exponent, True)[2]
            total = draws*(risk+Q(13, 10*threshold))
            if exponent == 16:
                print("Redraws, threshold, fixed menu log2, single risk, cumulative ceiling",
                      draws, threshold, exponent, float(risk), float(total))
            if total >= Q(1, 2):
                print("Redraw maximum certified menu exponent", exponent-1)
                break


def forecast():
    bits_year = 8*320*10**9*365*86400
    assert 2**66 < bits_year < 2**67
    print("Annual bits", bits_year)
    common = common_fractions()
    for b in (64, 67, 70):
        bits = 1 << b
        estimates = [common[k]-tail(bits, k) for k in CUTOFFS]
        print("Budget log2, raw survivor floors, best mean", b, list(map(float, estimates)),
              float(WINDOW*max(estimates)))
        for threshold in (650_000, 1_000_000):
            for n in (1, 1024, 65_536):
                results = menu(common, bits, threshold, n)
                print("Threshold, choices, plain/union/split risk, split parameters",
                      threshold, n, [float(min(r, 1)) for r in results[:3]], str(results[3]))
            last = [-1]*3
            for exponent in range(64):
                results = menu(common, bits, threshold, 1 << exponent)
                for j, risk in enumerate(results[:3]):
                    if risk < Q(1, 2):
                        last[j] = exponent
                if min(results[:3]) >= Q(1, 2):
                    break
            assert max(last) < 63
            print("Largest certified menu exponents", threshold, last)
        redraws(common, bits)


def miniature():
    menus = [[p for p in primes_through(b) if p > a and p % 16 in (1, 15)]
             for a, b in ((63, 128), (128, 256), (63, 256))]
    products = [prod(ps) for ps in menus]
    print("Menu bit sizes", [t.bit_length() for t in products])
    total = best_hits = variable_hits = variable_bits = 0
    for _, rows in lines():
        period = len(rows)
        if period > 64:
            continue
        length = period//2
        kept = {i for i, (_, keep, _) in enumerate(rows) if keep}
        active = []
        for ps, h in zip(menus, products):
            covered = {i for i in kept if gcd(rows[i][0], h) > 1}
            direct = [{i for i in kept if rows[i][0] % p == 0} for p in ps]
            assert set.union(*direct) == covered
            assert len(covered) <= sum(map(len, direct))
            assert all(len(group) <= 4*((period+p-1)//p) for p, group in zip(ps, direct))
            active.append(covered)
        factors = {i: int(fmpz(rows[i][0]).factor()[0][0]) for i in kept if not rows[i][2]}
        outcomes = []
        for start, stride in product(range(period), range(1, period, 2)):
            selected = set(sample(period, start, stride, length)) & kept
            counts = [len(selected & covered) for covered in active]
            outcomes.append(counts)
            joined = set(factors) & selected
            probe = prod({factors[i] for i in joined})
            assert {i for i in selected if gcd(rows[i][0], probe) > 1} == joined
            total += 1
            best_hits += max(counts)
            variable_hits += len(joined)
            variable_bits += probe.bit_length()
        for covered, outcomes_at_h in zip(active, zip(*outcomes)):
            p = Q(len(covered), period)
            assert sum(outcomes_at_h) == length*p*len(outcomes)
            variance = Q(sum(z*z for z in outcomes_at_h), len(outcomes))-(length*p)**2
            assert variance <= length*p*(1-p)
        # The low bit of the odd-stride enumeration selects a fixed alternative.
        seed_choice = sum(values[i % 2] for i, values in enumerate(outcomes))
        assert seed_choice <= sum(max(values) for values in outcomes)
    print("Draws, best fixed menu hits, draw-dependent hits and mean bits",
          total, best_hits, variable_hits, variable_bits/total)


if __name__ == "__main__":
    ctx.prec = 144
    ctx.threads = 1
    start = process_time()
    forecast()
    miniature()
    print("CPU excluding imports", process_time()-start)
