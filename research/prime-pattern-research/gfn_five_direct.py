"""Five direct comparison rows with a four-fault budget on the clipped GFN grid."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import combinations, product
from math import gcd
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from flint import fmpz
from gmpy2 import mpz
import numpy as np

import gfn_clipped_pool as clipped
import gfn_guarantee as recovery
import gfn_stream as stream
from gfn_checks import SPAN
from gfn_coded_rows import RATES, accumulate_rows
from gfn_joint_rows import joint, maximum_correction, rhs_cost


ROWS = range(5)
NANOS = tuple(round(price*1_000_000) for price in RATES)


def cyclic(blocks):
    tested = wrong = 0
    for order in (3, 4, 5, 7, 8, 9):
        for distances in ((0, 1, 2, 3), (0, 2, 5, 11), (1, 2, 4, 6)):
            matrix = [[pow(2, t*k, order) for t in distances] for k in (*ROWS, *blocks)]
            for x in product(range(order), repeat=4):
                failed = [sum(i*j for i, j in zip(row, x)) % order != 0 for row in matrix]
                errors = sum(bool(v) for v in x)
                if any(failed[5:]):
                    assert errors+sum(failed[:5]) > 4
                tested += len(blocks)
                wrong += sum(failed[5:])
    print("Cyclic pattern / spacing tests, wrong endpoints", tested, wrong)


def trajectory(p, block, factors):
    """Apply multiplicative errors, then compute five independent direct comparisons."""
    widths = (3,)+(block,)*(len(factors)-1)
    words = (3, 1, 7, 2, 5)[:len(factors)]
    clean = observed = 3
    samples = []
    for width, chunk, factor in zip(widths, words, factors, strict=True):
        clean = pow(clean, 1 << width, p)*pow(3, chunk, p) % p
        observed = pow(observed, 1 << width, p)*pow(3, chunk, p)*factor % p
        samples.append(observed)
    mask = 0
    for k in ROWS:
        acc = 1
        for sample in samples[:-1]:
            acc = pow(acc, 1 << k, p)*sample % p
        extra = sum(c << (k*i) for i, c in enumerate(reversed(words)))
        value = joint(acc, 3, k, 3+k*(len(samples)-1), block, extra, p, True)
        mask |= (value != observed) << k
    return clean, observed, mask


def physical_controls():
    p = 40**2+1
    assert fmpz(p).is_prime() and pow(42, 5, p) == 1
    erasures = wrong = 0
    for x in product(range(5), repeat=4):
        f = sum(v != 0 for v in x)
        exact, end, mask = trajectory(p, 30, [pow(42, v, p) for v in x])
        for bad in range(32):
            if f+bad.bit_count() <= 4:
                assert mask & ~bad or end == exact
                erasures += 1
                wrong += end != exact
    for block, sign, expected in ((30, 1, 21), (31, -1, 10)):
        clean, end, mask = trajectory(p, block, [42, 1, pow(42, sign, p)])
        assert clean != end and mask == expected and (mask & 15).bit_count() == 2
    clean, end, mask = trajectory(197, 32, [36**4, 36**2, 36])
    assert clean != end and mask == 4
    # 40 is 0 mod 5 and 1 mod 13. A component can disappear despite all passes.
    clean, end, mask = trajectory(65, 30, [40, 1, 1])
    assert mask == 0 and clean != end and end % 5 == 0 and end % 13 == clean % 13 != 0
    assert pow(end, 1 << 30, 65) != 0
    assert trajectory(65, 30, [0, 1, 1])[1:] == (0, 0)
    print("Small GFN erasures, wrong endpoints, partial zero", erasures, wrong, clean, end)


def strip(value):
    for p in (2, 3):
        while value % p == 0:
            value //= p
    return value


def triple_witness(indices, endpoint):
    # Build a discrepancy from three transition locations, vanishing on the triple.
    a, b, c = indices
    v, w = 1 << (b-a), 1 << (c-a)
    for z in range(3, 7):
        h = (v**z-1)//(v-1)
        order = strip(w**z-1-h*(w-1))
        if order == 1:
            continue
        def discrepancy(k):
            y = pow(2, k-a, order)
            return (pow(y, z, order)-1-h*(y-1)) % order

        if discrepancy(endpoint):
            assert not any(discrepancy(k) for k in indices)
            return True
    return False


def four_rows():
    # For two intact indices a and a+d use 4^(k-a)-1 at distances 2 and 0.
    for d in range(2, 21):
        order = strip(4**d-1)
        assert next(i for i in range(1, d+1) if pow(4, i, order) == 1) == d
    shapes = compatible = bounded = trials = 0
    for rest in combinations(range(1, 21), 3):
        indices = (0, *rest)
        shapes += 1
        conditions = [(a, b-a) for a, b in combinations(indices, 2)]
        if any((a-b) % gcd(d, e) for (a, d), (b, e) in combinations(conditions, 2)):
            continue
        compatible += 1
        found = False
        for block in range(2*indices[-1], 8193, indices[-1]):
            if any((block-a) % d for a, d in conditions):
                continue
            assert any(triple_witness(t, block) for t in combinations(indices, 3))
            found = True
            trials += 1
        bounded += found
    assert (shapes, compatible, bounded, trials) == (1140, 442, 355, 11311)
    print("Four rows, shapes, pair-compatible, within range, triples needed",
          shapes, compatible, bounded, trials)


def full_span(step, block, odd):
    size = (odd.bit_length()+7)//8
    data = odd.to_bytes(size, "big")
    span = stream.Interval(0, SPAN, block, 5)
    seed = (3, 3)
    records = stream.records(step, data, 8*size-odd.bit_length()+1, seed, span)
    end, states, corrections = accumulate_rows(records, span, odd, ROWS)
    assert end == stream.independent(seed, odd, 0, SPAN)
    for i, p in enumerate(stream.MODULI):
        for k, value in enumerate(states[i]):
            shift = span.first+k*span.interiors
            def check(acc, word):
                return joint(acc, seed[i], k, shift, block, word, p, True) == end[i]

            assert check(value, corrections[k])
            assert not check(value*3 % p, corrections[k])
            assert not check(value, corrections[k] ^ 1)
    print("Full span, spacing, supplied bits, residues", block, odd.bit_length()-1, end)


def stream_controls(mixed, plain):
    rng = Random(20261221466)
    with TemporaryDirectory() as folder:
        step = stream.build(Path(folder))
        full_span(step, mixed, (mpz(1) << (SPAN+1))-1)
        partial = SPAN//2+17
        full_span(step, mixed, mpz(rng.getrandbits(partial) | (1 << partial)))
        full_span(step, plain, mpz(1))

def scan(block, widths, setup_products):
    """Vectorized cache-width comparison with the same lexicographic ties as plan()."""
    n, rem = divmod(SPAN-1, block)
    first = rem+1
    square, multiply, widen, compare = NANOS
    assert 3*square < 2*multiply
    squares, products = 10*(n-1), 5*(n-1)+1
    add_s = add_p = 0
    tail_weight = 0
    for k in ROWS:
        size = block-k
        runs = widths[:size]
        copies, tail = np.divmod(size, runs)
        product_cost = setup_products[:size]+copies+tail
        shift = first+k*n
        extra = np.maximum(0, shift-block+runs)
        weight = 2*extra+3*product_cost
        # Width is the last tie breaker. Equal weight and extra imply equal products.
        assert shift < 8192
        best = int(np.argmin(8192*weight+extra))
        squares += block-1+int(extra[best])
        products += int(product_cost[best])
        top = max(shift, block-1-best)
        bits = maximum_correction(block, k, first, n).bit_length()
        add_s += max(0, bits-1-top)
        add_p += int(bits > top)
        tail_weight += int(np.min(2*(k*n+runs)+3*product_cost))

    overhead = 10**10+(n+2)*widen+6*compare
    plain = overhead+squares*square+products*multiply
    mixed = plain+add_s*square+add_p*multiply
    # Bound plain tail in thirds of a nanosecond, exactly as in recovery.cap.
    base = overhead+(10*(n-1)+5*(block-1))*square+(5*(n-1)+1)*multiply
    tail = 3*base+tail_weight*multiply
    assert 3*plain <= tail and plain <= mixed
    return 3*mixed, 3*plain, tail


def reference(block, mixed):
    n, rem = divmod(SPAN-1, block)
    first = rem+1
    squares, products = 0, 1
    for k in ROWS:
        word = maximum_correction(block, k, first, n) if mixed else 0
        s, m = rhs_cost(block, k, first+k*n, word, True)
        squares += (n-1)*k+s
        products += n-1+m
    counts = (squares, products, n+2, 6)
    seconds = 10**10+sum(n*v for n, v in zip(counts, NANOS, strict=True))
    print("Reference", block, mixed, first, counts)
    return 3*seconds


def grid():
    widths = np.arange(1, 3601, dtype=np.int32)
    setup = np.array([i.bit_length()+i.bit_count()-2 for i in range(1, 3601)], dtype=np.int32)
    rates = {b: scan(b, widths, setup) for b in range(1200, 3601, 2) if b % 3 != 2}
    assert len(rates) == 801
    for b in (2046, 2220, 2370, 2442, 2844):
        mixed, plain, tail = rates[b]
        assert mixed == reference(b, True) and plain == reference(b, False)
        assert abs(tail/3e9-recovery.cap(b, 5, 5, False, RATES)) < 1e-9
    return rates


def best_checks(rates, jobs, retries):
    # A smaller mixed price can only lower both charges for every fixed plain spacing.
    mixed, first = min((row[0], b) for b, row in rates.items())
    choices = []
    for b, (_, plain, tail) in rates.items():
        def micros(cost):
            return D((cost+2999)//3000)/10**6

        initial = micros(126*mixed+190*plain+2*tail)
        repeat = micros(max(mixed, tail))
        choices.append((jobs*initial+D("1.05")*retries*repeat, b, initial, repeat))
    _, last, initial, repeat = min(choices)
    assert mixed == reference(first, True) and rates[last][1] == reference(last, False)
    assert abs(rates[last][2]/3e9-recovery.cap(last, 5, 5, False, RATES)) < 1e-9
    clipped.tails(last)
    print("Mixed, plain, tail in thirds of ns", mixed, *rates[last][1:])
    print("Spacings, initial and worst check seconds", first, last, initial, repeat)
    return first, last, clipped.Checks("Five direct", initial, repeat)


def prices(rates):
    with redirect_stdout(None):
        costs = clipped.receipts()
        reference_plan = clipped.schedules(costs.fast)[-1]
    winners = set()
    for law in (clipped.Terms(), clipped.STRESS):
        jobs = clipped.terms(78, law)[0]
        retries = clipped.retry_limit(jobs)
        bounds = clipped.overload(jobs, retries, 4)
        assert max(bounds) < clipped.RISK and max(clipped.overload(jobs, retries, 3)) > clipped.RISK
        print("Jobs, cap, overloads", jobs, retries, *map(float, bounds))
        first, last, check = best_checks(rates, jobs, retries)
        winners.add((first, last))
        base = clipped.total(costs, reference_plan, law=law)
        nominal = clipped.total(costs, check, law=law)
        stressed = clipped.total(costs, check, law=law, stress=True)
        assert nominal <= base*D(".99") and stressed < base
        print("Job and retry, total, 10% stress, saved %, speedup",
              *(round(v, 8) for v in (*costs.split(check), nominal, stressed,
                                       100*(1-nominal/base), base/nominal)))
    assert len(winners) == 1
    return winners.pop()


def run():
    physical_controls()
    four_rows()
    mixed, plain = prices(grid())
    cyclic((30, 34, mixed, plain))
    stream_controls(mixed, plain)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
