"""Recode long GFN power suffixes while preserving the proof's prime decisions."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from io import BytesIO
import json
from math import gcd, prod
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

from flint import fmpz
from gmpy2 import powmod

import gfn_clipped_pool as pool
import gfn_discovery as discovery
import gfn_doubled_order as grid
import gfn_long_rows as scheduler
import gfn_witness_budget as budget
from gfn_bases import YEAR
from gfn_checks import SPAN, lengths
from gfn_coded_rows import RATES
from gfn_guarantee import TRIAL, cap
from gfn_joint_rows import maximum_correction
from gfn_prepare import prefix
from gfn_stream import Interval
from mersenne_guarded_replay import RACE, digest


PERIOD = 389
DIVISOR = (1 << PERIOD)-1
BLOCK = discovery.MIXED
MASK384 = (1 << 384)-1
TAIL = cap(BLOCK, 2, 2, True, RATES)
NEW_SCREEN = D("2727.50069602")


def witness(remainder, pattern, divisor, w):
    """Return an odd multiplier coprime to w for the requested periodic suffix."""
    h = pattern*pow(remainder, -1, divisor) % divisor
    if h % 2 == 0:
        h += divisor
    for _ in range(5):
        if gcd(h, w) == 1:
            return h
        h += 2*divisor
    raise ArithmeticError("the four-prime avoidance bound failed")


def reconstruct(y, pattern, bits, modulus):
    # Binary scan of y^(2^bits-1) * 3^pattern with a single precomputed product.
    times_three = 3*y % modulus
    value = times_three if pattern >> (bits-1) else y
    for j in reversed(range(bits-1)):
        digit = times_three if pattern >> j & 1 else y
        value = value*value*digit % modulus
    return value


def small():
    total = signs = bad_correction = signs_changed = 0
    counterexample = None
    for base in range(2, 121, 2):
        if base % 3 == 0:
            continue
        for length in (2, 4, 8):
            n = base**length+1
            prime = bool(fmpz(n).is_prime())
            factors = [p**e for p, e in grid.factors(base).items()]
            for subset in range(1 << len(factors)):
                selected = [a for j, a in enumerate(factors) if subset >> j & 1]
                w = prod(selected)
                exponent = (n-1)//(2*w)
                direct = pow(3, exponent, n)
                tests = [w]+[w//a for a in selected]
                residues = [pow(direct, t, n) for t in tests]
                borrowed = pow(3, exponent-1, n)
                assert 3*borrowed % n == direct
                bad_correction += pow(borrowed, w, n) != residues[0]
                assert all(pow(3*borrowed, t, n) == z for t, z in zip(tests, residues, strict=True))
                if prime and w > 1 and counterexample is None:
                    original = grid.certificate(direct, n, selected)
                    if original and not grid.certificate(pow(direct, w, n), n, selected):
                        counterexample = base, length, w, n
                for bits, masks in ((7, (1, 42, 63, 126)), (PERIOD, (1 << 384, DIVISOR//3))):
                    divisor = (1 << bits)-1
                    rem = exponent % divisor
                    for mask in (rem, *masks):
                        h = witness(rem, mask, divisor, w)
                        assert h < 10*divisor and gcd(h, 2*w) == 1
                        a, r = divmod(h*exponent-mask, divisor)
                        assert r == 0 and 0 <= a < 10*exponent
                        y = pow(3, a, n)
                        rebuilt = reconstruct(y, mask, bits, n)
                        assert rebuilt == pow(direct, h, n)
                        actual = [pow(rebuilt, t, n) for t in tests]
                        expected = [pow(3, h*exponent*t, n) for t in tests]
                        assert actual == expected
                        if prime or residues[0] == n-1:
                            assert [z == n-1 for z in actual] == [z == n-1 for z in residues]
                        signs_changed += (actual[0] == n-1) != (residues[0] == n-1)
                        total += 1
                        signs += len(tests)
    assert bad_correction and counterexample
    print("Small schedules, terminal powers, uncorrected differences, composite sign changes, bad h",
          total, signs, bad_correction, signs_changed, counterexample)
    # A separately selected seven-bit mask can turn a failed sign into an inconclusive.
    n = 46**2+1
    assert n == 29*73 and witness(46, 77, 127, 23) == 21
    y = pow(3, (21*46-77)//127, n)
    rebuilt = reconstruct(y, 77, 7, n)
    assert pow(3, 46*23, n) == 1907 and pow(rebuilt, 23, n) == n-1
    assert rebuilt == n-1 and not grid.certificate(rebuilt, n, [23])


def exponent_mod(base, w, mod):
    return pow(base, grid.L, 2*w*mod)//(2*w)


def periodic_low(pattern, bits):
    periods = (bits+PERIOD-1)//PERIOD
    copies = ((1 << (PERIOD*periods))-1)//DIVISOR
    return pattern*copies % (1 << bits)


def physical(patterns):
    axes = grid.LEFT+grid.RIGHT
    for p in range(384, PERIOD+1):
        d = (1 << p)-1
        first = next(((x, gcd(x, d)) for x in axes if gcd(x, d) > 1), None)
        assert (first is None) == (p == PERIOD)
        print("Period, first obstruction", p, first)
    count = 0
    maximum = 0
    for x, y in ((62750, 52121), (67795, 50731), (65630, 50003), (68299, 51617)):
        assert x in grid.LEFT and y in grid.RIGHT and grid.LOW <= x*y <= grid.HIGH
        base = x*y << grid.SHIFT
        w = prod(grid.component(r, 36) for r in grid.factors(x))
        rem = exponent_mod(base, w, DIVISOR)
        trailing = (base & -base).bit_length()-1
        zeros = trailing*grid.L-1
        assert gcd(rem, DIVISOR) == 1 and zeros >= 3*PERIOD+137
        for pattern in [rem, *(pad << 384 | b for b in patterns for pad in range(32))]:
            h = witness(rem, pattern, DIVISOR, w)
            assert (h*rem-pattern) % DIVISOR == 0 and gcd(h, 2*w) == 1
            assert 0 < h < 10*DIVISOR and 0 < pattern < DIVISOR
            if pattern == rem:
                assert h == 1
            maximum = max(maximum, h.bit_length())
            bits = 3*PERIOD+137
            modulus = DIVISOR << bits
            a = ((h*exponent_mod(base, w, modulus)-pattern) % modulus)//DIVISOR
            assert a == periodic_low(pattern, bits)
            for q in (1_000_000_007, 1_000_000_403):
                assert fmpz(q).is_prime()
                modulus = (q-1)*DIVISOR
                a = ((h*exponent_mod(base, w, modulus)-pattern) % modulus)//DIVISOR
                z = reconstruct(pow(3, a, q), pattern, PERIOD, q)
                assert z == pow(3, h*exponent_mod(base, w, q-1), q)
            count += 1
    print("Physical schedules, maximum h bits, mask weights", count, maximum,
          [p.bit_count() for p in patterns])

def row_checks(patterns):
    low = 332_192_805-155-PERIOD
    high = grid.MIXED+grid.PLAIN+4
    assert 316*SPAN+BLOCK < low <= high < 318*SPAN
    # Exercise both single and split tails and the two extremes of the first chunk.
    sizes = {SPAN, BLOCK+1, 2*BLOCK, *(lengths(low, BLOCK)), *(lengths(high, BLOCK))}
    for delta in (1, BLOCK):
        sizes.update(lengths(317*SPAN+delta, BLOCK))
    data = BytesIO()
    expected = []
    max_bits = [0, 0]
    for size in sorted(sizes):
        span = Interval(0, size, BLOCK, 2)
        n = span.interiors
        masks = [[(1 << span.first)-1]+[(1 << BLOCK)-1]*n]
        for pattern in patterns:
            stream = periodic_low(pattern, size).to_bytes((size+7)//8, "big")
            pos = (-size) % 8
            chunks = [scheduler.stream.read_bytes(stream, pos, span.first)]
            pos += span.first
            chunks.extend(scheduler.stream.read_bytes(stream, pos+j*BLOCK, BLOCK) for j in range(n))
            masks.append(chunks)
        for index, chunks in enumerate(masks):
            data.write(scheduler.encode(span, chunks))
            for k in (0, 1):
                correction = sum(c << (k*(n-i)) for i, c in enumerate(chunks))
                upper = maximum_correction(BLOCK, k, span.first, n)
                assert correction <= upper and (index != 0 or correction == upper)
                max_bits[k] = max(max_bits[k], correction.bit_length())
                expected.append((span, k, correction, chunks))
    tests = 0
    with TemporaryDirectory() as folder:
        binary = scheduler.build(Path(folder))
        for (span, k, correction, chunks), row in zip(expected, scheduler.evaluate(binary, data.getvalue()),
                                                      strict=True):
            scheduler.verify(span, k, row, correction)
            a, b, c = row[1]
            for modulus, seed in ((1009, 5), (35, 5)):
                state, acc = seed, 1
                for j, chunk in enumerate(chunks):
                    width = BLOCK if j else span.first
                    state = int(powmod(state, 1 << width, modulus)*powmod(3, chunk, modulus) % modulus)
                    if j < span.interiors:
                        acc = pow(acc, 1 << k, modulus)*state % modulus
                assert state == pow(acc, a, modulus)*pow(seed, b, modulus)*pow(3, c, modulus) % modulus
                tests += 1
    print("Intervals, rows, scalar checks, maximum correction bits", sorted(sizes), len(expected),
          tests, max_bits)
    assert max(max_bits) < 36*64


def archive():
    path = RACE/"cuda-gfn-product"/TRIAL/"report.json"
    assert digest(path) == "c35f40ec37d6c19c57b33d8c095963a2bd653d7ef35508941ab691410b25d615"
    raw = json.loads(path.read_bytes())["trial"]
    with redirect_stdout(None):
        pool.recovery.measurements(raw)
    for col in (2, 3):
        mixed, plain = ([D(row.split()[col]) for row in raw.splitlines() if row.startswith(label)]
                        for label in ("MIXED ", "PLAIN "))
        diffs = [p-m for p, m in zip(plain, mixed, strict=True)]
        print("Alternating column, means, P-M, M-first mean, P-first mean, P/M change %",
              col, mean(mixed), mean(plain), diffs, mean(diffs[::2]), mean(diffs[1::2]),
              round(100*(mean(plain)/mean(mixed)-1), 6))
    patterns = []
    for trial, run, sha in budget.RUNS:
        path = RACE/("cuda-"+trial.name)/run/"report.json"
        assert digest(path) == sha
        odd = trial.identity["odd"]
        patterns.append(prefix(odd) & MASK384)
        phases = budget.measurements(json.loads(path.read_bytes())["trial"], odd)
        m, p = (row[1] for row in phases)
        ratios = [mean(p)/mean(m), mean(m[3:])/mean(m[:3]), mean(p[3:])/mean(p[:3]), p[0]/m[-1]]
        print("Ordered odd, P/M, M late/early, P late/early, transition, changes %",
              odd, *(round(100*(v-1), 6) for v in ratios))
    return patterns


def prices():
    with redirect_stdout(None):
        initial, retry, fixed, _, _, difference, _ = grid.prices()
        mixed, plain = budget.two_term_rates()
    regular = discovery.interval(BLOCK, True)[0]
    assert regular < TAIL
    full_checks = pool.upward(316*regular+2*TAIL)
    old_checks = pool.envelope("Old", (regular, discovery.interval(discovery.PLAIN, False)[0],
                               cap(discovery.PLAIN, 2, 2, False, RATES)), 254)
    print("Rates ms, full check, mixed cap, old checks, new checks", mixed*1000, plain*1000,
          regular, TAIL, old_checks, full_checks)
    for jobs, retries, previous in ((1_660_976, 3_304_545, "110691.44553102"),
                                    (1_678_004, 3_338_383, "111795.63853347")):
        extra_zeros = grid.L*(3*jobs+2_557_519)
        trailing = jobs*grid.PLAIN+extra_zeros
        base = (jobs*initial+retries*retry+fixed+extra_zeros*difference)/YEAR
        base += NEW_SCREEN
        assert abs(base-D(previous)) < D("1e-7")
        gross = trailing*difference/YEAR
        for mode, extra, terminal_counts in (("borrow", 0, (0, 1)), ("period", 4, (388, 389))):
            square, product = (D(str(t))/1000 for t in RATES[:2])
            terminal = pool.upward(terminal_counts[0]*square+terminal_counts[1]*product)
            # Replay the original H and raise to h in the forced-period arm.
            generic = 393*(square+product) if extra else D(0)
            check_cost = jobs*(full_checks-old_checks.initial+extra*plain)
            retry_cost = D("1.05")*retries*(pool.upward(TAIL)-old_checks.repeat)
            terminal_cost = 3*terminal*(jobs+D("1.05")*retries)
            repeat_cost = 3*D("1.10")*(82+2*grid.SLOTS)*generic
            debit = (check_cost+retry_cost+terminal_cost+repeat_cost)/YEAR
            net = gross-debit
            critical = plain-debit*YEAR/trailing
            print("Jobs, mode, trailing, gross, checks, retries, terminal, generic, total debit, "
                  "net, new price, %, speedup, break-even ms, 60s sensitivity",
                  jobs, mode, trailing, *(round(v, 8) for v in
                  (gross, check_cost/YEAR, retry_cost/YEAR, terminal_cost/YEAR, repeat_cost/YEAR,
                   debit, net, base-net, 100*net/base, base/(base-net), 1000*critical,
                   net-D(60)*(jobs+retries)/YEAR)))
            assert net > 500


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        archived = archive()
        small()
        physical(archived)
        row_checks(archived)
        prices()
