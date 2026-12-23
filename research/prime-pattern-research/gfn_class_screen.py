"""Full GFN progression strikes to 40 bits and a single-class selection sensitivity."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from functools import cache
from hashlib import sha256
from math import expm1, log1p, prod
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np
from flint import fmpz

import gfn_clipped_pool as pool
import gfn_cost_order as aggregate
import gfn_doubled_order as grid
import gfn_dyadic_panel as panel
import gfn_valuation_order as order
from gfn_bases import DEBIT, FLOOR, YEAR
from gfn_dither_replay import MIN_STEPS


GOAL = float(FLOOR+2*DEBIT+grid.DEBIT)


def first_strikes(values, primes, left, right, *, disjoint=False, shift_four=False, shift_seven=False):
    """Reconcile the exact hit stream with five independently powered joins."""
    assert sum((disjoint, shift_four, shift_seven)) <= 1
    assert len(primes) == (4882 if disjoint or shift_four or shift_seven else 4858)
    shift, flags = grid.SHIFT, []
    if disjoint:
        shift, flags = 1, ["--disjoint"]
    if shift_four:
        shift, flags = 4, ["--shift-four"]
    if shift_seven:
        shift, flags = 7, ["--shift-seven"]
    return collect_strikes(values, primes, left, right, shift, *flags)


def collect_strikes(values, primes, left, right, shift, *flags, record_hits=None, timeout=25):
    """Expose sorted, unfiltered pair hits before reconciling the ascending D list."""
    assert all(fmpz(q).is_prime() for q in primes)
    source = Path(__file__).with_suffix(".cpp")
    data = " ".join(map(str, left+right+primes))
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"join"
        subprocess.run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                        "-isystem", "/opt/homebrew/include", str(source), "-o", binary],
                       check=True, timeout=20)
        start = monotonic()
        command = [binary, *flags]
        result = subprocess.run(command, input=data.encode(), stdout=subprocess.PIPE,
                                check=True, timeout=timeout)
        print("Compiled join wall seconds", round(monotonic()-start, 5))
    stream = np.frombuffer(result.stdout, dtype="<u4")
    first = np.zeros(len(values), dtype="<u4")
    x, y = np.asarray(left, dtype=values.dtype), np.asarray(right, dtype=values.dtype)
    offset = 0
    for j, q in enumerate(primes):
        end = offset+1+int(stream[offset])
        hits = stream[offset+1:end]
        assert end <= len(stream) and np.all(hits[1:] > hits[:-1])
        if j in (0, 1, 128, 1024, len(primes)-1):
            truth = grid.rectangle.join(left, right, q, shift, length=grid.L)
            # Python appends matching columns in reverse order within a row.
            assert np.array_equal(hits, np.sort(truth))
        if record_hits is not None:
            record_hits(q, hits)
        rows, cols = np.divmod(hits, len(y))
        products = x[rows]*y[cols]
        indices = np.minimum(values.searchsorted(products), len(values)-1)
        indices = indices[values[indices] == products]
        first[indices[first[indices] == 0]] = q >> 24
        offset = end
    assert offset == len(stream)
    return first, offset-len(primes)


def census(values, primes):
    """Recheck the original shift-eight list against its earlier random pilot."""
    first, pairs = first_strikes(values, primes, grid.LEFT, grid.RIGHT)
    sample = Random(20261221471).sample(range(grid.LIVE), 4096)
    assert sha256(first[sample].tobytes()).hexdigest() == (
        "fd62f067f569f28777cd62e8a9672f2d9a2c8513094a3e3faa4025d3c93cf986")
    print("Pair hits, distinct removals, first k hash", pairs,
          np.count_nonzero(first), sha256(first.tobytes()).hexdigest())
    for b in (36, 38, 40):
        keep = (first == 0) | (first >= (1 << (b-24)))
        count = int(keep.sum())
        price = prod(1-grid.L/(q-1) for q in primes if q < 1 << b)
        print("Bits, count, observed, product, simple, live hash", b, count,
              count/len(values), price, 32/b, sha256(values[keep].tobytes()).hexdigest())
    return values[first == 0]


def policy(values):
    """Exact probability with one smallest-positive-class message, via first differences."""
    counts = np.bincount(values % (1 << 18), minlength=1 << 18)
    hist = np.bincount(counts)
    sizes = np.arange(1, len(hist))
    mass = sizes*hist[1:]
    scale = grid.LIVE / len(values)
    print("Class census", len(values), len(counts)-hist[0], len(hist)-1,
          sha256(hist.astype("<u8").tobytes()).hexdigest())

    @cache
    def probability(k, t, density):
        assert 0 < t <= 1
        p0 = panel.RATE*32*scale*density
        occupied = -np.expm1(sizes*log1p(-p0))
        first = np.exp((mass.cumsum()-mass)*log1p(-p0))*-np.expm1(mass*log1p(-p0))
        assert abs(first.sum()+expm1(len(values)*log1p(-p0))) < 2e-13
        # Given an initial nonprime it survives independently with this probability.
        keep = (t-p0)/(1-p0)
        low = np.zeros(k)
        low[0] = 1.
        increments = np.empty(len(sizes))
        for i in range(len(sizes)):
            increments[i] = low.sum()
            low[1:] = low[1:]*(1-keep)+low[:-1]*keep
            low[0] *= 1-keep
        selected = np.cumsum(p0*np.exp((sizes-1)*log1p(-p0))*increments)
        return float(first @ (selected/occupied))

    return hist, probability


def crossing(score, k, start, target):
    low, high = start-1, 79
    while low+1 < high:
        mid = (low+high)//2
        if score(k, mid) >= target:
            high = mid
        else:
            low = mid
    before = score(k, low) if low >= start else 0.
    at = score(k, high)
    assert before < target <= at
    return high, round(before, 10), round(at, 10), round(target/at, 8)


def compare(values, survivors):
    primes = grid.progression_primes(2*grid.L, 1 << 44)[24:]
    assert len(primes) == 71547
    assert sha256(np.asarray(primes, dtype="<u8").tobytes()).hexdigest() == (
        "81a77c5fbdb0999daacfb3d9a1db6565a60bbd381fbe0bf21b483f1a8d55b236")
    through = {b: prod(1-grid.L/(q-1) for q in primes if q < 1 << b) for b in (40, 43, 44)}
    print("Local products", through, "target", GOAL)
    hist32, raw = policy(values)
    hist40, screened = policy(survivors)
    for k in (13, 15, 17):
        predicted = panel.forecasts(hist32, 40, quotas=(k,))[0][k][0]
        actual = screened(k, 1., 1.)
        assert abs(predicted-raw(k, .8, 1.)) < 2e-13
        check = panel.forecasts(hist40, 32, grid.LIVE/len(survivors), (k,))[0][k][0]
        assert abs(actual-check) < 2e-13
        print("At 40, k, proxy, local, actual sizes", k, predicted, raw(k, through[40], 1.), actual)
    for base, compute in ((32, raw), (40, screened)):
        for law in ("simple", "product"):
            def survival(b):
                if law == "simple":
                    return base/b
                return through[min(b, 44)]/(through[40] if base == 40 else 1.)*44/max(44, b)

            def score(k, b):
                return compute(k, survival(b), density)

            for density in (1., .99):
                for k in (13, 15):
                    gross = crossing(score, k, 43, .5)
                    net = crossing(score, k, 43, GOAL)
                    print(base, law, density, k, "gross", gross, "charged", net,
                          "at 56", round(score(k, 56), 10), round(GOAL/score(k, 56), 8))


def prices():
    with redirect_stdout(None):
        initial, retry, fixed, _, primary, _, _ = grid.prices()
    generic = (fixed-3600-100*YEAR-41*3045904)/(82+2*grid.SLOTS)
    mixed, plain = D(".005390360982187437"), D(".005554901164078655")
    boundary = 683*D(".019006243")+684*D(".004154600")
    slow = grid.PLAIN+(len(aggregate.VAL_COUNTS)-1)*grid.L
    overhead = initial-primary+318*boundary
    worst = (grid.MIXED+grid.PLAIN-slow)*mixed+slow*plain+overhead
    best = (MIN_STEPS-grid.PLAIN)*mixed+grid.PLAIN*plain+overhead
    rate = retry+D("1.05")*boundary
    print("Full fixed years, generic, worst primary, best primary, retry",
          (fixed+3600+4*generic)/YEAR, *(round(v, 8) for v in (generic, worst, best, rate)))
    for k, repeated, wide in ((13, 0, 1), (15, 1, 0), (10, 0, 2)):
        jobs = k+repeated
        cap = pool.retry_limit(jobs)
        p = 1-(-pool.ONE).exp()
        attempts = jobs*318+cap
        bad = (-pool.bernstein(jobs, cap, p)).exp()
        overload = max(pool.overload(jobs, cap, 2))+attempts*p**8
        assert max(bad, overload) < pool.RISK
        other = 10800+generic*wide
        total = other+jobs*worst+cap*rate
        next_floor = other+(jobs+1)*best+pool.retry_limit(jobs+1)*rate
        assert total <= YEAR < next_floor
        print("Jobs, repeated, generic, cap, seconds, remaining, years, next min, retry and overload",
              k, repeated, wide, cap, *(round(v, 10) for v in
              (total, YEAR-total, total/YEAR, next_floor/YEAR, bad, overload)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the sampling, arithmetic and budget checks")
    with localcontext() as context:
        context.prec = 60
        prices()
        values, primes = order.inventory()
        survivors = census(values, primes)
        compare(values, survivors)
