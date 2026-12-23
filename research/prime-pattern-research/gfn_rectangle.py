"""Full 32-bit rectangular GFN census, small-band sample and conditional pricing."""

from collections import Counter, defaultdict
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import product
import json
from math import gcd, log, prod, sqrt
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as mp
import numpy as np
from flint import fmpz

import gfn_guarantee as recovery
import gfn_witness_budget as budget
from gfn_bases import DEBIT, FLOOR, L, YEAR, archived_rates
from gfn_joint_quota import BAND, Terms, verify_calibration
from structure import primes_through, progression_primes


SHIFT = 44
HEIGHT = 333_192_839
LIVE = 6_664_809
SIDE = 2766
REFERENCE = D("134637.07")
POOLED = D("129761.73")


def width(d, radix, shift=SHIFT):
    def endpoint(mode):
        with mp.context(precision=128, round=mode):
            value = mp.log10(d << shift) if radix == 10 else mp.log2(d << shift)
            return int(mp.floor(L*value))+1

    result = endpoint(mp.RoundDown)
    assert result == endpoint(mp.RoundUp)
    return result


def axes():
    left = [p for p in primes_through(444557) if p >= 409237]
    right = [y for y in range(96509, 104804) if gcd(y, 6) == 1]
    assert len(left) == len(right) == SIDE
    assert left[0] > right[-1] and all(fmpz(x).is_prime() for x in left)
    for d in (left[0]*right[0], left[-1]*right[-1]):
        assert (77137917 << 53) <= d << SHIFT <= (90999999 << 53)
        assert d < 1 << SHIFT and gcd(d, 6) == 1
        bits, digits = width(d, 2), width(d, 10)
        assert digits >= 100_000_000 and bits <= HEIGHT
        print("D, B, bits, digits, mixed, plain", d, d << SHIFT, bits, digits,
              bits-SHIFT*L-1, SHIFT*L-1)
    return left, right


def small():
    positives = total = 0
    for x, y, level in product((31, 37, 41, 43, 47), (5, 7, 11, 13, 17, 19, 23), (2, 3, 4)):
        b = x*y << 11
        n = b**(1 << level)+1
        assert x*y < 1 << 11 and n % 12 == 5
        accepted = pow(3, (n-1)//2, n) == n-1
        assert accepted == bool(fmpz(n).is_prime())
        positives += accepted
        total += 1
    print("Proth controls, positives", total, positives)
    # A pair of products in the same row has a uniform ratio for a
    # primitive exponent difference, and a uniform square ratio at gcd 2.
    for q, length in ((17, 4), (41, 4), (97, 8)):
        for degree in (1, 2):
            joint = sum(pow(a, length, q) == q-1 and pow(a*b**degree, length, q) == q-1
                        for a in range(1, q) for b in range(1, q))
            assert joint == degree*length**2


def square_classes(right):
    counts = Counter()
    for y in right:
        c = y
        for p in range(5, 324, 2):
            while c % (p*p) == 0:
                c //= p*p
        counts[c] += 1
    assert max(counts.values()) <= 5
    print("Squarefree kernel sizes, ordered pairs per row", Counter(counts.values()),
          sum(n*(n-1) for n in counts.values()))


def join(left, right, q, shift=SHIFT, *, length=L):
    """Match left and negative inverse right powers with one batch inversion."""
    powers = [pow(y, length, q) for y in right]
    prefix = [1]
    for value in powers:
        prefix.append(prefix[-1]*value % q)
    reciprocal = pow(prefix[-1], -1, q)
    bucket = defaultdict(list)
    for i in range(len(right)-1, -1, -1):
        key = -reciprocal*prefix[i] % q
        bucket[key].append(i)
        reciprocal = reciprocal*powers[i] % q
    assert reciprocal == 1
    hits = []
    for row, x in enumerate(left):
        key = pow(x << shift, length, q)
        hits.extend(row*len(right)+i for i in bucket.get(key, ()))
    return np.array(hits, dtype=np.int64)


def direct(ds, q, shift=SHIFT):
    values = ((ds % q)*np.uint64((1 << shift) % q)) % q
    for _ in range(22):
        values = values*values % q
    return values == q-1


def census(left, right, qs):
    assert len(qs) == 44 and qs[-1] < 1 << 32 and qs[0] > left[-1]
    start = process_time()
    control = np.multiply.outer(np.array(left[:128], dtype=np.uint64),
                                np.array(right[:128], dtype=np.uint64)).ravel()
    exact = [np.flatnonzero(direct(control, q)) for q in qs]
    direct_time = process_time()-start
    start = process_time()
    shared = [join(left[:128], right[:128], q) for q in qs]
    join_time = process_time()-start
    assert all(np.array_equal(a, np.sort(b)) for a, b in zip(exact, shared, strict=True))
    print("Direct subrectangle, joined seconds, hits", direct_time, join_time, sum(map(len, exact)))
    xs, ys = np.array(left, dtype=np.uint64), np.array(right, dtype=np.uint64)
    first = np.zeros(SIDE**2, dtype="<u4")
    counts = np.zeros(len(first), dtype=np.uint8)
    elapsed = 0.
    for q in qs:
        start = process_time()
        index = join(left, right, q)
        elapsed += process_time()-start
        assert np.unique(index).size == len(index)
        assert direct(xs[index//SIDE]*ys[index % SIDE], q).all()
        first[index[first[index] == 0]] = (q-1) >> 23
        counts[index] += 1
    print("All joins CPU, total hits, histogram", elapsed, int(counts.sum()), np.bincount(counts))
    checksum = sha256(first.tobytes()).hexdigest()
    print("First strike SHA256", checksum)
    assert checksum == "157708795c2725d0281ef91d3548f60590ab92068a1e5e4ea38527b26fbb4327"
    assert np.count_nonzero(first == 0) == LIVE >= 6_000_000
    mask = first.reshape(SIDE, SIDE) == 0
    print("Live per x and y", [(a.min().item(), a.max().item()) for a in (mask.sum(1), mask.sum(0))])
    sample = Random(20261221455).sample(range(LIVE), 4096)
    indices = np.flatnonzero(first == 0)[sample]
    return xs[indices//SIDE]*ys[indices % SIDE]


def pilot(ds, qs, shift=SHIFT):
    length = 2*L if shift == 8 else L
    progression = 2*length
    source = Path(__file__).with_suffix(".cpp").resolve()
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"sample"
        subprocess.run(["clang++", "-std=c++17", "-O3", f"-DGFN_SHIFT={shift}", "-isystem", "/opt/homebrew/include",
                        str(source), "-o", binary], check=True, timeout=25)
        data = " ".join(map(str, [len(ds), *ds, *qs]))
        result = subprocess.run([binary], input=data.encode(), stdout=subprocess.PIPE, check=True, timeout=30)
    marks = np.frombuffer(result.stdout, dtype="<u4")
    assert len(marks) == len(ds)
    eligible = set(qs)
    for i, (d, k) in enumerate(zip(ds, marks, strict=True)):
        if k:
            q = 1+int(k)*progression
            assert q in eligible and pow(int(d) << shift, length, q) == q-1
        if i < 16:
            assert next((q//progression for q in qs if pow(int(d) << shift, length, q) == q-1), 0) == k
    print("Sample and strikes SHA256", sha256(ds.astype("<u8").tobytes()).hexdigest(),
          sha256(marks.tobytes()).hexdigest())
    for depth in (36, 40):
        actual = np.count_nonzero((marks == 0) | (marks >= (1 << depth)//progression))
        local = prod(1-length/(q-1) for q in qs if q < 1 << depth)
        radius = sqrt(log(80)/(2*len(marks)))
        ratio = actual/len(marks)
        print("Pilot depth, count, observed, local, nominal, limits",
              depth, actual, ratio, local, 32/depth, ratio-radius, ratio+radius)
        assert ratio >= .90*32/depth
    return marks


def physical():
    small()
    left, right = axes()
    square_classes(right)
    qs = progression_primes(2*L, 1 << 40)
    assert len(qs) == 9748 and all(fmpz(q).is_prime() for q in qs)
    ds = census(left, right, qs[:44])
    pilot(ds, qs[44:])


def prices(shift=SHIFT):
    verify_calibration()
    with redirect_stdout(None):
        fast = budget.OLD-budget.premium()
    path = budget.RACE/"cuda-gfn-product"/recovery.TRIAL/"report.json"
    assert budget.digest(path) == "c35f40ec37d6c19c57b33d8c095963a2bd653d7ef35508941ab691410b25d615"
    with redirect_stdout(None):
        rates = recovery.measurements(json.loads(path.read_bytes())["trial"])[2:]
    square, multiply, widen, compare = (D(str(rate)) for rate in rates)
    span, block = recovery.SPAN, 3276
    mixed = HEIGHT-shift*L-1
    full = (mixed+span-1)//span
    assert 316*span+block < 332_192_805 <= HEIGHT-2 < 318*span
    assert full == {44: 142, 48: 126}[shift]

    def interval(active):
        s, m, _ = recovery.span_cost(span, active, block, 9, 5)
        return 10+(s*square+m*multiply+((span-1)//block+2)*widen+10*compare)/1000

    # Outward microsecond allowance on the binary64 interval ceilings.
    def cap(active):
        return D(str(recovery.cap(block, 9, 5, active, tuple(map(float, rates)))))+D(".000001")

    checks = full*interval(True)+(316-full)*interval(False)+2*cap(False)
    main = (fast-4625)/D("1.1")
    retry = span*max(archived_rates()["paired"])*D("1.05")+cap(True)+4625
    slack = main/10-checks
    assert 1_500_000*slack >= 3_848_014*retry
    assert (HEIGHT-2)*square/1000 < 32*86400
    generic = D("1.10")*((HEIGHT-2)*square+mixed*multiply)/1000+4624
    fixed = 3600+100*YEAR+41*3_045_904+82*generic
    print("Fast, mixed, checks, slack, retry, generic, fixed years",
          fast, mixed, checks, slack, retry, generic, fixed/YEAR)
    return fast, fixed


def quota(bits, law, live=LIVE, *, extra_debit=0):
    mean = D(str(law.supply))*live*32/bits
    probability = D("1.781072417990198")*D(str(law.rate))*bits/HEIGHT
    assert -mean*(1-probability).ln() < D("1.2")

    def score(n):
        gap = mean-n
        loss = ((gap*gap+law.spread*mean).sqrt()-gap)/2
        return (1-(1-probability)**n)*(1-loss/n)-law.debits*DEBIT-extra_debit

    lower, upper = 1, int(mean)
    assert score(upper) >= FLOOR
    while lower < upper:
        n = (lower+upper)//2
        if score(n) >= FLOOR:
            upper = n
        else:
            lower = n+1
    assert score(upper-1) < FLOOR <= score(upper)
    assert 1_500_000 <= upper <= 1_914_013
    return upper, score(upper-1), score(upper)


def pricing():
    fast, fixed = prices()
    unit = D(str(BAND))/(1 << 38)
    for law in (Terms(), Terms(debits=1), Terms(2, .80, 1.10, 200, .99)):
        print("Terms", law)
        quotas = {b:quota(b, law) for b in range(70, 83)}

        def cost(bits, factor, percent, inputs=2*SIDE):
            jobs = quotas[bits][0]
            screening = inputs*factor*unit*((1 << (bits-23))-512)
            primary = fast*jobs*(100+percent)/100
            return (screening+primary+fixed)/YEAR

        for percent in (0, 2, 5):
            for factor in (1, 4, 16, 64):
                years, b = min((cost(b, factor, percent), b) for b in quotas)
                n = quotas[b][0]
                print("Percent, multiplier, depth, jobs, years",
                      percent, factor, b, n, round(years, 3))
                if (percent, factor) != (2, 4):
                    continue
                positions = 2*SIDE*((1 << (b-23))-512)
                baseline = cost(b, 0, percent)
                print("Caps, screening, primary and direct years", quotas[b][1:],
                      years-baseline, baseline-fixed/YEAR, cost(b, 1, percent, LIVE))
                print("Best same-depth-grid direct at 1x",
                      min((cost(d, 1, percent, LIVE), d) for d in quotas))
                for reference in (REFERENCE, POOLED):
                    target = D(".95")*reference
                    rate = (target-baseline)*YEAR/positions
                    limit = ((target-years)*YEAR/(n*fast)+D(".02"))*100
                    print("Reference, savings %, ratio, 5% max ns, max units, premium %",
                          *(round(x, 9) for x in (reference, 100*(1-years/reference), reference/years,
                                                  rate*10**9, rate/unit, limit)))


if __name__ == "__main__":
    physical()
    with localcontext() as ctx:
        ctx.prec = 55
        pricing()
