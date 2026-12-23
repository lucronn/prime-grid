"""Second period census, native quartic widths and paired scan timings."""

from collections import defaultdict
from decimal import Decimal as D, ROUND_CEILING, localcontext
from itertools import accumulate, product
from json import loads
from math import prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run

from flint import fmpz

from prime_norm_window_wheel_quarticdense import CACHE, LENGTH, VALUES, fifo, m, prices, q, reverse


ENDS = [2, 5, 12, 28, 44, 60, 76, 92, 108, 124]
QUOTAS = [44966, 112186, 266572, 607654, 932133, 1242145, 1539667, 1820056, 2079958, 2320581]
BATCHES = [(end, min(2291121, quota), quota) for end, quota in zip(ENDS, QUOTAS)]
PROGRAM = Path("/tmp")/Path(__file__).stem
SMALL = [131213, 131221]
RADIUS = 239


def native_taps(v, t):
    # Walk from X^-2 through X^5 by multiplication in the quotient ring.
    c = (1, 0, 0, 0)
    for _ in range(2):
        a, b, d, e = c
        c = b, d-v*a, e-t*a, -a
    columns = []
    for _ in range(8):
        columns.append(c)
        a, b, d, e = c
        c = -e, a, b-v*e, d-t*e
    return list(zip(*columns))


def row_limit(taps):
    squared = direction = sign = 0
    for carry in range(2):
        matrix = [taps[j+carry:j+carry+4] for j in range(4)]
        squared = max(squared, sum(x*x for row in matrix for x in row))
        for vertex in product((-1, 1), repeat=4):
            image = [sum(a*b for a, b in zip(row, vertex)) for row in matrix]
            sign = max(sign, sum(map(abs, image)))
            direction = max(direction, sum(x*x for x in image))
    n = D(3 << 19)
    uncertainty = D(1)/128
    incoming = D(2)**-52
    half = 16*80*(1+uncertainty**2)/(3*n)
    bias = 4*uncertainty**2+16/n+4*(2*incoming+incoming**2)+half
    variance = 360*(squared+8*uncertainty**2*direction)/n
    return sign*bias+((sign*half)**2+variance).sqrt()


def widths(catalog=None):
    output = {}
    n = 3 << 19
    if catalog is None:
        catalog = q.split_catalog(27, VALUES)
    for v, fields in catalog.items():
        assert len(fields) == 2
        capacity = prod(p for p, *_ in fields)
        loads = [max(map(row_limit, native_taps(v, t))) for t in (-1, 1)]
        assert loads[0] == loads[1]
        ceiling = int((capacity/loads[0]).to_integral_value(rounding=ROUND_CEILING))-1
        d = (ceiling//n).bit_length()
        z = (ceiling >> (d-1))-n
        assert 0 <= z < n
        last = (n*d+z)//2
        for a in (last, last+1):
            exponent, tail = divmod(2*a, n)
            ratio = ((n+tail) << (exponent-1))*loads[0]/capacity
            assert abs(ratio-1) > D("1e-35") and (ratio < 1) == (a == last)
        if last >= q.START:
            output[v] = min(LENGTH, last-q.START+1)
    assert set(output) == {v for v in VALUES if abs(v) <= RADIUS}
    assert len(output) == 159 and sum(output.values()) == 109970845
    return output


def controls(rows, *, executable=None, inject=None):
    blocks = {}
    targets = rows if inject is None else inject
    for a in (14, 13, 12, 11):
        x = 1 << a
        for v in targets:
            if abs(v) <= 63:
                continue
            t = q.high_sign(v, a%2)
            p = x**4+t*x**3+v*x*x+1
            if not fmpz(p).is_prime():
                continue
            for lane in range(a%2, 16, 2):
                blocks.setdefault((lane, t), (p, p-1+a-lane, v))
    assert len(blocks) == 32
    data = "".join(f"{p} {a}\n" for p, a, v in blocks.values())
    output = run([executable or str(PROGRAM)+"-block"], input=data, capture_output=True, text=True,
                 timeout=5, check=True).stdout
    for ((lane, t), (p, first, v)), line in zip(blocks.items(), output.splitlines(), strict=True):
        field, _, _, _, _, _, _, count, *codes = map(int, line.split())
        assert field == p and count == len(codes) and ((lane << 9)+v+RADIUS) in codes
        expected = []
        for j in range(16):
            x = pow(2, first+j, p)
            for w in rows:
                if (x**4+q.high_sign(w, j%2)*x**3+w*x*x+1)%p == 0:
                    expected.append((j << 9)+w+RADIUS)
        assert sorted(codes) == sorted(expected)
    print("high lane-sign controls, smallest prime", len(blocks), min(p for p, a, v in blocks.values()))


def samples():
    primes = SMALL.copy()
    for p in primes:
        assert fmpz(p).is_prime()
        assert all(pow(2, (p-1)//d, p) != 1 for d in set(m.factors(p-1)))
    rng = Random(20261220375)
    for bits in (56, 57, 58):
        remaining = 8
        while remaining:
            p = rng.randrange((1 << (bits-1))+1, 1 << bits, 2)
            if p not in primes and fmpz(p).is_prime():
                primes.append(p)
                remaining -= 1
    return primes


def small_truth(rows, p):
    total = clipped = 0
    end = ENDS[-1]*q.BIN
    for j in range(p-1):
        y = pow(-2, q.START+j, p)
        center = -y*y-pow(y, -2, p)
        for sign in (-1, 1):
            v = (center-sign*y+RADIUS)%p-RADIUS
            if v in rows and (v+sign)%3 == 0:
                total += len(range(j, end, p-1))
                clipped += len(range(j, min(end, rows[v]), p-1))
    return total, clipped


def census(rows):
    lines = [f"{v} {length}" for v, length in rows.items()]
    lines += [" ".join(map(str, ENDS))]+list(map(str, samples()))
    output = run([str(PROGRAM)], input="\n".join(lines)+"\n", capture_output=True,
                 text=True, timeout=30, check=True).stdout
    stages = [[0, 0] for _ in range(len(ENDS)+1)]
    timings = defaultdict(list)
    bins = []
    for line in output.splitlines():
        tag, *values = line.split()
        data = list(map(int, values))
        if tag == "stats":
            print("period sites, padding, checks, contacts", data)
        elif tag == "bins":
            bins = data
        elif tag == "cell":
            v, release, parity, n, a, b, both = data
            assert 0 <= both <= min(a, b) <= max(a, b) <= n and n+both >= a+b
            stages[release][0] += n
            stages[release][1] += both
        else:
            assert tag == "time"
            p, trial, total, kept, scalar, whole, *split, clipped = data
            assert len(split) == len(ENDS)
            if p in SMALL:
                assert small_truth(rows, p) == (total, clipped)
                print("small p, total, clipped", p, total, clipped)
            else:
                timings[p.bit_length()].append((scalar, whole, split, total, clipped))
    control = next(counts for mode, k, raw, counts in loads(CACHE.read_text())
                   if mode == "native" and k == 6)
    assert bins == control and len(bins) == 256 and sum(bins) == 15993105
    through17, through18 = [list(accumulate(column)) for column in zip(*stages)]
    assert [sum(bins[:j]) for j in ENDS+[len(bins)]] == through17
    ratios = [b*18/(17*a) for a, b in zip(through17[:-1], through18[:-1])]
    print("TF17, TF18 at last release, full", through17[-2:], through18[-2:])
    print("prefix TF18 / nominal, min, max, <.90", min(ratios), max(ratios),
          sum(x < .9 for x in ratios))
    for depth, values in ((17, through17), (18, through18)):
        prefix = [0]*len(bins)
        for end, count in zip(ENDS, values):
            prefix[end-1] = count
        score = fifo.probability(prefix, BATCHES, 57, D(".9")*depth/17)[0]
        print("model conditioning on", depth, "score", score)
    return timings


def check_prices(timings):
    sizes = [(end-prev)*q.BIN for prev, end in zip([0]+ENDS, ENDS)]
    charges = prices(("native", 6), 109970845, 25)
    for bits in (56, 57, 58):
        records = timings[bits]
        assert len(records) == 24
        scalar, whole, split, hits, clipped = zip(*records)
        ratios = [[time/(10000+.8*size) for time, size in zip(row, sizes)] for row in split]
        medians = list(map(median, zip(*ratios)))
        phased = [sum(row)/sum(sizes) for row in split]
        print(bits, "hits, clipped, scalar, whole, split ns medians, worst split",
              sum(hits), sum(clipped), median(scalar)/sum(sizes), median(whole)/sum(sizes),
              median(phased), max(phased))
        print("max median, median overruns, raw overruns, worst individual", max(medians),
              sum(x > 1 for x in medians), sum(x > 1 for row in ratios for x in row),
              max(map(max, ratios)))
        if bits == 57:
            for ns in (.8, median(phased), max(phased), median(scalar)/sum(sizes)):
                elapsed, cpu, gpu, fixed, extra, _ = reverse(BATCHES, 57, ns, charges)
                print("ns, years, cpu, idle, spare us", ns, round(elapsed, 5),
                      round(cpu, 5), round(elapsed-gpu-fixed, 5), round(extra, 5))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        panel = widths()
        controls(panel)
        check_prices(census(panel))
