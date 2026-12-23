"""Even and odd multiplier cohorts with a single native quartic sieve."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import product
from json import loads
from math import prod
from pathlib import Path
from random import Random
from statistics import mean, median
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz, fmpz_poly

import prime_norm_window_wheel_quarticdevicecost as device
import prime_norm_window_wheel_quarticnegfields as fields
import prime_norm_window_wheel_quarticrecheck as reference
from prime_norm_window_wheel_quarticrampcheck import draw, score
from prime_norm_window_wheel_quartictriple import ROWS, END
from prime_norm_window_wheel_quarticwide import LENGTH, bounds_for, m, q
from prime_norm_window_wheel_signedfold import divide


EVEN = tuple(v for v in range(-238, 239, 2) if abs(v) > 2 and v%3)
OUTER = "dceea17b61974a57baa7693ec412bba1"
SEED = 20261220391
PREFIX = "prime_norm_window_wheel_quartic"


def algebra():
    # Exact inequalities for a hypothetical p-th root in the quartic field.
    assert 4**14*241 < 7**14 and 4**14*241**3 < 15**14
    assert 2**17*241 < 3**17 and 20**34 > 241*17**34
    assert (20**4-17**4)**2*(20**4+17**4) < 20**6*17**6
    assert 4**4-2*4**2*3**2-4*3**3+3**4 < 0
    assert 241**2 > 238*241+16+1
    assert len(EVEN) == 158 and set(EVEN).isdisjoint(ROWS)
    y = fmpz_poly([0, 1])
    for v in (-2, 2):
        f = y**8-y**6+v*y**4+1
        assert f == (y**4+y**3+v//2)*(y**4-y**3+v//2)
    stats = Counter()
    seen = set()
    for v, a in product(EVEN, range(9, 15)):
        x = 2**a
        t = q.high_sign(v, a%2)
        n = x**4+t*x**3+v*x*x+1
        assert n%24 == 17 and n not in seen
        seen.add(n)
        assert (n-1)&(1-n) == x*x*(v & -v)
        prime = bool(fmpz(n).is_prime())
        for b in (3, 6):
            z = b
            for j in range(4*a-2, -1, -1):
                z = z*z%n
                bit = j-(2*a-1)
                if bit == a:
                    z = z*b%n if t == 1 else divide(z, b, n)%n
                if bit >= 0 and (abs(v) >> bit)&1:
                    z = z*b%n if v > 0 else divide(z, b, n)%n
            assert z == pow(b, (n-1)//2, n)
            assert (z == n-1) == prime
        stats["primes" if prime else "composites"] += 1
    print("two signed Euler endpoints", dict(stats))


def compile_binary(folder, name, *options, cpp=False):
    source = Path(__file__).with_name(PREFIX+name+(".cpp" if cpp else ".c"))
    program = folder/name
    compiler = ["c++", "-std=c++17"] if cpp else ["cc", "-std=c11"]
    run([*compiler, "-Wall", "-Wextra", "-Werror", "-O3", *options,
         source, "-o", program], check=True)
    return program


def read_output(executable, lines):
    output = run([executable], input="\n".join(lines)+"\n", text=True,
                 stdout=-1, timeout=40, check=True)
    return output.stdout.splitlines()


def carries(folder):
    rng = Random(SEED)
    lines, checks = [], []
    wrong = 0
    for v, t, n, a in product((*EVEN, -239, -5, 1, 239), (-1, 1), (4, 5), (27, 28)):
        scale = rng.choice((1, 3, 6))
        top = rng.randint(-2, 2)
        offsets = [(i*a+n-1)//n for i in range(8*n)]
        digits = [rng.randint(-32, 31) for _ in range(4*n)]
        raw = q.old.raw(digits, offsets)
        rows = [q.row(w, t, v) for w in q.IDENTITY]
        values = [q.dot(r, raw[i::n]) for r in rows for i in range(n)]
        if not v%2:
            old = [q.row(w, t, 1) for w in q.IDENTITY]
            wrong += sum((q.dot(r, raw[i::n])-values[j*n+i])%2
                         for j, r in enumerate(old) for i in range(n))
        assert max(map(abs, values)) < 65537*65539
        residues = [z%p for p in (65537, 65539) for z in values]
        lines.append(" ".join(map(str, (n, a, t, v, scale, top, *digits, *residues))))
        x = 2**a
        before = sum(d << e for d, e in zip(digits, offsets))+top*x**4
        checks.append((x, x**4+t*x**3+v*x*x+1, scale*before**2, offsets[:4*n]))
    executable = compile_binary(folder, "even", cpp=True)
    for line, (x, modulus, target, offsets) in zip(read_output(executable, lines), checks, strict=True):
        top, *digits = map(int, line.split())
        value = sum(d << e for d, e in zip(digits, offsets, strict=True))+top*x**4
        assert (value*x*x-target)%modulus == 0
    assert wrong
    print("C++ carry replays, wrong bits with odd rule", len(checks), wrong)


def physical_rows():
    rng = Random(SEED)
    order = fields.JOINT_ORDER
    catalog = fields.catalog(order, EVEN)
    generators = {}
    rows = {}
    stats = Counter()
    maximum = D(0)
    for v in EVEN:
        cap = min(prod(p for p, _ in catalog[v, t]) for t in (-1, 1))
        bounds = bounds_for(v, q.IDENTITY)
        replay = max(r[0] for r in bounds)*m.cycle(m.WIDE, 2*END)
        maximum = max(maximum, D(replay)/cap)
        assert replay < cap
        # Invert the height cycle and check both sides with rational inequalities.
        coeff = max(map(reference.row_limit, reference.native_taps(v, 1)))
        limit = int((cap/coeff).to_integral_value(rounding="ROUND_CEILING"))-1
        d = (limit//m.SHORT).bit_length()
        last = (d*m.SHORT+(limit >> (d-1))-m.SHORT)//2
        assert m.range_test(cap, last, bounds, 6) < 1
        assert m.range_test(cap, last+1, bounds, 6) >= 1
        rows[v] = min(LENGTH, last-q.START+1)
        assert rows[v] > 1
        for t in (-1, 1):
            assert reference.native_taps(v, t) == [q.row(w, t, v) for w in q.IDENTITY]
            first, final = fields.endpoints(v, t, rows[v])
            for sign, n in ((0, m.SHORT), (1, m.WIDE)):
                pair = []
                for p, roots in catalog[v, t if sign else -t]:
                    if p not in generators:
                        generators[p] = q.exact_root(p, order, (2, 3))
                    root = generators[p]
                    pair.append((p, order, root, roots))
                    for z, a in product(roots, (first, final)):
                        x = t*z%p
                        assert (x**4+t*x**3+v*x*x+1)%p == 0
                        assert q.twist(p, root, order, n, a, x)[2] == sign
                        stats["twists"] += 1
                if abs(v) in (4, 118, 238):
                    q.miniature(pair, q.IDENTITY, v, t, rng)
                    stats["split squares"] += 1
            m.mini_step(v, t, 4, 29, t, 6, q.IDENTITY, rng, stats)
    print("even rows, raw, min, max, fields, max replay load", len(rows), sum(rows.values()),
          min(rows.values()), max(rows.values()), len(generators), round(maximum, 10))
    print("reconstruction", dict(stats))
    return rows


def periodic(folder, rows):
    executable = compile_binary(folder, "price", "-DEVEN_PANEL")
    offsets = [0, LENGTH-1]+Random(SEED).sample(range(1, LENGTH-1), 22)
    lines = [f"{v} {rows[v]}" for v in EVEN]+[" ".join(map(str, offsets))]
    probes = {}
    bins = {stage: [0]*(LENGTH//q.BIN) for stage in q.STAGES}
    for line in read_output(executable, lines):
        tag, *data = line.split()
        if tag == "probe":
            stage, i, *flags = map(int, data)
            probes[stage, EVEN[i]] = flags
            continue
        stage = int(tag)
        i, index, *counts = map(int, data)
        assert index == 0 and len(counts) == 2*((rows[EVEN[i]]+q.BIN-1)//q.BIN)
        for j in range(0, len(counts), 2):
            bins[stage][j//2] += counts[j]+counts[j+1]
    q.verify_probes(offsets, probes, EVEN)
    assert all(x >= y >= z for x, y, z in zip(*bins.values()))
    print("even survivors", {stage: sum(counts) for stage, counts in bins.items()})
    return bins[2**17]


def profile(folder, rows, counts, plan, seeds=(SEED+1,)):
    ends = [row[1] for row in plan]
    depths = [row[0] for row in plan]
    binary = compile_binary(folder, "batch", "-DDENSE_PANEL", "-DBOTH_PARITIES",
                            f"-DDENSE_RELEASES={len(plan)}")
    lines = [f"{v} {cap}" for v, cap in rows.items()]
    lines.append(" ".join(map(str, ends)))
    sample = reference.SMALL.copy()
    for seed in seeds:
        selected = draw(depths, seed)[len(reference.SMALL):]
        assert set(sample).isdisjoint(selected)
        sample.extend(selected)
    lines.extend(map(str, sample))
    times = [[] for _ in ends]
    cohorts = [[[0, 0] for _ in range(len(ends)+1)] for _ in range(2)]
    for line in read_output(binary, lines):
        tag, *values = line.split()
        data = list(map(int, values))
        if tag == "stats":
            print("short periods, padding, checks and contacts", data)
            assert data[2] == 66
        elif tag == "bins":
            assert data == counts
        elif tag == "cell":
            v, i, parity, a, left, right, both = data
            assert 0 <= both <= min(left, right) <= max(left, right) <= a
            assert a+both >= left+right
            cell = cohorts[v%2][i]
            cell[0] += a
            cell[1] += both
        else:
            assert tag == "time"
            prime, trial, found, kept, scalar, whole, *split, clipped = data
            if prime in reference.SMALL:
                assert 0 < clipped < found
                print("small timing control", prime, found, clipped)
            else:
                for i, k in enumerate(depths):
                    if prime.bit_length() == k:
                        times[i].append(split[i])
    assert all(len(values) == 24*len(seeds) for values in times)
    intervals = []
    for i, (start, end) in enumerate(zip([0]+ends, ends+[len(counts)], strict=True)):
        a, b = cohorts[0][i]
        c, d = cohorts[1][i]
        assert a+c == sum(counts[start:end])
        intervals.append((a+c, b+d))
    for parity, cohort in enumerate(cohorts):
        ratios = []
        for i, (n, survivors) in enumerate(cohort[:-1]):
            if not i or depths[i-1] != depths[i]:
                raw = deep = 0
            raw += n
            deep += survivors
            ratios.append(deep*18/(raw*17))
        print("parity, full TF17/18, prefix ratios", parity, *map(sum, zip(*cohort)),
              round(min(ratios), 9), round(max(ratios), 9))
    print("all selected TF17/18", *map(sum, zip(*intervals[:-1])))
    return intervals[:-1], times


def padded(plan, intervals, utilization):
    depths = [row[0] for row in plan]
    ends = [row[1] for row in plan]
    slots = []
    for i, ((n, survivors), (k, end, amount, quota)) in enumerate(zip(intervals, plan, strict=True)):
        if not i or depths[i-1] != k:
            raw = deep = used = 0
        raw += n
        deep += survivors
        used += amount
        assert quota == utilization*153*raw//(1000*k) and used <= quota
        slots.append((amount, quota, raw, deep))
    depth, end, last, quota = plan[-1]
    extra = 0
    while True:
        slots[-1] = last+extra, quota, raw, deep
        if score(slots, 17, ends, depths) >= D(".5"):
            break
        extra += 512
        assert used+extra <= quota
    assert score(slots, 18, ends, depths) >= D(".5")
    print("extra attempts, final attempts", extra, sum(row[0] for row in slots))
    return plan[:-1]+[(depth, end, last+extra, quota)]


def timing(plan, times, charges):
    primary, fixed, handoff = charges
    ends = [row[1] for row in plan]
    sizes = [(end-start)*q.BIN for start, end in zip([0]+ends, ends)]
    fractions = [x/(10000+.8*n) for n, sample in zip(sizes, times) for x in sample]
    print("timing visits, max fraction, over .8 ns budget",
          len(fractions), round(max(fractions), 8), sum(x > 1 for x in fractions))
    for aggregate in (median, max):
        cpu = gpu = D(0)
        for (k, end, amount, _), n, sample in zip(plan, sizes, times, strict=True):
            setup, slope = device.fifo.publication(k, D(str(aggregate(sample)))/n)
            cpu += setup+slope*(n//q.BIN)
            gpu = max(cpu, gpu)+amount*(4*q.last(end-1)-1)*primary
        elapsed = (gpu+fixed+sum(row[2] for row in plan)*handoff)/q.YEAR
        print(aggregate.__name__, "CPU, elapsed years", round(cpu/q.YEAR, 4), round(elapsed, 4))


def charges_for(rows, original, attempt):
    samples, fixed, handoff = device.read(attempt)
    item = attempt or device.ATTEMPT
    title = loads((device.ARCHIVE/item/"report.json").read_text(), parse_float=D)
    primary = mean(samples[4 if attempt else 1])
    baseline = device.frozen_plan(original, revised=bool(attempt))
    old_charges = primary, fixed, handoff
    extra_raw = sum(rows[v] for v in EVEN)
    fixed += D(extra_raw)/1000+D(8*extra_raw)/m.RATE+2*len(EVEN)*D(str(title["build_seconds"]))
    charges = primary, fixed, handoff
    print("ms per square, fixed days", primary*1000, fixed/86400)
    return baseline, old_charges, charges


def price(folder, rows, original, counts, attempt):
    baseline, old_charges, charges = charges_for(rows, original, attempt)
    primary, fixed, handoff = charges
    proposal, utilization = device.search(counts, charges)
    intervals, times = profile(folder, rows, counts, proposal)
    plan = padded(proposal, intervals, utilization)
    result, loss = device.verify(counts, plan)
    assert result >= D(".5")
    print("score, shortage", round(result, 13), round(loss, 13))
    for ns in (.8, 1):
        old = device.calendar(baseline, ns, old_charges)[0]
        years, cpu, gpu, overhead, squares = device.calendar(plan, ns, charges)
        assert abs(years-device.forward(plan, ns, charges)) < D("1e-24")
        max_price = min((old*q.YEAR-overhead*q.YEAR-arrival)/(squares-done)
                        for arrival, done in device.releases(plan, ns))
        assert abs(device.forward(plan, ns, (max_price, fixed, handoff))-old) < D("1e-24")
        print("phase, squares, old, new, CPU, GPU, fixed, saving %, speedup, margin us", ns, squares,
              *(round(x, 7) for x in (old, years, cpu, gpu, overhead, 100*(1-years/old),
                                     old/years, (max_price-primary)*10**6)))
    for kw in ({"rate": D(".99")}, {"thinning": D(".88")}, {"variance": D(200)}):
        print(kw, "score", round(device.verify(counts, plan, **kw)[0], 10))
    timing(plan, times, charges)


def compare(folder, rows, even_counts):
    original = next(c for mode, bits, _, c in loads(device.CACHE.read_text())
                    if (mode, bits) == device.KEY)
    assert sum(original) == 15993105
    rows = {**rows, **reference.widths()}
    assert len(rows) == 317
    counts = [x+y for x, y in zip(original, even_counts, strict=True)]
    print("combined raw and TF17", sum(rows.values()), sum(counts))
    executable = compile_binary(folder, "strip", "-DDENSE_PANEL", "-DBOTH_PARITIES")
    reference.controls(rows, executable=executable, inject=EVEN)
    for attempt in (OUTER, None):
        price(folder, rows, original, counts, attempt)


def main():
    algebra()
    with TemporaryDirectory(prefix="quartic-even-") as tmp:
        folder = Path(tmp)
        carries(folder)
        rows = physical_rows()
        counts = periodic(folder, rows)
        compare(folder, rows, counts)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        main()
