"""Eliminate a dense top correction by reducing the recoded body first."""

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

from prime_norm_window_wheel_quarticeven import (
    EVEN, ROWS, bounds_for, compile_binary, device, fields, m, physical_rows, q, reference,
)
from prime_norm_window_wheel_quarticmargin import one_year
from prime_norm_window_wheel_quarticpanel import DEPTHS, ENDS, SLOTS, TIMINGS
from prime_norm_window_wheel_quarticrows import reduce_poly
from prime_norm_window_wheel_randomcarry import recode


def capacity(rows):
    assert len(rows) == 317 and sum(rows.values()) == 218911112
    assert (q.START+max(rows.values())-1)//m.SHORT == 53
    top_limit = 4*479*2**54+4*(239**2+239+1)
    assert top_limit < 2**65
    assert max(484, 718, 1023)*(2**53+478) < 2**63
    assert (q.START+4096*ENDS[-1]-1)//m.SHORT == 52
    order = fields.JOINT_ORDER
    # Each previously certified sign pair is at least this large.
    lower = (order*(2**64//order-fields.MAX_STEPS)-1)**2
    tight = []
    loads = []
    for v, size in rows.items():
        for t in (-1, 1):
            taps = reference.native_taps(v, t)
            assert max(sum(map(abs, row[4:])) for row in taps) <= 479
            assert max(map(abs, reduce_poly([0]*6+[1], t, v))) <= 239**2+239+1
        bounds = bounds_for(v, q.IDENTITY)
        last = q.START+size-1
        load = m.range_test(lower-top_limit, last, bounds, 6)
        if load >= 1:
            tight.append(v)
        else:
            loads.append(load)
    print("top allowance, common product ratio, rows needing actual fields",
          top_limit, round(D(lower)/2**128, 12), tight)
    if tight:
        pairs = fields.catalog(order, tight)
        for v in tight:
            cap = min(prod(p for p, _ in pairs[v, t]) for t in (-1, 1))
            bounds = bounds_for(v, q.IDENTITY)
            loads.append(m.range_test(cap-top_limit, q.START+rows[v]-1, bounds, 6))
    assert len(loads) == len(rows) and max(loads) < 1
    print("largest adjusted load", max(loads))


def squares(exe):
    rng = Random(20261220393)
    cases, truth = [], []
    stats = Counter()
    # Even and odd n exercise the two diagonal conventions.
    for j, (v, t, h) in enumerate(product((*ROWS, *EVEN), (-1, 1), range(-2, 3))):
        n = (4, 5, 8)[j%3]
        a = 7*n+1+(j//3)%3
        x = 2**a
        modulus = x**4+t*x**3+v*x*x+1
        scale = (1, 3, 6)[(j//9)%3]
        e = [(i*a+n-1)//n for i in range(8*n)]
        bases = [1 << (e[i+1]-e[i]) for i in range(4*n)]
        initial = [rng.randrange(-b//2, b//2) for b in bases]
        table = [rng.randrange(64) for _ in bases]
        if abs(h) == 2:
            initial[-1] = bases[-1]//2-1 if h > 0 else -bases[-1]//2
            table[-1] = 0
        else:
            table[-1] = 63
        top = max(-1, min(1, h))
        data, high = recode(initial, top, bases, 6, table)
        assert high == h
        modified = data.copy()
        for block, change in ((0, 1), (2, v), (3, t)):
            modified[block*n] -= h*change
        initial_value = sum(d << offset for d, offset in zip(initial, e))+top*x**4
        assert sum(d << offset for d, offset in zip(modified, e)) == initial_value-h*modulus
        taps = reference.native_taps(v, t)
        def body(values):
            raw = q.old.raw(values, e)
            return [q.dot(row, raw[i::n]) for row in taps for i in range(n)]
        old = body(data)
        folded = body(modified)
        for i in range(n):
            correction = reduce_poly([0, 0]+[2*h*d for d in data[i::n]]+[h*h if not i else 0], t, v)
            assert folded[i::n] == [z+c for z, c in zip(old[i::n], correction, strict=True)]
        stats["old parity errors"] += sum((a-b)%2 for a, b in zip(old, folded))
        stats["omitted errors"] += (sum(z << offset for z, offset in zip(old, e))*x*x
                                     -initial_value**2)%modulus != 0
        stats["equal coefficients"] += len(folded)
        cases.append(" ".join(map(str, (n, a, t, v, scale, h, *data, *old, *folded))))
        truth.append((x, modulus, scale*initial_value**2, e[:4*n]))
    output = run([exe, "--check"], input="\n".join(cases)+"\n", stdout=-1,
                 text=True, check=True, timeout=15)
    for line, (x, modulus, target, offsets) in zip(output.stdout.splitlines(), truth, strict=True):
        top, *digits = map(int, line.split())
        value = sum(d << e for d, e in zip(digits, offsets, strict=True))+top*x**4
        assert (value*x*x-target)%modulus == 0
    assert stats["old parity errors"] and stats["omitted errors"]
    print("entire toy squares", len(truth), dict(stats))


def channels():
    # Independently reconstruct folded coefficients through both twist signs.
    n = 6
    rng = Random(20261221393)
    order = fields.JOINT_ORDER
    pairs = fields.catalog(order, (-238, 239))
    checks = 0
    for v, t, a, h in product((-238, 239), (-1, 1), (315, 316, 319), range(-2, 3)):
        e = [(i*a+n-1)//n for i in range(8*n)]
        bases = [1 << (e[i+1]-e[i]) for i in range(4*n)]
        digits = [rng.choice((-b+1, b-1)) for b in bases]
        for block, change in ((0, 1), (2, v), (3, t)):
            digits[block*n] -= h*change
        raw = q.old.raw(digits, e)
        taps = reference.native_taps(v, t)
        target = [q.dot(row, raw[i::n]) for row in taps for i in range(n)]
        diagonal = [0]*(8*n)
        for j, d in enumerate(digits):
            if e[2*j] == 2*e[j]:
                diagonal[2*j] = d & 1
        parity = [q.dot(q.row(w, t, v), diagonal[i::n]) & 1 for w in q.IDENTITY for i in range(n)]
        for sign in (-1, 1):
            rows = []
            pair = pairs[v, -sign*t]
            for p, roots in pair:
                xs = [t*x%p for x in roots]
                generator = q.exact_root(p, order, (2, 3))
                channels = [q.mini_channel(p, generator, order, n, a, x, digits, e) for x in xs]
                matrix = q.nmod_mat([[pow(x, j, p) for j in range(4)] for x in xs], p)
                output = matrix.inv()*q.nmod_mat(channels, p)
                rows.append([int(x) for x in output.entries()])
            assert q.lift(rows, [p for p, _ in pair], parity) == target
            checks += 1
    print("paired miniature transforms", checks)


def timing(exe):
    output = run([exe], stdout=-1, text=True, check=True, timeout=30)
    rows = [tuple(map(float, line.split())) for line in output.stdout.splitlines()]
    assert len(rows) == 120 and all(min(row[4:]) > 0 for row in rows)
    groups = {
        "all": rows,
        "zero": [r for r in rows if not r[2]],
        "nonzero": [r for r in rows if r[2]],
        "first": [r for r in rows if r[3] < 3],
        "second": [r for r in rows if r[3] >= 3],
        "even": [r for r in rows if not r[0]%2],
        "odd": [r for r in rows if r[0]%2],
    }
    for label, group in groups.items():
        times = [mean(row[i] for row in group) for i in range(4, 7)]
        print(label, "mean us", [round(1e6*t, 3) for t in times], "saving %, wins",
              [(round(100*(1-times[i-4]/times[0]), 5), sum(row[i] < row[4] for row in group))
               for i in (5, 6)])
    for i in (5, 6):
        print("arm, median paired saving %, speedup", i-4,
              round(100*median(1-r[i]/r[4] for r in rows), 5),
              round(sum(r[4] for r in rows)/sum(r[i] for r in rows), 7))


def price(mode, attempt):
    samples, fixed, handoff = device.read(attempt, confirm=mode=="confirm", stress=mode=="stress")
    report = loads((device.ARCHIVE/attempt/"report.json").read_text(), parse_float=D)
    stages, = (line.split()[2:] for line in report["trial"].splitlines() if line.startswith("STAGES 4 "))
    carry = D(stages[-1])/1000
    primary = mean(samples[4])
    assert 0 < carry < primary
    old_counts = next(c for mode, bits, _, c in loads(device.CACHE.read_text())
                      if (mode, bits) == device.KEY)
    old = device.frozen_plan(old_counts, revised=True)
    original = device.calendar(old, .8, (primary, fixed, handoff))[0]
    fixed += D(108940267)/1000+D(8*108940267)/m.RATE+316*D(str(report["build_seconds"]))
    # Only the number of funded slots matters to the two clock recurrences.
    plan = [(k, end, slots, None) for k, end, slots in zip(DEPTHS, ENDS, SLOTS, strict=True)]
    print("primary ms, carry ms, odd-only years", primary*1000, carry*1000, round(original, 6))
    for ns in (.8, 1.6):
        years = []
        for cost in (primary, primary-carry):
            charges = cost, fixed, handoff
            elapsed, _, _, _, squares = device.calendar(plan, ns, charges)
            assert squares == 733270740295798
            assert abs(device.forward(plan, ns, charges)-elapsed) < D("1e-24")
            years.append(elapsed)
        print("ns, frozen years, free-carry sensitivity, saving %, speedup", ns,
              round(years[0], 6), round(years[1], 6),
              round(100*(1-years[1]/years[0]), 6), round(years[0]/years[1], 6))
    one_year((primary, fixed, handoff))


def replay(rows):
    capacity(rows)
    channels()
    with TemporaryDirectory(prefix="quartic-prefold-") as tmp:
        exe = compile_binary(Path(tmp), "prefold", cpp=True)
        squares(exe)
        timing(exe)
    for mode, attempt in TIMINGS:
        price(mode, attempt)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        replay({**reference.widths(), **physical_rows()})
