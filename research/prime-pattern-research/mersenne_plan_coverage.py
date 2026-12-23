"""Finite candidate supply and parity checks for larger mixed-radix Mersenne plans."""

import gzip
from hashlib import sha256
import json
from math import expm1, fsum, gcd, log1p, log2
from pathlib import Path
import sys

import numpy as np

from mersenne_guarded_replay import ARCHIVE, EXPONENT, RACE, TOOLS
from mersenne_proof_power import DAY, counts, service

sys.path.insert(0, str(RACE / "broad-screen/refresh-8m"))
from audit import GAMMA, MINIMUM, parse, pm1_model, verify_exponents

HERE = RACE / "common-power/folded-lucas"
RECEIPTS = json.loads((HERE / "grid_inspector_effort.json").read_bytes())
MODEL = ARCHIVE / "prime-candidate-shortcut/20261215"
WIDTH = 512
LANES = 64
FIELD = 2**32 - 17
ORDER = (FIELD - 1)//2
SCHEDULE = 780_064_805_638_073
# The best fractional final test costs less than one full test below the whole prefix.
LOWER = SCHEDULE - 464_061_209


def plan(middle):
    """Match FFTShape's float32 interpolation and the experimental extra half bit."""
    assert middle in (8, 9, 11, 12)
    f = np.float32
    bpw = f(39.15) + f(log2(middle/8))*(f(38.97)-f(39.15))
    n = middle << 20
    maximum = int(bpw*f(n))
    return maximum, maximum+n//2


def refreshed(name):
    entry = RECEIPTS[name]
    data = gzip.decompress((HERE / "grid_census_20261219" / (name+".gz")).read_bytes())
    if "minus" in entry:
        header, *rows = data.decode("ascii").splitlines()
        minus, plus = set(entry["minus"]), set(entry["plus"])
        assert minus <= set(rows) and not plus.intersection(rows)
        rows = sorted((set(rows)-minus) | plus)
        data = ("\r\n".join([header, *rows])+"\r\n").encode("ascii")
    assert len(data) == entry["bytes"] and sha256(data).hexdigest() == entry["sha256"]
    return data.decode("ascii")


def population():
    """Stream only pages intersecting the candidate ranges in the Dec 20 schedule."""
    intervals = [plan(m) for m in (8, 9, 11, 12)]
    assert intervals[:2] == [(328414016, 332608320), (369177120, 373895712)]
    short = parse(refreshed("short.csv"), 334199999, 1, 95)
    verify_exponents(short)
    assert len(short) == 34957
    high = parse(refreshed("tf77.csv"), 449999999, 77, 95)
    assert {p: v for p, v in high.items() if p < 334200000} == {
        p: v for p, v in short.items() if v[0] >= 77}
    rows = {p: v for p, v in short.items() if p <= intervals[0][1]}
    lo, hi = intervals[1]
    rows.update({p: v for p, v in high.items() if lo < p <= hi})
    pages = sorted(key for key in RECEIPTS if key.startswith("rows"))
    for name, next_name in zip(pages, pages[1:]):
        if int(next_name[4:13]) < lo or int(name[4:13]) > hi:
            continue
        page = refreshed(name).partition("\r\n\r\n")[0]
        for p, data in parse(page, 449999999, 1, 76).items():
            if lo < p <= hi:
                assert p not in rows
                rows[p] = data
    # Beyond 450M this counts only rows included by the original restricted schedule.
    tail = parse(refreshed("tail78.csv"), 479999999, 78, 95)
    extra = parse(refreshed("deep.csv"), 999999999, 83, 95)
    screened = parse(refreshed("pm1.csv"), 999999999, 1, 95)
    for p, data in (extra | screened | tail).items():
        if any(lo < p <= hi for lo, hi in intervals[2:]):
            rows[p] = data
    assert all(rows[p] == data for p, data in screened.items() if p in rows)
    assert min(rows) >= MINIMUM
    return rows


def prices(rows):
    model = MODEL / "pm1prob.c"
    assert sha256(model.read_bytes()).hexdigest() == json.loads(
        (MODEL / "effort-ranking.json").read_bytes())["pm1_source_sha256"]
    survival = pm1_model(model)
    odds = {p: (bits-1)/(GAMMA*p*survival(p, bits, b1, b2))
            for p, (bits, b1, b2) in rows.items()}
    assert abs(1/odds[EXPONENT] - 2349674.0112) < 0.001
    total = 0
    for middle in (8, 9, 11, 12):
        low, high = plan(middle)
        band = sorted(p for p in rows if low < p <= high)
        steps = sum(band) - (19_575 if EXPONENT in band else 0)
        total += steps
        probability = -expm1(fsum(log1p(-odds[p]) for p in band))
        print("middle, limits, rows, same phase, steps, probability, free fraction",
              middle, low, high, len(band), sum(p % 64 == 55 for p in band),
              steps, probability, steps/LOWER, flush=True)
        if middle == 8:
            for group in ([EXPONENT], [p for p in band if p <= EXPONENT],
                          [p for p in band if p % 64 == 55]):
                print("subset, probability", len(group), -expm1(fsum(log1p(-odds[p]) for p in group)))
    assert total == sum(rows)-19_575
    print("total potential inventory", len(rows), total, total/LOWER,
          "matched 10 percent saving ceiling", .1*total/LOWER,
          "probability", -expm1(fsum(log1p(-u) for u in odds.values())))


def composite_model():
    """Sensitivity at equal proof power and hardware, extrapolating a single long block."""
    base = json.loads((RACE / "metal-replay/stream.json").read_bytes())
    guarded = json.loads((RACE / "parity/product/replay.json").read_bytes())
    assert base["metal"]["worker"] == TOOLS[9][1] and guarded["binary_sha256"] == TOOLS[8][1]
    assert base["metal"]["hashes"] == base["marin"]["hashes"] == guarded["hashes"]
    assert (guarded["origin"], guarded["end"]) == (15479, 17527)
    remaining = EXPONENT - 19575
    proof, independent = service(7, counts(7), 0, 185.85/2048, 0.7898870832577813)
    main = [row["seconds"]*remaining/2048 for row in (base["metal"], guarded)]
    for label, cost in (("main", 0), ("native", proof), ("serial", proof+independent)):
        old, new = [duration + cost for duration in main]
        print(label, "days, savings, speedup", old/DAY, new/DAY, 1-new/old, old/new)
    assert min(main) + proof > independent


def check_layout(middle, p):
    """Test every physical pair against direct diagonal bit positions and CRT storage."""
    rows = middle*1024
    n = rows*WIDTH*2
    radix = middle // (middle & -middle)
    height = rows//radix
    length = WIDTH*height
    assert gcd(p, n) == gcd(n, ORDER) == 1 and (p & 1)
    root = pow(2, pow(n, -1, ORDER), FIELD)
    assert pow(root, n, FIELD) == 2
    slope = p*pow(radix, -1, 2*WIDTH) % (2*WIDTH)
    # The archived PRPLL stores the fraction just below the exact value.
    frac = ((p % n) << 64)//n - 1
    g = np.arange(rows, dtype=np.int64)
    if radix == 1:
        fixed = g*((frac >> 32)+1)-1
    else:
        fixed = g*(frac >> 32) + ((g*(frac & 0xffffffff)) >> 32) - 1
    row_term = ((~fixed) & 0xffffffff) >> 22
    assert np.array_equal(row_term, ((-p*g)//rows) % 1024)

    def physical(pair):
        # Independently invert the logical pair permutation, as in etc.cl.
        binary = pair % length
        col, row = divmod(binary, height)
        slot = ((pair-row)*pow(height, -1, radix)) % radix
        return col, row + slot*height

    count = misses = 0
    for begin in range(0, rows, 128):
        line = g[begin:begin+128, None]
        col = np.arange(WIDTH, dtype=np.int64)[None, :]
        q = col*height + line % height
        a = ((line-q)*pow(length, -1, radix)) % radix
        d = q + a*length
        xc, yg = physical(d)
        assert (xc == col).all() and (yg == line).all()

        # Derive the unit-weight diagonal by comparing bit indices, without the lookup.
        def bit(j):
            return (j*p + n-1)//n

        even = bit(2*d)
        first = 2*bit(d)-even
        second = 2*bit(d+n//2)-p-even
        assert ((first == 0) | (first == 1)).all() and (first+second == 1).all()
        src = d + first*(n//2)
        cx, gy = physical(src//2)
        expected_bit = 2*(cx//LANES) + src % 2

        # In the fused pass each lane handles the eight columns c=lane+64i.
        h = line//height
        old_row = line//2 + (col % 2)*(rows//2)
        source_row = line//2 + ((col+h) % 2)*(rows//2)
        source_lane = (col//2) % LANES
        upper = ((row_term[begin:begin+128, None] + slope*(h-col)) >> 9) & 1
        source_bit = 2*(col//(2*LANES)) + (line % 2) + 8*upper
        assert (gy == source_row).all() and (cx % LANES == source_lane).all()
        assert (source_bit == expected_bit).all()
        misses += int(np.count_nonzero(gy != old_row))
        count += d.size
    assert count == n//2 and misses == (radix//2)*length
    print("layout, p, checked, old row errors, slope, root", middle, p, count, misses, slope, root)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    composite_model()
    candidates = population()
    prices(candidates)
    for m in (8, 9, 11, 12):
        lo, hi = plan(m)
        # Empty screen windows can still exercise a layout with a coprime test exponent.
        sample = max((p for p in candidates if lo < p <= hi), default=hi-1)
        while gcd(sample, m << 20) != 1:
            sample -= 2
        check_layout(m, sample)
