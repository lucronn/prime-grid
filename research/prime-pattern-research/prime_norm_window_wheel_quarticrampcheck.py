"""Check a mixed quartic queue by a rational exponential bound and physical periods."""

from decimal import Decimal as D, ROUND_CEILING, localcontext
from json import loads
from math import expm1
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run

from flint import fmpz

from prime_norm_window_wheel_quarticrecheck import CACHE, SMALL, widths


ENDS = [2, 6, 11, 16, 22, 28, 34, 41, 48, 56, 64, 72, 81, 90, 99, 107, 113, 117, 119]
DEPTHS = [52, 56]+[58]*17
BIN = 4096
START = 83048202
YEAR = 31557600
EULER = D("0.577215664901532860606512090082402431")
EXECUTABLE = Path("/tmp")/Path(__file__).stem


def rational_bound(mean, quota, h, variance):
    delta = mean-quota
    d = (delta**2+variance*mean).sqrt()
    assert 0 < h*quota < 1
    points = [D(quota)]
    if 4*h*d <= 1:
        critical = 2*d/(1+(1-4*h*d).sqrt())
        if critical < quota:
            points.append(critical)
    scale = max(h*z/((1-h*z/2)*(d+z)**2) for z in points)
    return scale*(variance*mean+(d-delta)**2), scale, d


def check_envelope():
    checks = 0
    for n in (10, 1000, 50000, 2400000):
        for portion in (80, 90, 98):
            mean = D(n)
            quota = n*portion//100
            for h in (D(".05")/quota, D(".95")/quota):
                for variance in (D(1), D(100)):
                    _, scale, d = rational_bound(mean, quota, h, variance)
                    for i in range(101):
                        z = D(quota)*i/100
                        bound = scale*(d+z)**2
                        assert expm1(float(h*z)) <= float(bound)+1e-14
                        checks += 1
    print("rational envelope checks", checks)


def draw(depths, seed):
    rng = Random(seed)
    chosen = SMALL.copy()
    for k in sorted(set(depths)):
        stop = len(chosen)+8
        while len(chosen) < stop:
            p = rng.randrange(2**(k-1)+1, 2**k, 2)
            if p not in chosen and fmpz(p).is_prime():
                chosen.append(p)
    return chosen


def measured(ends=ENDS, depths=DEPTHS, executable=EXECUTABLE, seed=20261220377):
    controls = widths()
    lines = [f"{v} {length}" for v, length in controls.items()]
    lines += [" ".join(map(str, ends))]+list(map(str, draw(depths, seed)))
    result = run([str(executable)], input="\n".join(lines)+"\n", capture_output=True,
                 text=True, timeout=30, check=True)
    observed = [[0, 0] for _ in range(len(ends)+1)]
    times = [[] for _ in ends]
    checked = []
    for line in result.stdout.splitlines():
        tag, *values = line.split()
        data = list(map(int, values))
        if tag == "bins":
            expected = next(counts for mode, k, raw, counts in loads(CACHE.read_text())
                            if mode == "native" and k == 6)
            assert data == expected and len(data) == 256
            checked = data
        elif tag == "cell":
            v, j, parity, n, a, b, joint = data
            assert 0 <= joint <= min(a, b) <= max(a, b) <= n
            observed[j][0] += n
            observed[j][1] += joint
        elif tag == "time":
            p, trial, found, kept, scalar, whole, *split, clipped = data
            assert len(split) == len(ends)
            if p in SMALL:
                print("control p, raw, clipped", p, found, clipped)
                assert 0 < clipped < found
            else:
                for i, k in enumerate(depths):
                    if p.bit_length() == k:
                        times[i].append(split[i])
        else:
            assert tag == "stats" and data[2] == 66
    assert all(len(t) == 24 for t in times)
    assert sum(t for t, u in observed) == 15993105
    assert sum(u for t, u in observed) == 15110340
    for i, (a, b) in enumerate(zip([0]+ends, ends)):
        assert sum(checked[a:b]) == observed[i][0]
    return observed[:-1], times


def reconstruct(observed):
    raw = deep = previous = 0
    slots = []
    ratios = []
    for i, (n, survivors) in enumerate(observed):
        if i < 3:
            raw = deep = previous = 0
        raw += n
        deep += survivors
        ratio = deep*18/(raw*17)
        ratios.append(ratio)
        quota = 92*9*17*raw//(1000*DEPTHS[i])
        used = min(quota, 2119325) if i == len(ENDS)-1 else quota
        slots.append((used-previous, quota, raw, deep))
        previous = used
        if i in (0, 1, len(ENDS)-1):
            print("depth, TF17, TF18, relative survival", DEPTHS[i], raw, deep, ratio)
    assert sum(s[0] for s in slots) == 2262988
    print("relative survival min, max, below .90", min(ratios), max(ratios),
          sum(r < .90 for r in ratios))
    return slots


def score(slots, level, ends=ENDS, depths=DEPTHS, *, thinning=D(".9"), variance=D(100)):
    no_hit = D(1)
    excess = D(0)
    for i, (amount, quota, raw, deep) in enumerate(slots):
        depth = depths[i]
        count = raw if level == 17 else deep
        mean = thinning*level*count/depth
        p = depth*EULER.exp()/(4*(START+ends[i]*BIN-1)+1)
        h = -(1-p).ln()
        if not i or depth != depths[i-1]:
            first = h
            preceding = no_hit
        assert first*quota < 1
        bound, _, _ = rational_bound(mean, quota, h, variance)
        excess += bound/preceding
        no_hit *= (1-p)**amount
    loss = excess*no_hit
    result = 1-no_hit-loss-D(".002002")-D(2)**78*D(-80).exp()
    print("level, shortage penalty, independent lower score", level, loss, result)
    return result


def timing(slots, times):
    rate = D(320_000_000_000)
    n = 96*2**14
    table = 6*4*n//8
    unit = D(".0066899224")*128/(144*92*24)
    primary = 96*21*unit+table/rate
    proof = 108*22*unit
    scheduled = sum(x[0] for x in slots)
    raw = 109970845
    fixed = D(2001)+D(raw)/1000+D(4**17)/4000000+75*86400
    fixed += (8*(raw+scheduled)+table)/rate+scheduled*D("1.080")
    fixed += D("1.120")+(4*(START+2**20-1)-1)*proof
    sizes = [(b-a)*BIN for a, b in zip([0]+ENDS, ENDS)]
    ratios = [[t/(10000+.8*w) for t in observations] for w, observations in zip(sizes, times)]
    print("max median, max raw, overruns median, raw", max(map(median, ratios)),
          max(map(max, ratios)), sum(median(a) > 1 for a in ratios), sum(t > 1 for a in ratios for t in a))
    for mode in ("budget", "median", "worst"):
        cpu = gpu = idle = D(0)
        squares = 0
        for i, (amount, _, _, _) in enumerate(slots):
            limit = D(2)**DEPTHS[i]
            count = (limit/(limit.ln()-D("1.1"))).to_integral_value(rounding=ROUND_CEILING)
            scan = D(".8")*sizes[i]
            if mode != "budget":
                scan = D(str(median(times[i]) if mode == "median" else max(times[i])))
            cpu += (5*limit+(10000+scan)*count)/10**9
            idle += max(0, cpu-gpu)
            work = amount*(4*(START+BIN*ENDS[i]-1)-1)
            squares += work
            gpu = max(cpu, gpu)+work*primary
        years = (gpu+fixed)/YEAR
        print(mode, "years, CPU, idle, fixed", *(round(x, 6) for x in
              (years, cpu/YEAR, idle/YEAR, fixed/YEAR)))
        assert squares == 753925801140452
        if mode == "budget":
            assert abs(years-D("130134.30")) < D(".01")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 55
        check_envelope()
        intervals, samples = measured()
        plan = reconstruct(intervals)
        original = score(plan, 17)
        conditioned = score(plan, 18)
        timing(plan, samples)
        print("TF17 and TF18 checks pass .50", original >= D(".5"), conditioned >= D(".5"))
