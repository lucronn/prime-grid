"""An adaptive upper bound under the shared local model and dense sign-test traffic."""

import argparse
import resource
from pathlib import Path

from flint import arb, ctx, fmpz

from grid_parallel_pelldiskmiddenserectsign import FIRST, ROWS, A, D, M, native_bytes
from grid_parallel_pelldiskmiddenserectsignpriority import K, load

T = ((1 << 48) - 1) // M
SCALE = 1 << 52
BITS = 332_242_919
BUDGET = 320_000_000_000 * 8 * 31_557_600
CENSUS = """41 70093 23236 11718 223054609606656
42 206153 68613 34351 439402809682643
43 472812 157540 78471 651130421630187
44 992988 331300 164971 858262749807669
45 2010400 669937 334163 1060353179497067
46 3999991 1333189 665783 1258306308101281
47 7894054 2629918 1314726 1451857973530697
48 15521812 5173134 2584538 1641462000180276
"""


def local(rebuild):
    assert M == 1679616 and T == 167582933
    assert A == (61487 * 21523) << 403
    assert fmpz(61487).is_prime() and fmpz(21523).is_prime()
    if rebuild:
        data = native_bytes(Path(__file__).with_suffix(".cpp"), "")
        assert data.decode() == CENSUS
    totals = {int(row.split()[0]): int(row.split()[-1]) for row in CENSUS.splitlines()}
    ks, _, _, _ = load()
    mass = 0
    for k in ks[ks <= K].tolist():
        h = 2 if k % 3 == 0 else 1
        mass += (h * SCALE + k - h - 1) // (k - h)
    upper = arb(mass + totals[48] - totals[42]) / SCALE
    print("Exact schedule ceiling through 42, weighted bound through 48", mass, upper)
    assert upper < arb("0.31566")
    return upper


def interval(start, stop, panels):
    # Integrate in x = log(t/T) with an upper bound on each panel.
    step = (stop / start).log() / panels
    total = arb(0)
    for i in range(panels):
        max_ratio = 1 - (-(i + 1) * step).exp()
        if not i:
            total += 2 * max_ratio
            continue
        width = start * (i * step).expm1()
        assert width > 3
        total += max_ratio * (6 / width.log() + 2 / (width / 3).log())
    return total * step


def budget(rebuild=False):
    ctx.prec = 160
    fixed = local(rebuild)
    c = arb(1_000_001) / 1_000_000
    assert c * (T - 1) >= T + 1
    limit = 2 * c * BUDGET
    integrated = interval(arb(T), limit, 4096)
    assert integrated < arb("6.871706")
    print("Endpoint, integral upper sum", limit, integrated)
    power = (fixed + c * integrated).exp()
    assert power < arb("1322.63")
    size = 2 * D * arb(A * (FIRST * ROWS[0]) ** 6).log()
    assert size - arb("1e-500") > (BITS + 1) * arb(2).log()
    rate = arb.const_euler().exp() * 40 * arb(2).log() / size
    print("Max initial rate and effective multiplier", rate, power)
    assert rate < arb("2.15e-7")
    for stride in (1, 2):
        traffic = BITS * (BITS // stride)
        bound = rate * power * BUDGET / traffic
        print("Write interval, bits per test, success bound", stride, traffic, bound)
        assert bound < stride * arb("0.20757")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    resource.setrlimit(resource.RLIMIT_CPU, (15, 16))
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    budget(parser.parse_args().rebuild)
