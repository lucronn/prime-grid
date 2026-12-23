"""Can changing the dispatch schedule repair the linear carry's two native losses?"""

from itertools import chain
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_shift_schedule import (
    PROFILES, TASKS, TILES, WIDTH, order, packed, plan, retimed, seam,
)


LINEAR = {
    # Entry is the 142-epoch receipt. Loop increments were read separately.
    "low": (1628, 1618, 63, 916, 997.0625, 42, 8376),
    "high ×1": (1600, 1621, 63, 912, 992.9375, 42, 8376),
    "high ×3": (1600, 1621, 63, 910, 990.9375, 42, 8376),
    "low waits": (40, 42, 2, 19, 20.625, 2, 142),
    "high waits": (40, 43, 2, 19, 20.625, 2, 142),
}
KEYS = ("I", "F", "idleI", "C", "B", "idleC", "entry")
LOOP = 59


def universal():
    assert 2*TASKS == 5632 and TILES == 128
    for z in range(TILES+1):
        assert 4*((z+1)//5) <= z
    for name, row in LINEAR.items():
        inv, fwd, idle, carry, bootstrap, off, entry = row
        a, d = min(inv, fwd)-idle, abs(inv-fwd)
        t = bootstrap-off
        loop = 1 if name.endswith("waits") else LOOP
        assert bootstrap >= carry > off and a-t >= a/4 and idle+off >= d
        baseline = (2*(entry-loop)+141*(idle+off)+127*(carry-off)+t+141*a+53*d)
        delta = idle+off+2*loop-d
        target = 360193 if name == "low" else 360704.75
        if name.endswith("waits"):
            target = 8397.6875
        if name == "high ×3":
            assert baseline < target < baseline+2*delta
            assert baseline+delta+a-t > target
        else:
            assert baseline > target
        print(name, "floor, excess, added epoch floor", baseline, baseline-target, delta)


def validate(trace):
    live = set()
    peak = paid = 0
    for inverse, carry, forward in trace:
        live.update(inverse)
        peak = max(peak, len(live))
        assert not set(forward)-live
        live.difference_update(forward)
        paid += len(forward) > (8 if carry else 0)
    assert not live
    words = packed(trace)
    groups, _ = order.schedule(words)
    assert all(row == groups[0] for row in groups)
    order.transfer(groups[0])
    assert seam.score(trace, 3)[1] == len(words)
    spacing = retimed(trace, dict(zip(KEYS, LINEAR["high ×3"], strict=True)))
    spacing += 2*LOOP*(len(words)-142)
    return peak, paid, spacing


def reconstruct(rows):
    """Issue the eleven seed halves first and handle everything else in tile order."""
    inverse = iter(chain(sorted(seam.NEEDED), (i for i in range(TASKS) if i not in seam.NEEDED)))
    forward = iter(range(TASKS))
    carries = iter(range(TASKS))
    trace = []
    for i, c, f in rows:
        trace.append(([next(inverse) for _ in range(i)], [next(carries) for _ in range(c*WIDTH)],
                      [next(forward) for _ in range(f)]))
    assert all(next(jobs, None) is None for jobs in (inverse, forward, carries))
    return trace


def optimize():
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"schedule"
        source = Path(__file__).with_suffix(".cpp")
        run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", source, "-o", binary],
            check=True, timeout=30)
        output = iter(run([binary], text=True, capture_output=True, check=True,
                          timeout=10).stdout.splitlines())
    for n, optimum in ((141, 68), (142, 64)):
        header = next(output).split()
        assert int(header[1]) == n and int(header[3]) == optimum
        rows = [tuple(map(int, next(output).split())) for _ in range(n)]
        value = validate(reconstruct(rows))
        print("DP epochs, transitions, live, paid, high ×3 spacing", n, header[-1], *value)
        assert value[:2] == (108, optimum)
        assert value[2] == 360453.9375+(n-141)*223+(optimum-53)*21 > 360704.75
    assert next(output, None) is None


def controls():
    for cap in (108, 140):
        trace = plan(cap, locality=False)
        peak, paid, value = validate(trace)
        control = retimed(trace, PROFILES["distance_high"])-2*LOOP
        print("Cap, live, expensive, high ×3 spacing, paired same plan", cap, peak, paid, value, control)
        assert peak <= cap and value > control
        assert (value < 360704.75) == (cap == 140)
        assert paid == (68 if cap == 108 else 54)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    universal()
    optimize()
    controls()
