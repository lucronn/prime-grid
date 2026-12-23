"""Select dense recurring divisors and verify their exact signed hits."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_poly

from grid_aurif_lattice import MAX_LINE, Q
from grid_aurif_lcm import survivor_mask
from grid_aurif_tower import ROWS, WIDTH, first_columns, label
from grid_straight_check import LAST


def scan():
    with TemporaryDirectory() as directory:
        exe = Path(directory) / "period"
        run(["rtk", "proxy", "c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
             Path(__file__).with_suffix(".cpp"), "-o", exe], check=True)
        data = check_output([str(exe)])
    assert sha256(data).hexdigest() == "a276ad3548f810718092075c435d823f7ad23cb74ecf8e37cae9f74107f260d5"
    return [tuple(map(int, line.split())) for line in data.splitlines()]


def check_period(q, h):
    assert LAST < q <= 10**12 and fmpz(q).is_prime()
    assert 1 <= h <= 8267 and (q-1) % (6250*h) == 0
    def returns(t):
        return pow(2, 6250*t, q) == pow(5, 3125*t, q) == 1
    assert returns(h)
    assert all(not returns(h//int(p)) for p, _ in fmpz(h).factor())


def cells(q, starts):
    # For each row, look up columns where (5*T^2)^5 = 1.
    # Keep all repeated columns, and test f for both signs at every match.
    two = pow(2, 625, q)
    u = pow(two, 10, q)
    columns = defaultdict(list)
    offset = 1
    for i in range(WIDTH):
        columns[pow(offset, 10, q)].append((i, offset))
        offset = offset*two % q
    first = pow(two, starts[0], q)*pow(5, 625*ROWS.start+312, q) % q
    inverse = pow(3125*pow(first, 10, q), -1, q)
    changes = {}
    for step in (2, 3):
        ratio = pow(5, 625, q)*pow(two, -step, q) % q
        changes[step] = ratio, pow(u, step, q)*pow(5, -6250, q) % q
    for row, start in enumerate(starts):
        if row:
            ratio, delta = changes[starts[row-1]-start]
            first = first*ratio % q
            inverse = inverse*delta % q
        for i, offset in columns.get(inverse, ()):
            t = first*offset % q
            assert pow(5*t*t, 5, q) == 1
            plus = label(t) % q == 0
            minus = label(-t) % q == 0
            assert plus + minus == (5*t*t % q != 1)
            if plus or minus:
                yield row, i, 1 if plus else 2


def screen(periods):
    starts = list(first_columns())
    baseline = survivor_mask()
    after = baseline.copy()
    area_twice = 2*WIDTH*(len(ROWS)-1)
    assert (area_twice-1)//(MAX_LINE-1) == 8264
    assert len(periods) == len(set(q for q, _ in periods)) == 60
    ranked = []
    for q, h in periods:
        check_period(q, h)
        raw = matches = new = 0
        for row, col, bit in cells(q, starts):
            raw += 1
            matches += int(bool(baseline[row, col] & bit))
            if after[row, col] & bit:
                after[row, col] ^= bit
                new += 1
        assert raw <= max(MAX_LINE, 2+(area_twice-1)//h)
        ranked.append((matches, q, h, raw, new))
    ranked.sort(reverse=True)
    counts = np.bincount(after.ravel(), minlength=4)
    left = int(counts[1]+counts[2]+2*counts[3])
    incidences, _, _, raw, removed = map(sum, zip(*ranked))
    assert left+removed == 6_902_298
    print("Best (mask hits, prime, period, raw hits, new in prime order)", ranked[:8])
    print("Active primes, raw hits, surviving incidences, distinct removals, left",
          sum(r[0] > 0 for r in ranked), raw, incidences, removed, left)
    print("Remaining by sign", counts[1]+counts[3], counts[2]+counts[3])
    print("Mask digest", sha256(after).hexdigest())
    assert ranked[0][:4] == (2651, Q, 979, 6818)
    assert ranked[1][0] == 1675 and ranked[1][0] <= MAX_LINE
    assert (raw, incidences, removed, left) == (68_174, 24_254, 24_218, 6_878_080)
    assert sha256(after).hexdigest() == "49a8368d658cff9a097ceb112d148b0435d725d392becc29fd33320511ca5c23"
    return after


def replay(periods, expected):
    # Independently use the four roots of f and compute first-column
    # values from powers reduced by their guaranteed periods.
    after = survivor_mask()
    starts = list(first_columns())
    total = 0
    for q, h in periods:
        roots = [int(r) for r, _ in nmod_poly([1, 5, 15, 25, 25], q).roots()]
        assert len(set(roots)) == 4 and all(label(t) % q == 0 for t in roots)
        targets = defaultdict(list)
        shift = pow(2, -625, q)
        for r in roots:
            for col in range(WIDTH):
                targets[r].append((col, 1))
                targets[q-r].append((col, 2))
                r = r*shift % q

        def powers(base, start, n):
            out = [start]
            for _ in range(n-1):
                out.append(out[-1]*base % q)
            assert out[-1]*base % q == start
            return out

        twos = powers(pow(2, 625, q), 1, 10*h)
        fives = powers(pow(5, 625, q), pow(5, 312, q), 5*h)
        for row, (a, b) in enumerate(zip(starts, ROWS)):
            first = twos[a % (10*h)]*fives[b % (5*h)] % q
            for col, bit in targets.get(first, ()):
                total += 1
                after[row, col] &= 3-bit
    assert total == 68_174 and np.array_equal(after, expected)
    print("Root replay verified", total, "hits and all", after.size, "cells")


def packed_mask(after):
    groups = after.reshape(-1, 4)
    packed = groups @ np.array([1, 4, 16, 64], dtype=np.uint8)
    assert packed.nbytes == 2_085_760
    assert np.array_equal((packed[:, None] >> np.arange(0, 8, 2)) & 3, groups)
    return packed.tobytes()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    periods = scan()
    start = process_time()
    result = screen(periods)
    print("Join CPU seconds", process_time()-start)
    replay(periods, result)
    packed = packed_mask(result)
    print("Packed mask SHA-256", sha256(packed).hexdigest())
    output = Path(__file__).with_suffix(".bits")
    if output.exists():
        assert output.read_bytes() == packed
    else:
        with TemporaryDirectory(dir=output.parent) as folder:
            staging = Path(folder) / output.name
            staging.write_bytes(packed)
            staging.replace(output)
