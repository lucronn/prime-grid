"""Compare low-word signed tags with an affine hash on the actual half-power graph."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from struct import pack
from subprocess import run
from tempfile import TemporaryDirectory

import gmpy2 as mp
import numpy as np

import gfn_group_seeds as grouped
from gfn_discovery_sign_adaptive import positions
from gfn_discovery_sign_price import host_source


ROOT = Path(__file__).resolve().parent
WORD = 2**32
SELECTION = 1536


def tag(x, q):
    return (x*(q-x) % WORD)//2


def controls():
    partitions = 0
    for bits in range(1, 10):
        width = 1 << bits
        for q in range(1, width, 2):
            classes = {}
            for x in range(width):
                key = (x*(q-x) % width)//2
                classes.setdefault(key, []).append(x)
            assert len(classes) == width//2
            assert all(len(c) == 2 and sum(c) % width == q for c in classes.values())
            partitions += 1

    q = 1+(19 << 74)
    a = (1 << 46)+5
    assert tag(a, q) != tag(a+q, q)
    assert tag(a, q) == tag(a+WORD, q) and a+WORD != q-a
    assert tag(2, q) == 2**31-1
    left = [a, q-a, a, a+WORD, 2]
    right = [a, q-2]
    hits, count, checks, _ = grouped.walk(
        [tag(x, q) for x in left], [tag(y, q) for y in right],
        lambda i, j: left[i] in (right[j], q-right[j]), 8)
    assert count == 4 and checks == 5
    assert set(hits) == {(0, 0), (1, 0), (2, 0), (4, 1)}
    print("Exhaustive odd-modulus partitions, planted hits, checks", partitions, count, checks)


def replay(jobs, plan):
    """Use the same half powers but keep unfolded, canonical Montgomery words."""
    header = host_source().split("} // namespace grouped")[0]
    old = "const bool negate = folded ? (value & 1) : right;"
    assert header.count(old) == 1
    header = header.replace(old, "const bool negate = false;")+"} // namespace grouped\n"
    payload = plan+pack("<16I", *grouped.trial.parameters())
    payload += b"".join(pack("<Q", k)+root.to_bytes(16, "little") for k, root in jobs)
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"compare"
        (Path(folder)/"signed_wave.h").write_text(header)
        run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined",
             "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
             ROOT/"gfn_discovery_sign_tag.cpp", "-o", binary], check=True, timeout=25)
        data = run([binary], input=payload, stdout=-1, check=True, timeout=20).stdout
    assert len(data) == len(jobs)*48
    print("Little-endian position, arm, statistic SHA256", sha256(data).hexdigest())
    return np.frombuffer(data, dtype="<u4").reshape(-1, 2, 6)


def independent(job, x, y, stats):
    k, root = job
    q = (k << 24)+1
    power = 1 << 22
    keys = [int(mp.powmod(v, power, q))*(1 << 87) % q for v in x]
    keys += [int(mp.powmod(16*v, -power, q))*root % q for v in y]
    low = [tag(v, q) for v in keys]
    affine = grouped.tags(k, [q-v if v & 1 else v for v in keys])
    for tags, record in zip((low, affine), stats, strict=True):
        left, right = tags[:2400], tags[2400:]
        def confirm(i, j):
            return pow(16*x[i]*y[j], 1 << 23, q) == q-1

        _, count, checks, walked = grouped.walk(left, right, confirm, 4096)
        lengths = Counter(v % 2048 for v in left)
        probes = [lengths[v % 2048] for v in right]
        warps = sum(max(probes[j:j+32]) for j in range(0, 2400, 32))
        assert record.tolist() == [walked, checks, count, max(lengths.values()), len(lengths), warps]


def comparison(panel):
    sums = panel.sum(axis=0)
    maxima = panel.max(axis=0)
    print("Positions", len(panel), "sums, maxima per arm (links, checks, hits, depth, occupied, warp)")
    for total, peak in zip(sums, maxima, strict=True):
        print(total.tolist(), peak.tolist())
    assert sums[0, 2] == sums[1, 2]
    assert sums[0, 0]*100 < sums[1, 0]*102 and maxima[0, 3] <= 20
    assert sums[0, 1]*100 < 4*len(panel)
    print("Ratios links, warp steps", *(round(sums[0, i]/sums[1, i], 8) for i in (0, 5)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all validation")
    controls()
    sample = positions()[:SELECTION]
    schedule, _, left, right = grouped.schedule()
    results = replay(sample, schedule)
    for i in (0, 1023, 1024, SELECTION-1):
        independent(sample[i], left, right, results[i])
    comparison(results[:1024])
    comparison(results[1024:])
