"""Range and arithmetic checks for centered forward columns at the packed roots."""

from functools import cache
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_skip_bank as bank
from gfn_five_sources import _replace
from gfn_skip_compact_sets import dictionary, labels
from gfn_skip_front_map import COMPILER
from gfn_skip_layers import FIELDS, K, R, layers


@cache
def errors(q, base):
    bank = dictionary(q)
    return tuple(tuple(abs(R*bank[index][0]-q*bank[index][1])
                       for index in labels(base, row, False)) for row in range(base))


def step(q, bound, residual, depth, mask):
    """Range of either signed output. Corrected depths have odd global index."""
    e = bound*residual
    rounded = (q*(R//2)+e)//R
    if not depth%2:
        return bound+rounded
    if mask & (1 << (depth//2)):
        return K//2+2*abs(q-K)+rounded
    return q+max(q-K, 2*(K-q))+(e+R-1)//R


def walk(q, mask, *, uniform=False):
    # Each of the two stride groups receives the largest earlier bound.
    peaks = [layers(q, False)[1]]
    for base, first in ((2, 1), (32, 5)):
        rows = errors(q, base)
        values = [[peaks[-1]] for _ in rows]
        for level in range(4):
            width = 1 << level
            for row, residuals in zip(values, rows, strict=True):
                for k in range(width, 2*width):
                    residual = q//2 if uniform else residuals[k]
                    row.append(step(q, row[k//2], residual, first+level, mask))
            peaks.append(max(max(row[width:]) for row in values))
    # Keep the original biased depths in the middle and use worst-case roots.
    for depth in range(9, 18):
        peaks.append(step(q, peaks[-1], q//2, depth, 0))
    return peaks


def ranges():
    actual = []
    for mask in reversed(range(16)):
        peaks = [walk(q, mask) for q in FIELDS]
        failures = [(q//(1 << 19), max(row), row.index(max(row)))
                    for q, row in zip(FIELDS, peaks, strict=True) if max(row) >= R//2]
        worst = max(max(row) for row in peaks)
        if not failures:
            actual.append(mask)
        print(f"{mask:04b}", worst, "end column", max(row[8] for row in peaks), failures)
    assert len(actual) == 16
    for q in FIELDS:
        assert walk(q, 0, uniform=True) == layers(q, False)[1:]
        assert walk(q, 15)[-1] <= layers(q, False)[-1]
    print("Uniform bound failures", [(q, max(walk(q, 15, uniform=True))) for q in FIELDS
                                    if max(walk(q, 15, uniform=True)) >= R//2])
    print("Best options", [mask for mask in actual if mask.bit_count() == max(m.bit_count() for m in actual)])
    print("Physical maxima after each depth", *map(max, zip(*(walk(q, 15) for q in FIELDS))))


def install(source):
    """Center the plain and weighted words only at global column depths 1, 3, 5, 7."""
    old = "    else split(a,b,w,q,nq,!direct && reverse,skip_forward);"
    assert source.count(old) == 2
    return source.replace(old, """    else if constexpr ((Base==2 || Base==32) && !skip_forward) {
        S& plain = (!direct && reverse) ? b : a;
        plain = half_fold(plain,nq);
        split(a,b,w,q,nq,!direct && reverse,true);
    } else split(a,b,w,q,nq,!direct && reverse,skip_forward);""")


def sources(point):
    data = bank.sources("packed", point)
    key = bank.front.LAYOUT
    data[key] = install(data[key])
    return data


def host(point):
    data = bank.sources("packed", point)
    layout = bank.front.LAYOUT
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for key, source in data.items():
            (folder/key).write_text(source)
        data[layout] = install(data[layout])
        trial = _replace(data[layout], "namespace pair_transform {", "namespace centered {")
        (folder/"centered.cuh").write_text(trial)
        rows = []
        for q in FIELDS:
            limits = walk(q, 15)
            assert limits[4] <= layers(q, False)[5]
            rows.append(f"{{{q},{limits[0]},{limits[4]},{limits[8]}}}")
        (folder/"bounds.h").write_text(",\n".join(rows))
        binary = folder/"columns"
        run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
            check=True, timeout=25)
        run([binary], check=True, timeout=10)
    print(point, bank.moved.fingerprint(data))


def placement():
    """Count the incremental benefit of one fewer visit at each forward site."""
    from dataclasses import replace

    from gfn_skip_bank_critical import PACKED_MIDDLE, packed
    from gfn_skip_direct_critical import compare
    from gfn_skip_weave_critical import aggregate

    work = packed()
    print("Forward sites, path, % aggregate, path, paired min/max, wins/losses")
    for sites in (8, 16, 24, 32):
        # The first group precedes the transpose and release, the second follows.
        cost = 16*sites
        trial = replace(work, forward=[v-cost for v in work.forward],
                        read=tuple(v-cost//2 for v in work.read))
        assert aggregate(work)-aggregate(trial) == 45_056*sites
        compare(sites, work, trial, PACKED_MIDDLE, PACKED_MIDDLE)


if __name__ == "__main__":
    ranges()
    placement()
    for name in ("one", "four"):
        host(name)
