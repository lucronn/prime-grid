"""Compare early bitmap rejection rules on recorded fourth-power lookup tags."""

from array import array
from hashlib import sha256
from math import expm1, fsum, log1p, prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import numpy as np

import gfn_family_four_roots as roots
import gfn_family_four_wave as wave
from gfn_five_sources import _replace


SIDE = wave.graph.SIDE
BUCKETS = 1024
SPAN = 1 << 22
LAYOUTS = ((32,), (16, 16), (8, 8, 16), (8, 8, 8, 8))
TARGET = LAYOUTS[2]
CAPTURE = r"""
#define FOUR_WAVE_SERIAL
#include "gfn_family_four_wave.cuh"
#include <cstdio>
using namespace four_wave;

int main() {
    Plan plan;
    if (std::fread(&plan,sizeof(plan),1,stdin)!=1) return 2;
    blockIdx.x = 0;
    W t;
    while (std::fread(&t,sizeof(t),1,stdin)==1) {
        Output out{};
        Hit hits[4]{};
        screen<320>(&t,&plan,20,&out,hits,4,0,nullptr);
        if (out.errors || out.hits) return 3;
        if (std::fwrite(capture,sizeof(capture),1,stdout)!=1) return 4;
        if (std::fwrite(&out.checks,sizeof(out.checks),1,stdout)!=1) return 5;
    }
    return std::feof(stdin) && !std::fflush(stdout) ? 0 : 6;
}
"""


def filtered(source):
    source = _replace(source, "struct Table {", """__device__ __forceinline__ U signature(U value) {
    return (1u << ((value>>19)&7)) | (0x100u << ((value>>16)&7))
           | (0x10000u << ((value>>12)&15));
}

struct Table {""")
    source = _replace(source, "atomicOr(bitmap+h,1u<<((value>>17)&31));",
                      "atomicOr(bitmap+h,signature(value));")
    source = _replace(source,
                      "const U low = 1u<<((lo>>17)&31), high_bit = 1u<<((r>>17)&31);",
                      """// A zero mask admits both lists across a 4096-cell boundary.
        const U required = (r&4095u)<12u ? 0u : signature(r);""")
    return _replace(source, """            const U bits = pass ? low : high_bit | (first==last ? low : 0u);
            if (!(bitmap[h]&bits)) continue;""",
                    "            if ((bitmap[h]&required)!=required) continue;")


def model(layout):
    """Expected admissions, links and sum of per-pass maxima, independent lanes."""
    probability = (1-1/BUCKETS)**SIDE
    first, second = [], []
    for size in range(SIDE+1):
        normal = prod(1-(1-1/width)**size for width in layout)
        if layout == (32,):
            either = 1-(1-2/32)**size
            first.append(probability*(normal+(either-normal)*31*12/SPAN))
            second.append(probability*12/SPAN*normal)
        else:
            bypass = 12*prod(layout)/SPAN
            first.append(probability*(normal+(1-normal)*bypass))
            second.append(probability*12/SPAN)
        probability *= (SIDE-size)/((size+1)*(BUCKETS-1))
        if not probability:
            break

    def expected_max(weights):
        tail = result = 0.0
        for mass in weights[:0:-1]:
            tail += mass
            result += -expm1(32*log1p(-tail))
        return result

    return (fsum(first)+fsum(second),
            fsum(d*(a+b) for d, (a,b) in enumerate(zip(first, second, strict=True))),
            expected_max(first)+expected_max(second))


def signature(value, layout):
    # Mixed radix extraction independent of the CUDA shift constants.
    bits = np.zeros_like(value)
    span, base = SPAN, 0
    for width in layout:
        span //= width
        bits |= np.uint32(1) << (base+value//span % width)
        base += width
    assert base == 32
    return bits


def admitted(bitmap, query, layout):
    low = query-np.uint32(12)
    last, first = query//SPAN, low//SPAN
    required = signature(query, layout)
    if layout == (32,):
        other = signature(low, layout)
        bits = required | np.where(last == first, other, np.uint32(0))
        return (bitmap[last] & bits) != 0, (first != last) & ((bitmap[first] & other) != 0)
    edge = query % (SPAN//prod(layout)) < 12
    return edge | ((bitmap[last] & required) == required), first != last


def edge_checks():
    # Every prefix within one bucket, including the last bucket and wrap,
    # combined with every possible rounding and exact interval displacement.
    prefixes = np.arange(1 << 10, dtype=np.uint32) << 12
    for offset in (0, 4, 8, 12, 4084, 4088, 4092):
        saved = prefixes+np.uint32(2**32-SPAN+offset)
        for delta in range(13):
            r = saved+np.uint32(delta)
            for low in range(4):
                stored = signature(saved+np.uint32(low), TARGET)
                requested = signature(r, TARGET)
                assert np.all((r % 4096 < 12) | (stored == requested))
    # Broken boundary handling skips both an ordinary edge and unsigned wrap.
    left = np.array([4092, 2**32-4, 2**32-1, 4099], dtype=np.uint32)
    query = np.array([4096, 0, 8, 4096], dtype=np.uint32)
    assert np.all(query-(left & np.uint32(0xfffffffc)) <= 12)
    assert (signature(left, TARGET) != signature(query, TARGET)).tolist() == [True]*3+[False]
    # Three separate stored values can fill a signature without a matching row.
    left = np.array([0x11000, 0x81000, 0x90000], dtype=np.uint32)
    query = np.array([12], dtype=np.uint32)
    bitmap = np.zeros(BUCKETS, dtype=np.uint32)
    bitmap[0] = np.bitwise_or.reduce(signature(left, TARGET))
    assert admitted(bitmap, query, TARGET)[0][0] and np.all(query-left > 12)
    assert not admitted(bitmap & np.uint32(0xffff), query, TARGET)[0][0]
    print("Checked rounded prefixes, crossing and wrap, broken masks and mixed collisions")


def capture(folder, sources, plan):
    for name, body in sources.items():
        (folder/name).write_text(body)
    source = _replace(sources[wave.HEADER_WAVE.name], "struct Plan {",
                      "U capture[2*side];\nstruct Plan {")
    source = _replace(source, "if (axis==0) table.insert(i,value);",
                      "capture[rank] = axis ? 0u-value : value;\n"
                      "            if (axis==0) table.insert(i,value);")
    (folder/wave.HEADER_WAVE.name).write_text(source)
    exe = roots.compile_host(folder, "capture", CAPTURE)
    starts = list(dict.fromkeys(start for panel, start, _ in roots.schedule() if panel >= 8))
    assert len(starts) == 64
    positions = array("Q", (wave.passing(start,24)[1][0] for start in starts))
    result = run([exe], input=plan+positions.tobytes(), stdout=PIPE, check=True, timeout=30)
    print("64 synthetic samples, raw tags and check counts SHA-256", sha256(result.stdout).hexdigest())
    rows = np.frombuffer(result.stdout, dtype=[("left", "<u4", SIDE), ("query", "<u4", SIDE),
                                               ("checks", "<u8")])
    assert len(rows) == len(positions)
    return rows


def measure(row):
    left, query, checks = row
    bucket = left//SPAN
    size = np.bincount(bucket, minlength=BUCKETS)
    last = query//SPAN
    first = (query-np.uint32(12))//SPAN
    # Count near tags independently by sorted range searches on a doubled circle.
    saved = np.sort(left.astype(np.int64)//4*4)
    keys = np.concatenate((saved-2**32, saved))
    r = query.astype(np.int64)
    begin = np.searchsorted(keys, r-12)
    pivot = np.searchsorted(keys, np.maximum(r-12, r//SPAN*SPAN))
    end = np.searchsorted(keys, r, side="right")
    assert (end-begin).sum() == checks
    result = []
    for layout in LAYOUTS:
        bitmap = np.zeros(BUCKETS, dtype=np.uint32)
        np.bitwise_or.at(bitmap, bucket, signature(left, layout))
        high, low = admitted(bitmap, query, layout)
        assert np.all(high | (end == pivot)) and np.all(low | (pivot == begin))
        reads = links = 0
        for counts in (size[last]*high, size[first]*low):
            reads += counts.sum()
            links += np.maximum.reduceat(counts, np.arange(0,SIDE,32)).sum()
        result.append((high.sum(), low.sum(), reads, links))
    return result


def evaluate(rows):
    counts = np.array([measure(row) for row in rows])
    print("Samples, probes and exact checks", len(rows), SIDE*len(rows), rows["checks"].sum())
    for name, group in (("8-9", counts[:32]), ("10-11", counts[32:]), ("all", counts)):
        totals = group.sum(axis=0)
        for n, (high, low, reads, maximum) in enumerate(totals, 1):
            print("Panels, bits, first and second admissions, links, summed maxima, reduction",
                  name, n, high, low, reads, maximum, 1-maximum/totals[0,3])
        assert 4*totals[2,3] <= 3*totals[0,3]


def main():
    if not __debug__:
        raise RuntimeError("Enable arithmetic and gate checks")
    for layout in LAYOUTS:
        print("Uniform, bitmap admissions and reads per query, maximum per warp",
              layout, *model(layout))
    edge_checks()
    data = wave.configuration(0).payload()
    assert wave.manifest(data) == wave.PRIMARY
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        plan, x, y = wave.graph.build(folder)
        wave.graph.damage_checks(plan,x,y)
        sources = wave.headers(data, fast=True)
        evaluate(capture(folder, sources, plan))
        sources[wave.HEADER_WAVE.name] = filtered(sources[wave.HEADER_WAVE.name])
        binary = wave.prepare(folder, sources)
        wave.replay(binary, plan, x, y)


if __name__ == "__main__":
    main()
