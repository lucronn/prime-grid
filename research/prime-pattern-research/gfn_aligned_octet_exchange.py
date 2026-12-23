"""Exercise the actual one-source packed exchange on signed coefficient tags."""

from itertools import islice
from math import gcd
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_ring import FiveField, ROOT, pack, prepare, ring, survivor_examples
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_ring_banks import offsets, wavefronts
from gfn_ring_indices import SIZE


def slots():
    used = set()
    for warp in range(16):
        row = set(range(33*warp, 33*warp+33))
        assert not used.intersection(row)
        used.update(row)
        last = 33*warp
        for tile in range(128):
            put, get = offsets(warp, tile)
            assert set(put+get) == row and last not in put
            assert get == [last]+put[:-1] and len(set(put)) == 32
            last = put[-1]
            for addresses in (put, get):
                for width in (1, 2, 4):
                    assert wavefronts(addresses, width) == width
    assert used == set(range(528))
    print("Unique shared slots, checked windows", len(used), 16*128*2*3)


def build(folder, plans):
    prepare(folder, plans, True)
    code = pack(ring(1), 1)
    start = code.index("namespace ring {")
    stop = code.index("template<int A>\n__global__ void")
    host = code[start:stop] + "\n} // namespace ring\n"
    host = _replace(host, "using pair_transform::Bank;", "")
    host = _replace(host, "constexpr int fields = pair_transform::fields;",
                    "constexpr int fields = dither_carry::fields;")
    host = _replace(host, " && length == pair_transform::size", "")
    emit = "    dither_carry::emit_at<A>"
    host = _replace(host, emit, "    fixture::verify(index,prev,previous,z);\n"+emit)
    (folder / "host_ring.h").write_text(host)
    seed = code[code.index("edge_slope = a.carry.hi"):].split("\n            }", 1)[0]
    fixture = (ROOT / "gfn_aligned_octet_exchange.h").read_text()
    p = plans[0]
    unit = 495*p.q//(1000*SIZE)
    assert gcd(unit, p.q) == 1 and gcd(1054597, SIZE) == 1
    assert all(q > 2*SIZE for q in p.fields)
    scales = [unit*s % q for s, q in zip(p.scale, p.fields, strict=True)]
    fixture = _replace(fixture, "TAG_SCALES", initializer(scales))
    fixture = _replace(fixture, "LOAD_EDGES", seed)
    src = folder / "exchange.cpp"
    src.write_text(fixture)
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         src, "-o", folder / "exchange"], timeout=30, check=True)
    run([folder / "exchange"], check=True, timeout=30)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    slots()
    with TemporaryDirectory() as temp:
        for group, denominator in islice(survivor_examples(), 2):
            build(Path(temp), [FiveField(group, denominator, a) for a in (1, 3)])
