"""Replay signed export and redraw on images encoded by the octet input roots."""

from io import BytesIO
from math import isqrt
from pathlib import Path
from random import Random
from struct import pack, pack_into, unpack, unpack_from
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gfn_byte_scale_transform import scales
from gfn_dither import TABLE, center, shift
from gfn_dither_device import initializer
from gfn_dither_export_oracle import expected, valid_images
from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_pair_boundary import COFACTORS, FIELDS, PRODUCT, R, SUBSET
from gfn_ring_interval_t4 import configuration
from gfn_scale_projection_exit import limit, redraw


ROOTS = tuple(scales())


def scaled_headers(point, base):
    payload = configuration(point).payload()
    plan = payload["gfn_pair_refresh_plan.h"]
    # The CRT reconstruction here uses the last six fields, not all eleven.
    factors = [R*pow(root*m, -1, q) % q
               for root, m, q in zip(ROOTS[5:], COFACTORS, SUBSET, strict=True)]
    adjustments = [initializer(center((incoming-base*h)*root, q)
                               for root, q in zip(ROOTS, FIELDS, strict=True))
                   for h in range(-2, 2) for incoming in range(-2, 3)]
    for label, values in (("factors[6]", factors), ("adjustment[20][11]", adjustments)):
        marker = label+" = "
        start = plan.index(marker)+len(marker)
        plan = plan[:start]+initializer(values)+plan[plan.index(";", start):]
    inverse = initializer(pow(root, -1, q) for root, q in zip(ROOTS, FIELDS, strict=True))
    export = _replace(payload["gfn_pair_export.cuh"],
                      "    constexpr I r = (I(1)<<32)%q;\n    constexpr I unscale = r*r%q;",
                      f"    constexpr I inverse[] = {inverse};\n    constexpr I unscale = inverse[j];")
    return {"gfn_pair_refresh.cuh": payload["gfn_pair_refresh.cuh"],
            "gfn_pair_refresh_plan.h": plan,
            "gfn_pair_export.cuh": export,
            "gfn_pair_export_plan.h": payload["gfn_pair_export_plan.h"]}


def fixture(folder, point, base):
    for name, text in scaled_headers(point, base).items():
        (folder/name).write_text(text)
    # Reuse the two halo kernels and corruption tests from the connected oracle.
    source = Path(__file__).with_name("gfn_projection_chain.cpp").read_text()
    header = source[source.index("#include <gfn_pair_export.cuh>"):source.index("// Input lanes")]
    start = source.index("template<U n>\nvoid redraw")
    end = source.index("template<U n>\nvoid replay")
    kernels = source[start:end]
    replay = """
template<U n>
void replay() {
    Image state(11*n);
    Draws draws(n);
    read(state);
    read(draws);
    const bool valid = stage<n>(state,false);
    std::putchar(valid);
    if (!valid) return;
    assert(stage<n>(state,true));
    redraw<n>(state,draws);
    write(state);
    assert(stage<n>(state,true));
}
"""
    code = header+kernels+replay+source[source.index("} // namespace", end):]
    s, d, _ = CASES[point]
    binary = folder/"check"
    run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", f"-DPACKED_D={d}ULL",
         f"-DGFN_BASE_SHIFT={s}", "-I", folder, "-x", "c++", "-", "-o", binary],
        input=code, text=True, check=True, cwd=folder, timeout=30)
    return binary


def image(digits):
    result = bytearray()
    for q, root in zip(FIELDS, ROOTS, strict=True):
        for i, digit in enumerate(digits):
            value = digit*root % q
            result.extend(pack("<i", value-q if value and i%2 else value))
    return result


def samples(n, base, rng):
    bound = limit(base)
    for digits in ([0]*n, [-1]+[0]*(n-1), [base//2]*n,
                   [rng.randrange(base) for _ in range(n)]):
        yield digits, [rng.randrange(TABLE) for _ in digits]
    if n == 256:
        for _, digits in valid_images(n, isqrt(base), bound):
            yield digits, [rng.randrange(TABLE) for _ in digits]
    # At draw zero these four digits send -2, -1, 0 and 1. The last
    # digit sends -2 across the negated wrap, providing incoming +2.
    edges = (-bound, -base//2, 0, bound)
    for first in edges:
        digits = [first]
        for prior in edges:
            digits.extend((prior, first))
        draws = [0]*len(digits)
        while len(digits)<n-1:
            draw = rng.randrange(TABLE)
            digits.append((-draw*base)//TABLE+rng.randint(-1, 1))
            draws.append(draw)
        yield digits+[-bound], draws+[0]


def damaged(n, base):
    clean = image([base//2]*n)
    for j, q in enumerate(FIELDS):
        offset = 4*(j*n+j*(n-1)//10)
        word, = unpack_from("<i", clean, offset)
        for replacement in ((word+1)%q, q, -q, -(1<<31), (1<<31)-1):
            broken = clean.copy()
            pack_into("<i", broken, offset, replacement)
            yield broken
    for value in (limit(base)+1, PRODUCT):
        for sign in (-1, 1):
            yield image([0]*(n-1)+[sign*value])


def check(binary, n, base, rng):
    tests = list(samples(n, base, rng))
    damaged_images = list(damaged(n, base))
    request = bytearray()
    for digits, draws in tests:
        request.append(n.bit_length()-1)
        request.extend(image(digits))
        request.extend(pack(f"<{n}H", *draws))
    for broken in damaged_images:
        request.append(n.bit_length()-1)
        request.extend(broken)
        request.extend(bytes(2*n))
    reply = BytesIO(run([binary], input=request, stdout=PIPE, check=True, timeout=10).stdout)
    slots = set()
    for digits, draws in tests:
        assert reply.read(1) == b"\1"
        assert reply.read(48*n) == expected(digits, isqrt(base))
        outgoing = [redraw(x, u, base) for x, u in zip(digits, draws, strict=True)]
        incoming = shift(outgoing)
        slots.update(zip(outgoing, incoming, strict=True))
        refreshed = [x-base*h+prev for x, h, prev in zip(digits, outgoing, incoming, strict=True)]
        assert max(map(abs, refreshed)) <= limit(base)
        for q, root in zip(FIELDS, ROOTS, strict=True):
            words = unpack(f"<{n}i", reply.read(4*n))
            assert all(-q < w < q and (w-root*x)%q == 0
                       for w, x in zip(words, refreshed, strict=True))
        assert reply.read(48*n) == expected(refreshed, isqrt(base))
    assert reply.read() == bytes(len(damaged_images))
    assert slots == {(h, prev) for h in range(-2, 2) for prev in range(-2, 3)}
    print("Ring, redraw digits, slots, exports, restored mutations, rejected images",
          n, n*len(tests), len(slots), 2*len(tests), 6*len(tests), len(damaged_images))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable boundary checks")
    rng = Random(20261221358)
    for case in ("four", "one"):
        shift_bits, odd, _ = CASES[case]
        radix = (odd << shift_bits)**4
        print("Point", case, flush=True)
        with TemporaryDirectory() as directory:
            program = fixture(Path(directory), case, radix)
            for length in (32, 256):
                check(program, length, radix, rng)
