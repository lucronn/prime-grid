"""Signed parity-free refresh and independently checked export for the paired square."""

from fractions import Fraction as F
from io import BytesIO
from math import prod
from pathlib import Path
from random import Random
from struct import pack, pack_into, unpack, unpack_from
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gfn_dither import DELTA, TABLE, center, nearest
from gfn_dither_device import initializer
from gfn_dither_export import wide
from gfn_dither_export_oracle import expected, valid_images
from gfn_five_sources import _replace
from gfn_packed_schedule import AXES
from gfn_pair_envelope import FIELDS, LARGE, R, SMALL


ROOT = Path(__file__).resolve().parent
SUBSET = FIELDS[5:]
PRODUCT = prod(SUBSET)
COFACTORS = tuple(PRODUCT//q for q in SUBSET)
SCALE = 1 << 52


def bounds():
    # For a centered CRT weight t, replacing t/q by t/2^30 costs
    # at most |q-2^30|/2^31. Even an arbitrary combination rounds
    # to a quotient of magnitude at most three.
    assert len(SUBSET) == 6 and 3*max(FIELDS) < R
    assert all((q-1) % (1 << 16) == 0 for q in FIELDS)
    mass = sum(q//2 for q in SUBSET)
    limit = LARGE+(LARGE >> 19)+64002
    error = sum(F(abs((1 << 30)-q), 1 << 31) for q in SUBSET)
    assert error+F(limit, PRODUCT) < F(161, 1000)
    assert mass < 7*(1 << 29)
    # The old digit is the new X. Allow for the omitted predecessor
    # X/C² in addition to the rounding of all seven projections.
    projection = F(mass+3, 2*SCALE)
    assert projection+F(limit, SMALL**2) < DELTA
    assert DELTA+F(64002, SMALL)+projection < F(1, TABLE)
    # Multiplication by a signed word of magnitude below q followed
    # by Montgomery reduction fits (-q,q). Centered refresh offsets
    # added to the original signed word fit in int32 before reduction.
    assert all(F(q*q, R)+F(q, 2) < q and q+q//2 < R//2 for q in FIELDS)


def refresh_plan(d, *, shift=8):
    base = (d << shift)**4
    factors = [R**3*pow(m, -1, q) % q for m, q in zip(COFACTORS, SUBSET, strict=True)]
    projection = [nearest(m*SCALE, base) for m in COFACTORS]
    assert max(projection) < 1 << 64
    product = nearest(PRODUCT*SCALE, base) % (1 << 64)
    inverse = [pow(R**2, -1, q) for q in FIELDS]
    adjustments = []
    for h in range(-2, 2):
        for incoming in range(-2, 3):
            adjustments.append(initializer(center((incoming-base*h)*v, q)
                                           for v, q in zip(inverse, FIELDS, strict=True)))
    return f"""#pragma once
static_assert(PACKED_D == {d}u, "wrong signed refresh base");
DITHER_REFRESH_DATA U primes[11] = {initializer(FIELDS)};
DITHER_REFRESH_DATA U factors[6] = {initializer(factors)};
DITHER_REFRESH_DATA W projection[6] = {initializer(projection)};
DITHER_REFRESH_DATA W product_projection = {product}ULL;
DITHER_REFRESH_DATA S adjustment[20][11] = {initializer(adjustments)};
"""


def export_plan(d, *, shift=8):
    # The exported radix is the square root of the signed digit base.
    c = (d << shift)**2
    weights = [q//2 for q in SUBSET]+[3]
    assert c < 1 << 80 and 3*c*c < PRODUCT
    # Rounding the estimate costs another half unit, leaving <1.5 units
    # of total error. One signed correction suffices even on ties.
    assert sum(weights) < 1 << 32
    code = [f'static_assert(PACKED_D == {d}u, "wrong signed export base");',
            'EXPORT_INLINE Split combine(const int* weights) {', '    Split parts;']
    low = high = estimate = 0
    for j, m in enumerate((*COFACTORS, PRODUCT)):
        b = nearest(m, c)
        a = m-b*c
        fixed = nearest(a*(1 << 31), c)
        low += weights[j]*abs(a)
        high += weights[j]*abs(b)
        estimate += weights[j]*abs(fixed)
        code.extend([f"    parts.low += {wide(a)}*weights[{j}];",
                     f"    parts.high += {wide(b)}*weights[{j}];",
                     f"    parts.estimate += {fixed}LL*weights[{j}];"])
    assert low < 1 << 112 and high < 1 << 106 and estimate+(1 << 30) < 1 << 62
    return "\n".join([*code, "    return parts;", "}", ""])


def refresh_source():
    src = (ROOT/"gfn_dither_refresh.cuh").read_text()
    src = _replace(src, "const W product = W(x)*factor;", "const I product = I(S(x))*factor;")
    src = _replace(src, """    // q < 2^30 and x,factor < q bound the raw value in (-q/2,3q/4).
    return weight > S(q/2) ? weight-S(q) : weight;""",
                   """    if (weight > S(q/2)) return weight-S(q);
    if (weight < -S(q/2)) return weight+S(q);
    return weight;""")
    src = _replace(src, "< .235", "< .161")
    src = _replace(src, "words[j+2], primes[j+2]", "words[j+5], primes[j+5]")
    src = _replace(src, "next[i] = uint8_t(parity[i] ^ (U(incoming)&1));",
                   "(void)parity;\n    (void)next;")
    return _replace(src, """        // Add (incoming-B*h)/R^2 in one field. Both addends are canonical.
        const U value = words[j]+adjustment[slot][j];
        output[j*N+i] = value < primes[j] ? value : value-primes[j];""",
                    """        const S q = S(primes[j]);
        S value = S(words[j])+adjustment[slot][j];
        if (value >= q) value -= q;
        if (value <= -q) value += q;
        output[j*N+i] = U(value);""")


def export_source():
    src = (ROOT/"gfn_dither_export.cuh").read_text()
    start = src.index("constexpr U narrow[]")
    src = src[:start]+f"constexpr U narrow[] = {initializer(FIELDS)};\n"+src[src.index("constexpr U threads"):]
    src = _replace(src, "dither_refresh::primes[j+2]", "dither_refresh::primes[j+5]")
    src = _replace(src, "const U word = src[(j+2)*N];",
                   "const int32_t word = int32_t(src[(j+5)*N]);\n"
                   "        const bool valid = word > -int32_t(q) && word < int32_t(q);")
    src = _replace(src, "word < q ? word : 0", "valid ? U(word) : 0")
    src = _replace(src, "+ 46000", "+ 64002")
    src = _replace(src, "+46000", "+64002")
    src = _replace(src, """    const I word = src[j*N];
    if (word>=q || word*unscale%q""",
                   """    const I word = int32_t(src[j*N]);
    if (word <= -q || word >= q) return false;
    const I canonical = word < 0 ? word+q : word;
    if (canonical*unscale%q""")
    return _replace(src, "return parity[i] == (U(u)&1) && in_range(u,v)",
                    "(void)parity;\n    return in_range(u,v)")


def sources(d: int) -> dict[str, str]:
    """Generate the signed boundary headers for an isolated packed build."""
    if type(d) is not int or d not in AXES:
        raise ValueError("expected a packed test point")
    bounds()
    return {"gfn_dither_refresh.cuh": refresh_source(),
            "gfn_dither_export.cuh": export_source(),
            "gfn_refresh_plan.h": refresh_plan(d),
            "gfn_export_plan.h": export_plan(d)}


def image(digits):
    data = bytearray()
    for q in FIELDS:
        scale = pow(R**2, -1, q)
        for i, x in enumerate(digits):
            y = x*scale % q
            data.extend(pack("<i", y-q if y and i % 2 else y))
    return data


def controls(binary, d):
    n = 256
    c = (d << 8)**2
    base = c*c
    limit = base+(base >> 19)+64002
    rng = Random(20261222193)
    tests = []
    for _, digits in valid_images(n, c, limit):
        tests.append((digits, [rng.randrange(TABLE) for _ in digits]))
    extremes = [-limit, -base//2, 0, limit]
    for first in extremes:
        digits = [rng.randint(-limit, limit) for _ in range(n)]
        draws = [rng.randrange(TABLE) for _ in digits]
        digits[0], digits[-1] = first, -limit
        draws[0] = draws[-1] = 0
        for j in range(16):
            i = 2*j+1
            digits[i:i+2] = extremes[j//4], extremes[j%4]
            draws[i:i+2] = [0, 0]
        # Signed input words include 1-q and q-1. Probe both sides of
        # exact floor boundaries where a projection may change the floor.
        digits[33:35] = [R**2, -R**2]
        for i in range(35, n-1):
            digits[i] = -draws[i]*(base//TABLE)+rng.choice((-1, 0, 1))
        tests.append((digits, draws))
    request = bytearray()
    for digits, draws in tests:
        request.extend(image(digits))
        request.extend(pack(f"<{n}H", *draws))
    damaged = []
    clean = image(tests[-1][0])
    for j, q in enumerate(FIELDS):
        position = 4*(j*n+j*(n-1)//10)
        word, = unpack_from("<i", clean, position)
        for replacement in ((word+1) % q, q, -q, -(1 << 31), (1 << 31)-1):
            broken = clean.copy()
            pack_into("<i", broken, position, replacement)
            damaged.append(broken)
    for x in (limit+1, -limit-1, PRODUCT, -PRODUCT):
        damaged.append(image([0]*(n-1)+[x]))
    for broken in damaged:
        request.extend(broken)
        request.extend(bytes(2*n))
    result = run([binary], input=request, stdout=PIPE, check=True, timeout=10)
    reply = BytesIO(result.stdout)
    slots = set()
    changes = 0
    for digits, draws in tests:
        assert reply.read(1) == b"\1"
        assert reply.read(48*n) == expected(digits, c)
        outgoing = unpack(f"<{n}i", reply.read(4*n))
        refreshed = []
        for i, (x, u, h) in enumerate(zip(digits, draws, outgoing, strict=True)):
            exact = x+u*(base//TABLE)
            assert -(base >> 19) < exact-base*h < base+(base >> 19)
            changes += h != exact//base
            prev = outgoing[i-1] if i else -outgoing[-1]
            slots.add((h, prev))
            refreshed.append(x-base*h+prev)
        assert max(map(abs, refreshed)) <= limit
        for q in FIELDS:
            words = unpack(f"<{n}i", reply.read(4*n))
            assert all(-q < w < q and (w*R**2-x) % q == 0
                       for x, w in zip(refreshed, words, strict=True))
        assert reply.read(48*n) == expected(refreshed, c)
    assert reply.read() == bytes(len(damaged))
    assert changes and len(slots) == 20
    print("D, refresh digits, adjustment slots, changed floors, rejected images",
          d, n*len(tests), len(slots), changes, len(damaged))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed boundary checks")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        binary = folder/"boundary"
        for d in AXES:
            for name, text in sources(d).items():
                (folder/name).write_text(text)
            run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                 "-fsanitize=undefined", "-fno-sanitize-recover=all", f"-DPACKED_D={d}u",
                 "-I", folder, ROOT/"gfn_pair_boundary_test.cpp", "-o", binary],
                check=True, timeout=25)
            controls(binary, d)
