"""Generate checked conversion weights for the two timed parity layouts."""

from math import prod

from gfn_aligned_octet_boundary import REPLAY
from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_kernel import plan as first
from gfn_dither_device import initializer


TABLES = "gfn_discovery_boundary_tables.h"
HEADER = """#pragma once
namespace boundary {
struct Lift {
    int inverse[6], reciprocal[6], low[7];
    int columns[6][7], mirror[6][7], project[11][7];
};
struct Plan {
    int d, fields[11], scales[11], ordinary[12];
    int factor[5], correction[6], publish[12][6], shifted[6][6];
    int radix[6], base_mod[11], divide[11];
    Lift forward, reverse;
};
"""
BASE = 1 << 30


def limbs(value):
    assert 0 <= value < BASE**6
    return [(value >> (30 * j)) % BASE for j in range(6)]


def matrix(rows):
    return initializer(initializer(row) for row in rows)


def lift(moduli, other, fields, p, *, scaled=False):
    product = prod(moduli)
    weights = [product // q for q in moduli] + [product]
    inverse = [pow(w, -1, q) for w, q in zip(weights[:6], moduli, strict=True)]
    reciprocal = [((1 << 46) + q // 2) // q for q in moduli]
    mass = sum(q // 2 for q in moduli)
    # A correct x gives a unique nearest lift. Bound the approximation
    # separately for each half, including the smaller last six primes.
    assert 100 * (p.radix + 2**24) < product
    assert 1000 * mass < 1 << 47
    assert sum((q // 2) * w for q, w in zip(moduli, reciprocal, strict=True)) < 1 << 48
    assert (mass + 16) * (BASE + 2) < 1 << 63
    columns = list(zip(*(limbs(w) for w in weights), strict=True))
    low_modulus = 2 if scaled else 2 * p.d
    return initializer([
        initializer(inverse), initializer(reciprocal), initializer(w % low_modulus for w in weights),
        matrix(columns), matrix([[w % q for w in weights] for q in other]),
        matrix([[w % q for w in weights] for q in fields]),
    ])


def parameters(p, *, scaled=False):
    # For a scaled checkpoint, the wide planes store the compact digit
    # itself. The verifier accounts for S/C separately. The redraw still
    # uses the physical radix, which need not be a multiple of S.
    multiplier = 1 if scaled else p.d
    fields = [q for q, *_ in p.fields]
    scales = [s for _, _, _, s in p.fields]
    parts = [p.s // q for q in fields[:5]]
    factors = [pow(parts[j] * scales[j], -1, fields[j]) for j in range(5)]
    q = fields[5]
    correction = [(-w * pow(p.s, -1, q)) % q for w in parts]
    correction.append(pow(p.s * scales[5], -1, q))
    publish = [[w * multiplier % q for w in [*parts, p.s]] for q in REPLAY]
    last = p.s << 16 if scaled else p.s
    shifted = list(zip(*(limbs(w << 16) for w in parts), limbs(last), strict=True))
    mass = sum(q // 2 for q in fields[:5])
    assert sum(abs(q - BASE) for q in fields[:5]) + 10 < BASE
    assert max(fields) < 1 << 31 and max(REPLAY) < BASE
    assert (mass + (1 << 31)) * max(fields) < 1 << 63
    assert (2 * p.radix << 16) < BASE**6 and p.radix % 2 == 0
    assert prod(fields[:5]) == p.s
    if scaled:
        # Six centered compact terms, even on malformed input, plus
        # the signed draw times a radix column and the previous carry.
        assert (mass + fields[5]//2 + 65536 + 12) * (BASE + 2) < 1 << 63
        assert 2 * p.radix < p.s * fields[5]
    else:
        assert (mass + (2 * p.d + 3) * 65536 + 12) * (BASE + 2) < 1 << 63
        assert p.radix == p.s * p.d
    return initializer([
        multiplier, initializer(fields), initializer(scales), initializer(REPLAY),
        initializer(factors), initializer(correction), matrix(publish), matrix(shifted),
        initializer(limbs(p.radix)), initializer(p.radix % q for q in fields),
        initializer(pow(multiplier, -1, q) for q in fields),
        lift(REPLAY[:6], REPLAY[6:], fields, p, scaled=scaled),
        lift(REPLAY[6:], REPLAY[:6], fields, p, scaled=scaled),
    ])


def tables():
    values = initializer(parameters(p) for p in (first(), second()))
    return HEADER + "inline constexpr Plan plans[2] = " + values + ";\n} // namespace boundary\n"


def host_check():
    from pathlib import Path
    from subprocess import run
    from tempfile import TemporaryDirectory

    with TemporaryDirectory() as temp:
        folder = Path(temp)
        (folder / TABLES).write_text(tables())
        binary = folder / "boundary"
        source = Path(__file__).with_name("gfn_discovery_boundary_host.cpp")
        run(["/usr/bin/clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             source, "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=40)
        run([binary], check=True, timeout=30)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    host_check()
