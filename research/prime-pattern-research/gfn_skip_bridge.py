"""Change the signed eleven-field basis and recover the exact parity of each digit."""

from fractions import Fraction
from pathlib import Path
from random import Random
from struct import pack, unpack_from
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import gfn_pair_boundary as old
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_pair_connected import COMPILER
from gfn_skip_layers import FIELDS, LARGE, R


def rows():
    """Certify the lift, every signed dot partial sum and the final reduction."""
    old.bounds()
    assert old.SUBSET == old.FIELDS[5:] and old.FIELDS != FIELDS
    # If |d| <= limit, the approximation to the CRT quotient is within
    # half an integer of its true value even at the widest allowed base.
    limit = LARGE+(LARGE >> 19)+64002
    error = sum(Fraction(abs(q-(1 << 30)), 1 << 31) for q in old.SUBSET)
    assert error+Fraction(limit, old.PRODUCT) < Fraction(161, 1000)
    bounds = [q//2 for q in old.SUBSET]
    assert sum(bounds) < 7*(1 << 29)
    bounds.append(3)
    assert sum(bounds) < R
    coefficients = (*old.COFACTORS, old.PRODUCT)
    for p in FIELDS:
        assert p*(2-p) % R == 1
        row = [old.center(m*pow(R, -1, p), p) for m in coefficients]
        assert all((a*R-m) % p == 0 for a, m in zip(row, coefficients, strict=True))
        numerator = sum(abs(a)*t for a, t in zip(row, bounds, strict=True))
        assert numerator < R*p//2 < 1 << 63
        # |dot/R| < p/2 and the signed low-word correction costs at most p/2.
        assert (numerator+R*p//2)//R < p < R//2
        yield p, row, numerator


def header():
    """Inline the projection so the staged worker needs just this one header."""
    source = Path(__file__).with_suffix(".cuh").read_text()
    values = [initializer([p, initializer(row)]) for p, row, _ in rows()]
    plan = "SKIP_BRIDGE_DATA Row rows[11] = {\n    "+",\n    ".join(values)+"\n};"
    return _replace(source, '#include "gfn_skip_bridge_plan.h"', plan)


def digits(base, rng, count):
    limit = base+(base >> 19)+64002
    values = [0, 1, -1, R**2, -R**2]
    for x in (base//2, base, limit-1):
        for delta in (-1, 0, 1):
            values.extend((x+delta, -x-delta))
    # Hit both extremes of every selected centered CRT weight.
    for q, m in zip(old.SUBSET, old.COFACTORS, strict=True):
        x = m*(q//2) % q
        values.extend((x, -x))
    values.extend(rng.randint(-limit, limit) for _ in range(count-len(values)))
    assert min(values) == -limit and max(values) == limit
    return values


def replay(binary, base):
    """The oracle uses integer digits directly, independent of the CRT coefficients."""
    rng = Random(20261221)
    n = 4096
    samples = digits(base, rng, n)
    request = bytearray()
    for q in old.FIELDS:
        scale = pow(R, -2, q)
        plane = [x*scale % q for x in samples]
        signed = [w-q if w and rng.getrandbits(1) else w for w in plane]
        assert min(signed) < 0 < max(signed)
        request.extend(pack(f"<{n}i", *signed))
    result = run([binary], input=request, stdout=PIPE, check=True, timeout=10).stdout
    assert len(result) == (4*len(FIELDS)+1)*n
    assert result[-n:] == bytes(x & 1 for x in samples)
    wrong_scale = 0
    for j, p in enumerate(FIELDS):
        words = unpack_from(f"<{n}i", result, 4*j*n)
        for x, w in zip(samples, words, strict=True):
            assert -p < w < p and (w*R**2-x) % p == 0
            wrong_scale += (w*R-x) % p != 0
    assert wrong_scale >= (n-20)*len(FIELDS)
    print("Verified signed words, parity bytes, wrong scale detections",
          n*len(FIELDS), n, wrong_scale)


def main():
    print("Maximum absolute dot", max(bound for _, _, bound in rows()))
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/"gfn_skip_bridge.cuh").write_text(header())
        source = old.refresh_source().replace("dither_refresh", "pair_refresh")
        (folder/"gfn_pair_refresh.cuh").write_text(source)
        program = Path(__file__).with_name("gfn_skip_bridge_test.cpp")
        binary = folder/"check"
        for point, (shift, d, _) in CASES.items():
            print("Checking", point, d << shift)
            (folder/"gfn_refresh_plan.h").write_text(old.refresh_plan(d, shift=shift))
            run([*COMPILER, "-I", folder, f"-DPACKED_D={d}ULL", program, "-o", binary],
                check=True, timeout=25)
            replay(binary, (d << shift)**4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all bridge checks")
    main()
