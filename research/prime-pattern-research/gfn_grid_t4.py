"""Compare rounded and original GFN squares on two search-list bases."""

from argparse import ArgumentParser
from math import prod
from pathlib import Path
import sys

import gfn_rounded_t4 as rounded
import gfn_t4


DRIVER = Path(__file__).name
# Shift, odd grid product, timing template. The worker needs only these constants.
CASES = {"four": (4, 55_826_137_939, "high"), "one": (1, 425_666_959_249, "low")}


def divisor(point):
    """Select the same complete odd prime powers as the priced order certificate."""
    from flint import fmpz
    from gfn_disjoint_grid import RANKS
    from gfn_doubled_order import L, component
    from gfn_order_remainders import retained
    from gfn_shift_four import ENDS

    s, d, _ = CASES[point]
    assert d == (RANKS[0] if s == 1 else ENDS[6])
    parts = sorted((int(p)**e, int(p)) for p, e in fmpz(d).factor())
    assert d % 2 and d % 3 and prod(a for a, p in parts) == d
    cut = len(parts)-retained(s, "gates", len(parts))
    omit = prod(a for a, p in parts[:cut])
    kept = [p for a, p in parts[cut:]]
    w = prod(component(p, 37) for p in kept)
    # For these two products even the elementary U<F² criterion suffices.
    assert omit**256 * (w//prod(kept)) < 1 << (2*s*256)
    assert L == 1 << 23 and pow(d, L, w) == 0
    return w


def top_bits(point):
    """Enclose the first 3197 bits without materializing the 333-million-bit power."""
    _, d, _ = CASES[point]
    w = divisor(point)
    low = high = d
    # Common powers of two in B^L/(2W) only move the binary point.
    for _ in range(23):
        low *= low
        high *= high
        trim = max(0, high.bit_length()-3712)
        low >>= trim
        high = -(-high >> trim)
    low, high = low//w, -(-high//w)
    drop = low.bit_length()-3197
    if drop < 0 or low >> drop != high >> drop:
        raise ArithmeticError("ambiguous search-list exponent prefix")
    return low >> drop


def schedule(data, point):
    from gfn_prepare import render_schedule
    from gfn_five_sources import _replace

    shift, d, _ = CASES[point]
    head = top_bits(point)
    source = render_schedule(d, head >> (3197-413))
    source = _replace(source, f'{d}u, "proth prefix for wrong radix"',
                      f'{d}ULL && GFN_BASE_SHIFT == {shift}, "wrong search-list radix"')
    data["quartet_schedule.h"] = _replace(
        source, "constexpr unsigned multiplier = prefix.first & 1 ? 3 : 1;",
        "constexpr unsigned witness = 3;\nconstexpr unsigned multiplier = prefix.first & 1 ? witness : 1;")
    words = [f"0x{(head >> (48*i)) & ((1<<48)-1):012X}ULL" for i in reversed(range(66))]
    data["gfn_export_schedule.h"] = ("constexpr uint64_t mixed_words[66] = {\n    "
                                     +",\n    ".join(words)+"\n};\n")


def boundaries(data, d, shift):
    import gfn_dither_device as old
    import gfn_dither_export as export
    import gfn_dither_refresh as refresh
    import gfn_pair_boundary as boundary
    import gfn_pair_kernel as carry
    from gfn_five_sources import _replace
    from gfn_rounded import grid_export

    boundary.bounds()
    for engine in ("dither", "pair"):
        name = f"gfn_{engine}_export.cuh"
        data[name] = grid_export(data[name], d, shift)
    data["gfn_refresh_plan.h"] = refresh.header(d, shift=shift)
    data["gfn_export_plan.h"] = export.header(d, shift=shift)
    data["gfn_pair_refresh_plan.h"] = boundary.refresh_plan(d, shift=shift)
    data["gfn_pair_export_plan.h"] = boundary.export_plan(d, shift=shift)
    guard = f"static_assert(PACKED_D == {d}ULL && GFN_BASE_SHIFT == {shift});\n"
    for engine, name in ((old, "gfn_dither_plan.h"), (carry, "gfn_pair_plan.h")):
        data[name] = guard+"".join(engine.specialization(d, m, shift=shift) for m in (1, 3))
    name = "gfn_dither_equivalent.cpp"
    source = _replace(data[name], "static_assert(3256033567u <= PACKED_D && PACKED_D <= 3536515888u);",
                      guard.rstrip())
    source = _replace(source, "Z(PACKED_D)*PACKED_D << 16", "Z(PACKED_D)*PACKED_D << (2*GFN_BASE_SHIFT)")
    data[name] = _replace(source, "B=C^2 is divisible by 2^32.", "B=C^2 is even.")


def extend(data):
    """Continue the mixed trajectory after a second protected redraw."""
    from gfn_five_sources import _replace

    for name in ("gfn_pair_trial.cu", "gfn_tail.cu"):
        source = _replace(data[name], " D %u", " D %llu")
        data[name] = _replace(source, "device.minor,quartet_radix::D);",
                              "device.minor,static_cast<unsigned long long>(quartet_radix::D));")
    name = "gfn_pair_trial.cu"
    source = _replace(data[name], "(block==1 || block==2)^phase^DITHER_REVERSE",
                      "(block%4==1 || block%4==2)^phase^DITHER_REVERSE^(block>=4)")
    data[name] = _replace(source, "    check(cudaFree(roots));", """    mixed.prepare(b,2);
    for (int block=4; block<8; ++block) mixed.measure(b,0,block);
    check(cudaFree(roots));""")


def configuration(point):
    shift, d, template = CASES[point]
    original = rounded.configuration(template)

    class Trial(original):
        name = "gfn-grid-trial-"+point
        driver = DRIVER
        files = (*original.files, DRIVER)
        identity = dict(original.identity, calibration=name, odd=d, shift=shift)
        window = 285

        @staticmethod
        def payload():
            import gfn_grid_quartet

            data = original.payload()
            schedule(data, point)
            gfn_grid_quartet.adapt(data, d, shift)
            boundaries(data, d, shift)
            extend(data)
            data["gfn_dither_case.py"] = f"POINT = {point!r}\n"
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            return data

        @staticmethod
        def build(compiler, local_gmp):
            command = original.build(compiler, local_gmp)
            for flag in ("QUARTET_ODD", "PACKED_D"):
                index = command.index(f"-D{flag}={original.identity['odd']}u")
                command[index] = f"-D{flag}={d}ULL"
            command.insert(1, f"-DGFN_BASE_SHIFT={shift}")
            return command

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
    else:
        parser = ArgumentParser(add_help=False)
        parser.add_argument("--point", choices=CASES, required=True)
        args, sys.argv[1:] = parser.parse_known_args()
        POINT = args.point
    gfn_t4.main(configuration(POINT), __doc__)
