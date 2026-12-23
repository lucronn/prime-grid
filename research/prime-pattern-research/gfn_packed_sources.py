"""Generate packed B = D²·2^16 witness-three carries and host validators."""

from contextlib import redirect_stdout

from gfn_clipped_sources import _guard
from gfn_five_sources import _replace


def _validator(source):
    """Use D² for each unshifted factor, including when D is even."""
    source = _replace(source, "constexpr Word odd = quartet_radix::D;",
                      "constexpr Word square = quartet_radix::square;")
    source = _replace(source, "constexpr int shift = 53;", "constexpr int shift = 16;")
    source = _replace(source, "Wide(odd) << shift", "Wide(square) << shift")
    source = _replace(source, "// B = 2^53 * odd. Keep only the odd part of each multiplier in the",
                      "// B = 2^16 * D^2. Store powers of D^2 in the")
    source = _replace(source, "powers[0] = odd;", "powers[0] = square;")
    source = _replace(source, """    // For N = 1+H*R with R = 2^(53L), the low base-R digit of any
    // quotient D/N equals D mod R. Remove it and repeat. Two digits
    // cover every possible quotient here since |D| < 32*N^2 < N*R^2.""",
                      """    // N = 1 + (D^2)^L R with R = 2^(16L). If difference = N*q,
    // its low base-R digit equals q mod R, leaving N*floor(q/R).
    // The decoded square and prefix checks have |difference| < 32*N^2.
    // Five digits suffice since 32*N < R^5 for B < 3*2^78 and L >= 32.
    static_assert(radix < (Wide(3) << 78) && length >= 32);""")
    source = _replace(source, "i < 2 && difference != 0", "i < 5 && difference != 0")
    source = _replace(source, "multiplier != 3", "multiplier != quartet_schedule::witness")
    return _replace(source, "seed.get_mpz_t(), 3,", "seed.get_mpz_t(), quartet_schedule::witness,")


def adapt(data, odd):
    """Build the full payload atomically. The harness passes D as 'odd' even for even D."""
    import gfn_deferred_carry as deferred
    from gfn_packed_schedule import schedule
    from gfn_t4 import DIR, QUARTET

    if type(odd) is not int or not deferred.LOW <= odd <= deferred.HIGH or odd % 3 == 0:
        raise ValueError("expected a packed base in range coprime to three")
    if deferred.packed.SHIFT != 48 or deferred.EXTRA != 1 << 24:
        raise ValueError("unexpected packed digit split or carry bias")
    archive = DIR.parent/"eff-prime-search"
    for name in QUARTET:
        if data.get(name) != (archive/name).read_text():
            raise ValueError(f"expected original quartet source for {name}")

    changes = {}
    changes["quartet_schedule.h"] = schedule(odd)
    changes["quartet_radix.h"] = deferred.packed.radix(odd) + """
static_assert(quartet_radix::square == uint64_t(quartet_radix::D)*quartet_radix::D);
#ifdef QUARTET_ODD
static_assert(QUARTET_ODD == quartet_radix::D, "mismatched packed radix");
#endif
"""
    for lazy, name, marker, launch in (
        (False, "quartet_carry.cuh", "inline void carry_square",
         "quartet_carry::carry<{}><<<blocks, threads>>>(src, dst);"),
        (True, "quartet_lazy_carry.cuh", "inline void carry_lazy",
         "quartet_lazy::carry<{}><<<blocks, threads>>>(src, dst, parity_in, parity_out);"),
    ):
        with redirect_stdout(None):
            kernel = deferred.header(lazy)
        kernel = _replace(kernel, "#include <stdint.h>", "#include <stdint.h>\n#include <stdexcept>")
        launcher = data[name][data[name].index(marker):]
        changes[name] = kernel + _guard(launcher, launch)

    for name in ("quartet_lazy.cuh", "quartet_bench.cu"):
        source = _replace(data[name], "U three = 3;", "U seed_value = quartet_schedule::witness;")
        changes[name] = _replace(source, "&three,sizeof(U)", "&seed_value,sizeof(U)")
    bench = _replace(changes["quartet_bench.cu"], "B=D*2^53", "B=D^2*2^16")
    changes["quartet_bench.cu"] = _guard(
        bench, "quartet_carry::carry<{}><<<blocks,threads>>>(work,input);", scale=1024, spaces=12)
    for name in ("quartet_carry.cuh", "quartet_lazy_carry.cuh", "quartet_bench.cu"):
        changes[name] = _replace(changes[name], "unsupported clipped multiplier",
                                 "unsupported packed multiplier")

    changes["quartet_validate.cpp"] = _validator(data["quartet_validate.cpp"])
    changes["quartet_lazy_validate.cpp"] = _replace(
        data["quartet_lazy_validate.cpp"], "Integer(quartet_radix::D) << 53",
        "Integer(quartet_radix::square) << 16")
    if "gfn_bridge.cuh" in data:
        if data["gfn_bridge.cuh"] != (DIR/"gfn_bridge.cuh").read_text():
            raise ValueError("expected original GFN bridge")
        changes["gfn_bridge.cuh"] = deferred.packed.bridge_source()
    data.update(changes)
