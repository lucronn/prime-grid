"""Build shift-48, base-three CUDA carry headers and their two CPU validators."""

from contextlib import redirect_stdout
from textwrap import indent

from gfn_five_sources import _replace


LOW = 2_468_413_481
HIGH = 2_911_999_663


def _guard(source, launch, *, scale=1, spaces=4):
    """Keep only the original unit and triple launches, including the folded scale."""
    unit = launch.format(scale)
    triple = launch.format(3*scale)
    original = f"""if (multiplier == 1)
    {unit}
else
    {triple}"""
    guarded = f"""if (multiplier == 1)
    {unit}
else if (multiplier == 3)
    {triple}
else
    throw std::invalid_argument("unsupported clipped multiplier");"""
    pad = " "*spaces
    return _replace(source, indent(original, pad), indent(guarded, pad))


def adapt(data, odd):
    """Adapt the original quartet in memory. Publish only a complete payload."""
    import gfn_clipped_carry as clipped
    from gfn_prepare import schedule
    from gfn_t4 import QUARTET

    if type(odd) is not int or not clipped.LOW <= odd <= clipped.HIGH or odd % 6 not in (1, 5):
        raise ValueError("expected a clipped odd part coprime to six")
    if clipped.SHIFT != 48 or clipped.EXTRA != 1 << 24:
        raise ValueError("unexpected clipped radix or carry bias")
    # header() regenerates the kernel bodies from the archived sources.
    # Check correspondence before reattaching the payload's launch sites.
    for name in QUARTET:
        if data.get(name) != (clipped.carry.PROJECT/name).read_text():
            raise ValueError(f"expected original quartet source for {name}")

    changes = {}
    changes["quartet_schedule.h"] = _replace(
        schedule(odd), "constexpr unsigned multiplier = prefix.first & 1 ? 3 : 1;",
        "constexpr unsigned witness = 3;\n"
        "constexpr unsigned multiplier = prefix.first & 1 ? witness : 1;")
    changes["quartet_radix.h"] = clipped.radix(odd) + """
#ifdef QUARTET_ODD
static_assert(QUARTET_ODD == quartet_radix::D, "mismatched clipped radix");
#endif
"""
    for lazy, name, marker, launch in (
        (False, "quartet_carry.cuh", "inline void carry_square",
         "quartet_carry::carry<{}><<<blocks, threads>>>(src, dst);"),
        (True, "quartet_lazy_carry.cuh", "inline void carry_lazy",
         "quartet_lazy::carry<{}><<<blocks, threads>>>(src, dst, parity_in, parity_out);"),
    ):
        with redirect_stdout(None):
            kernel = clipped.header(lazy)
        kernel = _replace(kernel, "#include <stdint.h>", "#include <stdint.h>\n#include <stdexcept>")
        launcher = data[name][data[name].index(marker):]
        changes[name] = kernel + _guard(launcher, launch)

    for name in ("quartet_lazy.cuh", "quartet_bench.cu"):
        source = _replace(data[name], "U three = 3;", "U seed_value = quartet_schedule::witness;")
        changes[name] = _replace(source, "&three,sizeof(U)", "&seed_value,sizeof(U)")
    bench = _replace(changes["quartet_bench.cu"], "B=D*2^53", "B=D*2^48")
    changes["quartet_bench.cu"] = _guard(
        bench, "quartet_carry::carry<{}><<<blocks,threads>>>(work,input);", scale=1024, spaces=12)

    # Both representations retain the original 2^24 bias. The independent
    # GMP product tree and the six-field equivalence test must agree on B.
    wide = _replace(data["quartet_validate.cpp"], "constexpr int shift = 53;",
                    "constexpr int shift = 48;")
    wide = _replace(wide, "B = 2^53", "B = 2^48")
    wide = _replace(wide, "2^(53L)", "2^(48L)")
    wide = _replace(wide, "multiplier != 3", "multiplier != quartet_schedule::witness")
    changes["quartet_validate.cpp"] = _replace(
        wide, "seed.get_mpz_t(), 3,", "seed.get_mpz_t(), quartet_schedule::witness,")
    changes["quartet_lazy_validate.cpp"] = _replace(
        data["quartet_lazy_validate.cpp"], "Integer(quartet_radix::D) << 53",
        "Integer(quartet_radix::D) << 48")
    data.update(changes)
