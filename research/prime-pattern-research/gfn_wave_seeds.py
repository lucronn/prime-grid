"""Moment bounds and compact draw expansion for the capped shift-four inputs."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from math import factorial, floor
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_grouped_draw as guard
from gfn_disjoint_grid import RANKS
from gfn_dither_columns_ptx import ROOT, RUNTIME, kernels
from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_wave_quantile import DATA, ENDS


LAYOUTS = ((256, 4), (512, 6), (512, 4), (1024, 6))
TILT = F(16, 1000)
LIMIT = 16*ENDS[-1]


def distance(base):
    """Keep every old error bound, changing only the guard's lower endpoint."""
    assert guard.SMALL <= base**4 <= guard.LARGE
    return guard.DISTANCE+guard.GUARD*guard.Q*(F(1, base**8)-F(1, guard.LARGE**2))


def exponent(g, words, offset):
    groups = guard.N//g
    assert groups*g == guard.N and groups % 2 == 0 and words in (4, 6, 8)
    ordinary = guard.log_bound(g, words, TILT)
    # Two fixed groups may have weaker independence. Retain only their
    # second moments even if more are available.
    self_pair = guard.log_bound(g//2, 2, TILT)
    return TILT*offset-(groups//2)*ordinary-2*self_pair


def sixth(variance, bound):
    return variance*bound**4+25*variance**2*bound**2+15*variance**3


def adaptive_log(count, order, tilt, *, split_self=False):
    """Maximize the local MGF using the same distance from a half in both bounds."""
    u, gamma, half = F(250031, 10**6), F(15264, 10**9), F(500004, 10**6)
    rho = F(1, guard.TABLE)+F(1, guard.FIELD)
    delta = guard.DELTA+F(64002, guard.SMALL)
    assert rho+4*rho**2 < gamma and F(1, 2)+2*delta < half
    assert F(1, 4)+(1+(1+delta)**2)*rho < u
    options = []
    for i in range(64):
        left, right = F(i, 128), F(i+1, 128)
        # The local absolute bound only enters the last Taylor remainder.
        absolute = min(guard.BOUND, 2*((half+right)**2+gamma))
        variance = count*min(guard.VAR, 4*u*(u-left**2))
        b = guard.BOUND
        moments = (0, 0, variance, variance*b, variance*b**2+3*variance**2,
                   variance*b**3+10*variance**2*b, sixth(variance, b))
        terms = sum(moments[j]*tilt**j/factorial(j) for j in range(2, order))
        tail = moments[order]*tilt**order*guard.remainder(tilt*count*absolute, order)
        if split_self:
            assert (count, order) == (512, 2)
            # Six independent coordinates, despite only three independent
            # pairs. A large pair sum forces a large sum of digit squares.
            square = F(1000004, 10**6)
            assert (1+delta)**2 < square
            mean = 2*count*(u-left**2)
            cutoff = mean+2*count*gamma+count//2
            rare = sixth(square*mean, square)/(count//2)**6
            split = tilt**2*variance*guard.remainder(tilt*cutoff, 2)
            split += rare*guard.remainder(tilt*count*absolute, 0)
            tail = min(tail, split)
        options.append(terms+tail)
    h = max(options)
    print("Pairs, matched order, maximizing bin, MGF excess", count, order, options.index(h), float(h))
    return h-h**2/2+h**3/3


def adaptive():
    tilt = F(162, 10000)
    ordinary = adaptive_log(512, 4, tilt)
    single = adaptive_log(256, 2, tilt)
    fee = guard.N//1024*ordinary+2*single
    for offset, budget in ((distance(LIMIT), guard.SPAN_RISK),
                           (distance(2*RANKS[-1]), guard.SPAN_RISK),
                           (guard.DISTANCE, F(186, 10**12))):
        score = tilt*floor(offset*100)/100-fee
        lower = F(floor(score*1000), 1000)
        risk = guard.SLOTS/guard.exponential_lower(lower, 150)
        assert risk < budget
        print("Cubic 512, distance, exponent floor, risk", float(offset), float(lower), float(risk))
    tilt = F(142, 10000)
    fee = guard.N//2048*adaptive_log(1024, 6, tilt)+2*adaptive_log(512, 2, tilt, split_self=True)
    lower = F(floor((tilt*F(583029, 100)-fee)*1000), 1000)
    risk = guard.SLOTS/guard.exponential_lower(lower, 150)
    assert risk < guard.SPAN_RISK
    print("Quintic 1024, exponent floor, risk", float(lower), float(risk))


def certify():
    guard.parameters()
    raw = DATA.read_bytes()
    assert sha256(raw).hexdigest() == "3214cc23807e2a86dbf873e98914850d625966e7342af0af911b6fdf49659da6"
    points = tuple(map(int, raw.split()))
    assert points[31::32] == ENDS and max(points)*16 == LIMIT == 896520550016
    assert max(core << shift for shift, core, _ in CASES.values()) <= LIMIT
    assert min(core << shift for shift, core, _ in CASES.values())**4 >= guard.SMALL
    offset = distance(LIMIT)
    assert offset > F(583029, 100)
    print("Upper base, minimum distance", LIMIT, float(offset))
    for g, terms in LAYOUTS[:2]:
        power = exponent(g, terms, offset)
        risk = guard.SLOTS/guard.exponential_lower(F(int(power*1000), 1000), 140)
        assert risk < guard.SPAN_RISK
        # The same certificate cannot be extrapolated to the old shift-one list.
        old = exponent(g, terms, distance(2*RANKS[-1]))
        assert 0 < old < 53
        assert guard.SLOTS/guard.exponential_lower(F(53), 140) > guard.SPAN_RISK
        print("Group, terms, bytes, exponent, risk ceiling, old-list exponent",
              g, terms, terms*guard.N*2//g, float(power), float(risk), float(old))
    assert exponent(1024, 8, offset) < 0
    adaptive()


def header():
    """Keep the byte expander's layout and finite differences on whole field words."""
    source = (ROOT/"gfn_draw_expand.cuh").read_text()
    source = source.replace("namespace draw_expand", "namespace wave_expand")
    permitted = " || ".join(f"(G == {g} && Terms == {d})" for g, d in LAYOUTS)
    source = _replace(source, "G == 128 || G == 256", permitted)
    source = _replace(source, "G == 128 ? 7 : 8", "G == 256 ? 8 : (G == 512 ? 9 : 10)")
    source = _replace(source, "G == 128 ? 4 : 6", "Terms")
    source = _replace(source, "if constexpr (G == 256)", "if constexpr (Terms == 6)")
    source = source.replace("template<unsigned G", "template<unsigned G, unsigned Terms")
    source = source.replace("<G>", "<G,Terms>").replace("column<G,", "column<G,Terms,")
    source = _replace(source, "Multiply two independent bytes by X modulo X^8+X^4+X^3+X^2+1.",
                      "Multiply a 16-bit word by X modulo X^16+X^12+X^3+X+1.")
    return _replace(source,
                    "((word & 0x7f7fu) << 1) ^ (((word >> 7) & 0x0101u)*0x1du)",
                    "((word & 0x7fffu) << 1) ^ ((word >> 15)*0x100bu)")


def measure(folder):
    (folder/"wave_expand.cuh").write_text(header())
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    device = '#include "wave_expand.cuh"\n'
    for g, terms in LAYOUTS:
        device += f"template void wave_expand::launch<{g},{terms}>(const uint16_t*, uint16_t*);\n"
    seen = set()
    for name, ops in kernels(folder, device):
        g, terms = next((g, d) for g, d in LAYOUTS if f"Lj{g}ELj{d}E" in name)
        loads = sum(n for op, n in ops.items() if op.startswith("ld.global."))
        stores = sum(n for op, n in ops.items() if op.startswith("st.global."))
        assert (loads, stores) == (terms, g)
        count = sum(ops.values())
        print("Group, PTX per group, per table, loads, stores", g, count, count*guard.N//g, loads, stores)
        seen.add((g, terms))
    assert seen == set(LAYOUTS)
    binary = folder/"verify"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=30)
    run([binary], check=True, timeout=30)


def connected(folder, kib):
    """Use the signed wide reference and original physical-size carry harness."""
    import gfn_rounded as grid

    harness = grid.paired
    group, terms = next((g, d) for g, d in LAYOUTS if 2*d*guard.N//g == kib*1024)
    (folder/grid.ARITHMETIC).write_text(grid.arithmetic())
    (folder/grid.LAYOUT).write_text(grid.layout())
    (folder/"wave_expand.cuh").write_text(header())
    host = folder/harness.TRANSFORM.name
    host.write_text(grid.host_source())
    program = folder/harness.CONNECTED.name
    source = _replace(harness.CONNECTED.read_text(), "gfn_draw_expand.cuh", "wave_expand.cuh")
    assert source.count("<GFN_DRAW_GROUP>") == 2
    source = source.replace("draw_expand::", "wave_expand::")
    program.write_text(source.replace("<GFN_DRAW_GROUP>", f"<GFN_DRAW_GROUP,{terms}>"))
    compiler = [*harness.COMPILER, "-I", folder, "-I", ROOT]
    obj = folder/"layout.o"
    run([*compiler, "-DDITHER_COMBINED", "-c", host, "-o", obj], check=True, timeout=40)
    for shift, core, _ in CASES.values():
        grid.stage_grid(folder, core, shift)
        flags = [f"-DPACKED_D={core}ULL", f"-DGFN_BASE_SHIFT={shift}", f"-DGFN_DRAW_GROUP={group}"]
        print("Physical boundaries, group, terms, shift", group, terms, shift)
        run([*compiler, *flags, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             program, obj, "-lgmpxx", "-lgmp", "-o", folder/"connected"], check=True, timeout=40)
        run([folder/"connected"], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable moment and expansion checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--connected", type=int, choices=(24, 32, 48, 64), metavar="KiB",
                     help="run the signed physical-width replay for one seed size")
    args = cli.parse_args()
    certify()
    with TemporaryDirectory() as tmp:
        if args.connected:
            connected(Path(tmp), args.connected)
        else:
            measure(Path(tmp))
