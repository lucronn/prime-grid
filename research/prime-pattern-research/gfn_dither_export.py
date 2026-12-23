"""Generate exact base-C splits and check both directions of checkpoint export."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_dither import AXES, FIELDS, HIGH, LOW, nearest
import gfn_dither_refresh as refresh
from gfn_dither_export_oracle import run as oracle


def wide(value):
    hi, lo = divmod(value, 1 << 64)
    assert abs(hi) < 1 << 62
    return f"(Z({hi}LL)*(Z(1)<<64)+{lo}ULL)"


def header(d, *, shift=8):
    if type(d) is not int or shift not in (1, 4, 7, 8) or not LOW << 8 <= d << shift <= HIGH << 8:
        raise ValueError("base outside the doubled grid")
    refresh.bounds()
    c = (d << shift)**2
    weights = [q//2 for q in refresh.NARROW]+[3]
    assert sum(weights) < 3*(1<<30)
    assert refresh.PRODUCT > 3*c*c
    assert max(FIELDS) < 1<<31 and c < 1<<80
    code = [f'static_assert(PACKED_D == {d}u, "wrong checkpoint base");',
            'EXPORT_INLINE Split combine(const int* weights) {', '    Split parts;']
    y = z = estimate = 0
    for j, m in enumerate((*refresh.COFACTORS, refresh.PRODUCT)):
        b = nearest(m, c)
        a = m-b*c
        fixed = nearest(a*(1<<31), c)
        assert abs(a)*2 <= c and abs(fixed) <= 1<<30
        y += weights[j]*abs(a)
        z += weights[j]*abs(b)
        estimate += weights[j]*abs(fixed)
        code += [f"    parts.low += {wide(a)}*weights[{j}];",
                 f"    parts.high += {wide(b)}*weights[{j}];",
                 f"    parts.estimate += {fixed}LL*weights[{j}];"]
    # Bounds include invalid canonical field combinations. One correction
    # suffices since the error before rounding is below 3/4 of a unit.
    assert y < 1<<111 and z < 1<<105 and estimate+(1<<30) < 1<<62
    return "\n".join([*code, "    return parts;", "}", ""])


def check(full):
    folder = Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"export"
        for d in AXES:
            (Path(tmp)/"gfn_export_plan.h").write_text(header(d))
            (Path(tmp)/"gfn_refresh_plan.h").write_text(refresh.header(d))
            flags = ["-DFULL_EXPORT"] if full else ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
            run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror", *flags,
                 "-I", tmp, f"-DPACKED_D={d}u", folder/"gfn_dither_export_test.cpp",
                 "-o", binary], check=True, timeout=25)
            if full:
                run([binary], check=True, timeout=30)
            else:
                assert oracle(binary, d, 256) == (6, 35)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checkpoint assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="time the target-length host path")
    check(parser.parse_args().full)
