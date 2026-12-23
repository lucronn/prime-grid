"""Replay two single-transpose column kernels, optionally through the lazy carry."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace

ROOT = Path(__file__).resolve().parent
LAYOUTS = ("columns", "shuffle")


def transform(layout=None):
    """Reuse the original middle-kernel emulator and independent CPU oracle."""
    source = (ROOT/"gfn_dither_transform_test.cpp").read_text()
    if layout is None:
        header = "gfn_dither_columns_test.h"
    else:
        if layout not in LAYOUTS:
            raise ValueError("unknown column layout")
        header = f"gfn_dither_{layout}.cuh"
    for inverse in ("false", "true"):
        call = f"columns<Wide,{inverse}>"
        if layout is None:
            replacement = f"column_test::compare<Wide,{inverse}>(data,w,{call});"
        else:
            replacement = f"dither_{layout}::replay<Wide,{inverse},true>(data,w);"
        source = _replace(source, f"{call}(data,w);", replacement)
    return f'#include "{header}"\n'+source


def check(directory, layout):
    binary = directory/"check"
    test = directory/"transform.cpp"
    test.write_text(transform(layout))
    compiler = ["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                "-I", directory, "-I", ROOT, test, "-o", binary]
    if layout is None:
        run(compiler, check=True, timeout=35)
        run([binary], check=True, timeout=45)
        return

    import gfn_dither_export
    import gfn_dither_lazy as lazy
    import gfn_dither_refresh
    import gfn_t4
    from gfn_packed_sources import adapt

    carry_test = directory/"carry.cpp"
    carry_test.write_text(lazy.host_test())
    for d in lazy.AXES:
        archive = ROOT.parent/"eff-prime-search"
        sources = {name: (archive/name).read_text() for name in gfn_t4.QUARTET}
        adapt(sources,d)
        for name in ("quartet_radix.h", "quartet_lazy_validate.cpp"):
            (directory/name).write_text(sources[name])
        for name, body in lazy.sources(d).items():
            (directory/name).write_text(body)
        (directory/"gfn_export_plan.h").write_text(gfn_dither_export.header(d))
        (directory/"gfn_refresh_plan.h").write_text(gfn_dither_refresh.header(d))
        run([*compiler, "-DDITHER_COMBINED", f"-DPACKED_D={d}", carry_test,
             ROOT/"gfn_dither_equivalent.cpp", directory/"quartet_lazy_validate.cpp",
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             "-lgmpxx", "-lgmp"], check=True, timeout=35)
        run([binary], check=True, timeout=45)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions for replay")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--connected", choices=LAYOUTS,
                        help="exercise the selected layout with lazy carry and protected export")
    with TemporaryDirectory() as tmp:
        check(Path(tmp), parser.parse_args().connected)
