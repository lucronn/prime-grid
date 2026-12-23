"""Check actual parity timer dispatch and pointer swaps without a GPU."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
from gfn_grid_t4 import CASES, top_bits
from gfn_pair_connected import COMPILER
from gfn_ring_sustained_t4 import SEGMENT
from gfn_skip_interval_t4 import configuration


def fixture(data, point):
    common = data["gfn_pair_common.cuh"]
    block = common[common.index("struct Block {"):common.index("double draw_table(")]
    segment = data[SEGMENT]
    timer = segment[segment.index("double skip_slice("):].split("\n}", 1)[0]+"\n}\n"
    # Preserve launch dimensions and every argument. The host fixture
    # treats the CUDA execution configuration as the first two arguments.
    assert timer.count("<<<grid,512>>>(") == 2
    timer = timer.replace("<<<grid,512>>>(", "(grid,512,")
    timer = _replace(timer, "<<<dim3(512,pair_transform::fields),256>>>(",
                     "(dim3(512,pair_transform::fields),256,")
    assert "<<<" not in timer and ">>>" not in timer
    swap = "std::swap(engine.parity,engine.next);"
    first, middle, last = timer.split(swap)
    variants = {
        "no_ring_swap": first+middle+swap+last,
        "no_exit_swap": first+swap+middle+last,
        "wrong_exit": _replace(timer, "multipliers[count-1]", "multipliers[0]"),
    }
    bits = f"{top_bits(point):03197b}"
    parts = [block, f'constexpr char mixed[] = "{bits[29:29+1584]}";', timer]
    for name, body in variants.items():
        parts.append(_replace(body, "double skip_slice(", f"double {name}("))
    return "\n".join(parts)


def main(driver=configuration):
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        binary = folder/"check"
        for point in CASES:
            data = driver(point).payload()
            schedule = "gfn_export_schedule.h"
            (folder/schedule).write_text(data[schedule])
            (folder/"compiled_slices.h").write_text(fixture(data, point))
            run([*COMPILER, "-I", folder, source, "-o", binary], check=True, timeout=20)
            print("Checking", point)
            run([binary], check=True, timeout=5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable launch checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--slope", action="store_true", help="compact parity row trial")
    if cli.parse_args().slope:
        from gfn_skip_slope_t4 import configuration as slope
        main(slope)
    else:
        main()
