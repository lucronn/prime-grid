"""Compile host scale import/export with the generated signed boundary at both bases."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_grid_t4 import CASES
from gfn_pair_connected import COMPILER
from gfn_skip_interval_t4 import headers
from gfn_skip_scale_split import FIRST, S

SOURCE = Path(__file__).with_suffix(".cpp")


def check(full):
    for point, (shift, d, _) in CASES.items():
        staged = headers(point)
        assert f"narrow[] = {{{', '.join(map(str, FIRST))}," in staged["gfn_skip_export.cuh"]
        assert str(S) in SOURCE.read_text()
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for name in ("gfn_skip_export.cuh", "gfn_skip_refresh.cuh",
                         "gfn_skip_export_plan.h", "gfn_skip_refresh_plan.h"):
                (folder/name).write_text(staged[name])
            binary = folder/"bridge"
            run([*COMPILER, f"-DPACKED_D={d}UL", f"-DGFN_BASE_SHIFT={shift}",
                 "-I", folder, "-isystem", "/opt/homebrew/include", SOURCE,
                 "-L/opt/homebrew/lib", "-lgmpxx", "-lgmp", "-o", binary],
                check=True, timeout=60)
            print(point, flush=True)
            run([binary, *(["--full"] if full else [])], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true", help="also time both full-length directions")
    check(cli.parse_args().full)
