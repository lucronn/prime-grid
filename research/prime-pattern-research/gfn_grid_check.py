"""Replay generated search-list headers on a host with GMP and UBSan."""

from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_dither_export_oracle as export
from gfn_five_sources import _replace
import gfn_grid_t4 as grid
from gfn_grid_timing import check_sources
import gfn_pair_connected as paired
import gfn_t4


def host_replay(folder, d, shift, flags):
    # The previous fixture encoded d in 32 bits and divided the digit base
    # by 65536 before multiplying the draw. Shift one needs the exact floor.
    header = (gfn_t4.DIR/"gfn_dither_boundary.h").read_text()
    header = header.replace("uint32_t d, std::size_t n", "uint64_t d, std::size_t n")
    header = _replace(header, "d < 3256033567u || d > 3536515888u",
                      f"d != {d}ULL || GFN_BASE_SHIFT != {shift}")
    header = _replace(header, "base <<= 32;", "base <<= 4*GFN_BASE_SHIFT;")
    header = _replace(header, "    const mpz_class unit = radix.base >> 16;\n", "")
    header = _replace(header, "unit*draws[i]", "((radix.base*draws[i]) >> 16)")
    (folder/"gfn_dither_boundary.h").write_text(header)
    line = "(Z(PACKED_D)<<8)"
    replacement = "(Z(static_cast<unsigned long>(PACKED_D))<<GFN_BASE_SHIFT)"
    original = (gfn_t4.DIR/"gfn_dither_device_test.cpp").read_text()
    signed = paired.carry.host_check(False).replace("gfn_dither_carry.cuh", "gfn_pair_carry.cuh")
    signed = signed.replace("namespace dither_carry", "namespace pair_carry")
    for src in (original, signed):
        assert src.count(line) == 4
        (folder/"carry.cpp").write_text(src.replace(line, replacement))
        run([*paired.COMPILER, *flags, "-I", folder, "-I", gfn_t4.DIR,
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             "carry.cpp", "-lgmpxx", "-lgmp", "-o", "carry"], cwd=folder, check=True, timeout=30)
        run([folder/"carry"], check=True, timeout=20)
    (folder/"export.cpp").write_text((gfn_t4.DIR/"gfn_dither_export_test.cpp").read_text())
    run([*paired.COMPILER, *flags, "export.cpp", "-o", "export"], cwd=folder, check=True, timeout=25)
    assert export.run(folder/"export", d, 256, shift=shift) == (6, 35)


def check(point, folder):
    trial = grid.configuration(point)
    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    for name, text in data.items():
        (folder/name).write_text(text)
    hashes = gfn_t4.sources(folder, trial.files)
    check_sources(point, trial, hashes)
    command = trial.build("g++-13", False)
    sources = [x for x in command if x.endswith(".cpp")]
    flags = [x for x in command if x.startswith("-D")]
    run([*paired.COMPILER, *flags, "-isystem", "/opt/homebrew/include", "-fsyntax-only",
         *sources], cwd=folder, check=True, timeout=20)
    shift, d, _ = grid.CASES[point]
    host_replay(folder, d, shift, flags)
    print(point, "passed", len(hashes), "files", sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest())


def check_seven():
    """Exercise both ends of the power-of-two range with the host carry oracles."""
    import gfn_grid_quartet_test as quartet
    from gfn_shift_seven import FIXTURES

    cases = [(point, d, 7) for point, d in zip(("low", "high"), FIXTURES, strict=True)]
    with TemporaryDirectory() as temporary:
        quartet.main(Path(temporary), cases)
    for point, d, shift in cases:
        data = grid.rounded.configuration(point).payload()
        grid.boundaries(data, d, shift)
        flags = [f"-DPACKED_D={d}ULL", f"-DGFN_BASE_SHIFT={shift}", f"-DQUARTET_ODD={d}ULL"]
        with TemporaryDirectory() as temporary:
            folder = Path(temporary)
            for name, text in data.items():
                (folder/name).write_text(text)
            host_replay(folder, d, shift, flags)
        print("Shift seven host boundary passed", d)


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--seven", action="store_true", help="run the two shift-seven host cases")
    if not __debug__:
        raise RuntimeError("enable host assertions")
    if parser.parse_args().seven:
        check_seven()
    else:
        for key in grid.CASES:
            with TemporaryDirectory() as temporary:
                check(key, Path(temporary))
