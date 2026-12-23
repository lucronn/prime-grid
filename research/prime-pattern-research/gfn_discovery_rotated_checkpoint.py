"""Check scaled fourth-power publication, restore and redraw through two full squares."""

from argparse import ArgumentParser
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import gfn_discovery_boundary as boundary
import gfn_discovery_ordinary as ordinary
from gfn_discovery_parity_kernel import plan as control_plan
from gfn_discovery_rotated_carry import N, RADICES, S
from gfn_discovery_rotated_chain import columns
from gfn_discovery_rotated_emit import plan
from gfn_discovery_rotated_joint import sources
from gfn_discovery_rotated_schedule import RADIX
from gfn_skip_layers import rounded


ROOT = Path(__file__).parent
HEADER = "gfn_discovery_rotated_checkpoint.cuh"
CONSTANTS = "gfn_discovery_ordinary_constants.h"
WEIGHTS = "gfn_discovery_ordinary_weights.h"
DENOMINATOR = 65_521


def tables(p):
    body = boundary.parameters(p, scaled=True)
    return boundary.HEADER + "inline constexpr Plan scaled = " + body + ";\n} // namespace boundary\n"


def constants(p):
    # Zero distinguishes the S/C equation from the legacy integer multiplier.
    values = SimpleNamespace(radix=p.radix, fields=p.fields, d=0)
    return ordinary.constants(p=values)


def check_plans():
    assert sha256(boundary.tables().encode()).hexdigest() == (
        "2ee3ef87bc009618af118f72b908afc86d5e548327fc7d4a18c8365bbb738a23")
    assert DENOMINATOR**4 < 1 << 64
    for c in RADICES:
        p = plan(c)
        assert p.s == S and S < c//4 and c % 65536 == 0
        assert gcd(pow(c, N, S)+1, S) == 1
        assert gcd(pow(c, N, DENOMINATOR)+1, DENOMINATOR) == 1
        assert gcd(S*c, DENOMINATOR) == 1
        tables(p)
        ordinary.carry_table(c, from_witness=True)
    q = prod(ordinary.REPLAY)
    ratios = [q/(3*N*(3*c//2)**2) for c in RADICES]
    print("Plans, minimum ordinary Q / witness bound", len(ratios), min(ratios))


def stage(folder, endpoint):
    if endpoint == "control":
        p = control_plan()
        data = sources("control", 0)
        layout = "control"
    else:
        p = plan({"low": min(RADICES), "high": max(RADICES), "trial": RADIX}[endpoint])
        data = sources("both", p.radix)
        layout = "wings"
    data["replay.hpp"] = columns(layout, data[rounded.LAYOUT])
    data[boundary.TABLES] = tables(p)
    data[CONSTANTS] = constants(p)
    data[WEIGHTS] = ordinary.carry_table(p.radix, from_witness=True)
    for name, body in data.items():
        (folder/name).write_text(body)
    print("Radix, generated layout SHA-256", p.radix, sha256(data[rounded.LAYOUT].encode()).hexdigest())


def device_check(folder):
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_shift_launch import RUNTIME, WARP, EXTRA, SHUFFLE, HOST
    from gfn_dither_columns_ptx import kernel_bodies

    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS)
    kernels = list(kernel_bodies(folder, f'#include <cuda_runtime.h>\n#include <{HEADER}>\n'))
    assert len(kernels) == 4
    for symbol in ("stage", "recover", "verify", "refresh"):
        name, body, ops = next(row for row in kernels if symbol in row[0])
        assert "rotated_checkpoint" in name and "ld.global" in body
        assert ops["st.global.b32"] == {"stage": 12, "recover": 11, "verify": 0, "refresh": 11}[symbol]
        assert ops["st.global.b8"] == int(symbol in ("recover", "refresh"))
        if symbol == "verify":
            assert ops["ld.global.b32"] == 23
        if symbol in ("verify", "refresh"):
            assert "atom." in body or "red." in body
        print("Boundary entry, PTX instructions", symbol, sum(ops.values()))


def host(folder, dense):
    binary = folder/"checkpoint"
    run(["/usr/bin/clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         Path(__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp", "-o", binary],
        check=True, timeout=60)
    run([binary, str(DENOMINATOR)] if dense else [binary], check=True, timeout=150)


def check_reference(folder, endpoint):
    """Run the independent twelve-field reference at the exact trial offsets."""
    from gfn_discovery_rotated_t4 import arm_header

    header = arm_header({"trial": "both", "control": "control"}[endpoint])
    for name in (CONSTANTS, WEIGHTS):
        assert (folder/name).read_text().replace("#pragma once", "") in header
    schedule = header.split("using timing::U;\n")[-1]
    assert schedule.startswith("\nconstexpr char exponent_bits")
    reference_schedule(folder, schedule)


def reference_schedule(folder, schedule):
    """Replay a supplied proof prefix on the short unscaled ring."""
    from gfn_discovery_ordinary_ntt import CHECK
    from gfn_five_sources import _replace

    (folder/"parity_schedule.h").write_text(schedule)
    (folder/"ordinary_transform.hpp").write_text(CHECK.split("Image direct(")[0])
    host_source = (ROOT/"gfn_discovery_ordinary_host.cpp").read_text()
    host_source = _replace(host_source, "4*length*base_value*base_value",
                           "length*(3*base_value/2)*(3*base_value/2)")
    host_source = _replace(host_source, "abs(result[i])<=2*base_value",
                           "2*abs(result[i])<=3*base_value")
    start = host_source.index("    const Big prefix =")
    end = host_source.index("\n}", start)
    chain = """
    verify(Big(std::string(exponent_bits,29),2));
    for (int offset : {29,1613}) {
        for (int i=0; i<1584; ++i) step(exponent_bits[offset+i]=='1' ? 3 : 1);
        verify(Big(std::string(exponent_bits,offset+1584),2));
    }
    for (int i=0; i<1537; ++i) step(1);
    verify(Big(std::string(exponent_bits,3197),2)<<1537);
    std::puts("4733 ordinary transitions at n=32, four independent powers");
"""
    source = folder/"reference.cpp"
    source.write_text(host_source[:start]+chain+host_source[end:])
    binary = folder/"reference"
    run(["/usr/bin/clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         source, "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=60)
    run([binary], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checkpoint and range checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--endpoint", choices=("low", "high", "trial", "control"), default="trial")
    cli.add_argument("--dense", action="store_true")
    cli.add_argument("--device-check", action="store_true")
    cli.add_argument("--ordinary", action="store_true")
    args = cli.parse_args()
    if args.ordinary and args.endpoint not in ("control", "trial"):
        cli.error("The two timing inputs have ordinary schedules")
    check_plans()
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        stage(directory, args.endpoint)
        if args.device_check:
            device_check(directory)
        if args.ordinary:
            check_reference(directory, args.endpoint)
        if args.dense or not args.ordinary:
            host(directory, args.dense)
