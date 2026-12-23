"""Check uniform scaled publication, cold restore and fresh redraw on the exchange."""
from argparse import ArgumentParser
from math import gcd
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import gfn_discovery_rotated_checkpoint as checkpoint
from gfn_discovery_boundary import TABLES
from gfn_discovery_five_exchange import Exchange, FIXED, M, N, R, S, first, second
from gfn_five_sources import _replace

ROOT = Path(__file__).parent


def stage(folder, plan):
    """The transform preweights the first five fields after checkpoint restore."""
    assert plan.n == N and plan.fields[:5] == FIXED
    assert gcd(pow(plan.base, N, S)+1, S) == 1
    assert 3*S < plan.base < 3*S*16384
    scales = [plan.scale_at(j, 0) for j in range(11)]
    assert scales[:5] == [1]*5
    for q, k, sigma in zip(plan.right, plan.kappa, scales[5:], strict=True):
        assert ((N//8)*S*k*(plan.t//q)*sigma**2+R**2*M) % q == 0
    fields = [(q, 0, 0, sigma) for q, sigma in zip(plan.fields, scales, strict=True)]
    params = SimpleNamespace(radix=plan.base, fields=fields, s=S, d=plan.d)
    (folder/TABLES).write_text(checkpoint.tables(params))
    (folder/checkpoint.CONSTANTS).write_text(checkpoint.constants(params))


def replay(folder, plan, device=False):
    stage(folder, plan)
    print("Exchange checkpoint d, uniform scales", plan.d, [plan.scale_at(j, 0) for j in range(11)])
    if device:
        checkpoint.device_check(folder)
    # Retain the existing GMP threshold and damage suite without the separate
    # fourth-power transform, whose compact fields, scales and witness differ.
    original = (ROOT/"gfn_discovery_rotated_checkpoint.cpp").read_text()
    helpers = original[original.index("U residue("):original.index("void controls()")]
    controls = original[original.index("void controls()"):original.index("// Generate a/b")]
    controls = _replace(controls, "    int rejected = 0;", """    check_restart(
        ties, count, input, bits, wide, cold, restored, draws, digits, carry, fresh, next);
    int rejected = 0;""")
    (folder/"exchange_helpers.hpp").write_text(helpers)
    (folder/"exchange_controls.hpp").write_text(controls)
    binary = folder/"checkpoint"
    run(["/usr/bin/clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         Path(__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp", "-o", binary],
        check=True, timeout=60)
    run([binary], check=True, timeout=30)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exchange checkpoint checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=(484, 538, 638))
    parser.add_argument("--device-check", action="store_true", help="compile the four offline PTX entries")
    args = parser.parse_args()
    if args.case == 638:
        from gfn_discovery_five_exchange_native import geometry
        bases = [geometry()]
    else:
        bases = [make().radix for d, make in ((484, first), (538, second))
                 if args.case is None or args.case == d]
    for base in bases:
        with TemporaryDirectory() as work:
            replay(Path(work), Exchange(base, N), args.device_check)
