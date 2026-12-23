"""Build the mixed twelve-field replay with a two-stream packed carry."""

from collections import Counter
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_float_carry import FIXED, Plan, VARIABLE, bounds
from gfn_discovery_float_pack import dispatch, verify
from gfn_discovery_parity_dense import constants
from gfn_discovery_parity_kernel import ROOT, kernel, parameters
from gfn_discovery_parity_transform import parity_layout
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_skip_layers import arithmetic, padded_host, rounded


def seven_term_carry():
    """Use seven fixed terms. Pair the seventh with the lift on emission."""
    source = (ROOT/kernel.CARRY).read_text()
    for old, new, count in (
        ("[11]", "[12]", 5), ("<11;", "<12;", 2),
        ("[6]", "[7]", 7), ("<6;", "<7;", 2),
        ("[8]", "[9]", 2), ("paired<6>", "paired<7>", 2), ("paired<8>", "paired<9>", 1),
    ):
        assert source.count(old) == count
        source = source.replace(old, new)
    source = _replace(source, "Six raw words", "Seven raw words")
    source = _replace(source, "v[7] = 0;", "v[8] = 0;")
    source = _replace(source, "x.terms[7] = previous;", "x.terms[8] = previous;")
    return _replace(source, "W(I(x.terms[7])*previous)", "W(I(x.terms[6])*x.terms[7])")


def stage(folder):
    p = Plan([VARIABLE[i] for i in (0, 1, 10, 16, 21)], list(FIXED), 484, Counter())
    limits = bounds()
    (folder/"parity_constants.hpp").write_text(constants(p, limits=limits))
    (folder/kernel.CARRY).write_text(seven_term_carry())
    (folder/kernel.PLAN).write_text("".join(parameters(p, a) for a in (1, 3)))

    # Use the same eight individual integer transforms as the control.
    # Its header declares eleven fields and the final three slots are unused.
    integers = [q for q, *_ in p.fields[:8]]
    padding = [q for q in VARIABLE if q not in integers][:3]
    (folder/rounded.ARITHMETIC).write_text(arithmetic(integers+padding))
    (folder/rounded.LAYOUT).write_text(parity_layout())
    host = padded_host(True, row=True).split("#ifdef DITHER_COMBINED")[0]
    (folder/"octet_host.hpp").write_text(host.replace("namespace {", "namespace transform {"))
    start, inverse, forward, _ = dispatch()
    verify(start, inverse, forward)
    order = sorted(start, key=start.get)
    (folder/"stream_order.hpp").write_text("constexpr int order[] = "+initializer(order)+";\n")


def replay(folder):
    stage(folder)
    replay_prepared(folder)


def replay_prepared(folder):
    binary = folder/"float_chain"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fno-fast-math", "-ffp-contract=off", "-DCHAIN_REPLAY",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         Path(__file__).with_suffix(".cpp"), ROOT/"gfn_discovery_float_square.cpp",
         "-o", binary], check=True, timeout=90)
    run([binary], check=True, timeout=120)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable connected arithmetic checks")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
