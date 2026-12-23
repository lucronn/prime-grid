"""Match the emitted K and single-dot carries to identical ordinary powers."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_continuous_t4 as continuous
import gfn_discovery_even_one as one
import gfn_discovery_joint_reference as joint
import gfn_discovery_ordinary as ordinary
import gfn_discovery_parity_kernel as parity
from gfn_discovery_parity_check import N, R
from gfn_dither_device import initializer
from gfn_five_sources import _replace


LENGTH = 16


def stage(folder, original):
    trial = one.one_plan(original, bits=15)
    powers = joint.exponent(original) if original.d == 484 else continuous.exponent()
    (folder/"gfn_discovery_ordinary_constants.h").write_text(ordinary.constants(LENGTH, p=original))
    for name, header, params in (
        ("control", parity.carry(), (parity.parameters(original, a) for a in (1, 3))),
        ("trial", one.carry(bits=15), (one.parameters(trial, a) for a in (1, 3))),
    ):
        # Only change the parity stride, private namespace and parameter include.
        header = _replace(header, "(1u<<20)", str(LENGTH//2))
        header = _replace(header, "namespace direct {", f"namespace {name} {{")
        header = _replace(header, "#include <gfn_discovery_direct_plan.h>", "".join(params))
        (folder/f"{name}.hpp").write_text(header)

    gains, inverse, normalization = [], [], []
    for old, new in zip(original.fields, trial.fields, strict=True):
        q = old[0]
        assert q == new[0] and old[-1] != new[-1]
        gains.append(new[-1]*pow(old[-1], -1, q) % q)
        inverse.append(old[-1]*pow(new[-1], -1, q) % q)
        normalization.append((N//8)*pow(R, -1, q) % q)
        assert gains[-1]*inverse[-1] % q == 1
        for _, denominator, target, scale in (old, new):
            assert (normalization[-1]*scale**2*denominator-target) % q == 0
    (folder/"match.hpp").write_text(f"""
constexpr char exponent[] = "{powers}";
constexpr unsigned forward[11] = {initializer(gains)};
constexpr unsigned backward[11] = {initializer(inverse)};
constexpr unsigned normalization[11] = {initializer(normalization)};
""")


def check(original):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        stage(folder, original)
        binary = folder/"match"
        run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             Path(__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp", "-o", binary],
            check=True, timeout=45)
        run([binary], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable scale and schedule checks")
    check(parity.plan())
    check(ordinary.plan())
