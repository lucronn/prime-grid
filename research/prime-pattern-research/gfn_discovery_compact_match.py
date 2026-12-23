"""Replay two GMP schedules and all checkpoint multipliers on the compact carry.

Run with the one-thread offline Python prefix in gfn_direct_sass.md.
Only the small host ring changes length. Its convolution normalization
still uses the physical transform length, as in gfn_discovery_even_match.
"""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_compact_lift as lift
import gfn_discovery_even_match as match
from gfn_discovery_even_chain import check_bridges
from gfn_discovery_parity_check import N, R
from gfn_dither_device import initializer
from gfn_five_sources import _replace


def ratios(original, trial, compact):
    """Check each scale independently of the generated row constants."""
    assert (original.d, original.radix, original.s, original.t) == (
        trial.d, trial.radix, trial.s, trial.t)
    assert len(original.fields) == len(trial.fields) == 11
    forward, backward, normalization = [], [], []
    for j, (old, new) in enumerate(zip(original.fields, trial.fields, strict=True)):
        q, old_base, target, source = old
        r, new_base, goal, destination = new
        assert q == r and target == goal == (1 if j < 5 else R)
        assert 0 < source < q and 0 < destination < q
        if j < 5:
            assert new_base == 2*old_base == trial.parts[j]
            expected = pow(2, -1, q)
        else:
            assert new_base == trial.s*trial.cofactors[j-5]
            expected = -(1 << (46 if compact else 15)) % q
        gain = destination*pow(source, -1, q) % q
        undo = source*pow(destination, -1, q) % q
        assert gain*undo % q == 1 and gain**2 % q == expected
        scale = (N//8)*pow(R, -1, q) % q
        assert scale*source**2*old_base % q == target % q
        assert scale*destination**2*new_base % q == target % q
        assert scale*source**2*new_base % q != target % q
        forward.append(gain)
        backward.append(undo)
        normalization.append(scale)
    return forward, backward, normalization


def bridge_plan(original):
    trial = lift.CompactPlan(original)
    ratios(original, trial, True)
    return trial


def cases(source):
    """Extend the existing trajectories without copying their power or CRT oracle."""
    common, marker, body = source.partition("struct Pair {")
    assert marker and body.count("struct Pair {") == 0
    body = _replace(marker+body, "} // namespace\n\nint main() {", "void run_checks() {")
    # A change from paired to direct dots alone must preserve signed words.
    # The two projection formulas may round differently, so each has its
    # own trajectory and is compared in ordinary units after every step.
    body = _replace(body,
        "candidate = step(candidate,draws,trial::recover<A>,trial::project<A>,trial::emit<A>);",
        """const auto next = step(candidate,draws,trial::recover<A>,trial::project<A>,trial::emit<A>);
        if constexpr (compare_dots) {
            const auto direct = step(candidate,draws,other::recover<A>,other::project<A>,other::emit<A>);
            assert(next.words==direct.words && next.bits==direct.bits);
        }
        candidate = next;""")
    body = _replace(body, "std::mt19937 rng(20261222+multiplier);", """constexpr uint64_t seed = 20261223071ULL;
    std::seed_seq stream{uint32_t(seed),uint32_t(seed>>32),uint32_t(multiplier)};
    std::mt19937 rng(stream);""")
    body = _replace(body, "    draws.back() =", """    draws[0] = 4;
    draws[1] = 65532;
    draws.back() =""")
    body = _replace(body, "    reject(pair.candidate,ordinary(pair.expected));",
                    """    reject(pair.candidate,ordinary(pair.expected));
    if constexpr (compact) {
        // ::backward is the old 15-bit conversion in the archived harness.
        reject(rescale(pair.candidate,::backward),ordinary(pair.expected));
    }""")
    body = _replace(body, '", rejected faults 13\\n"',
                    '", rejected faults " << (compact ? 14 : 13) << "\\n"')
    return common, body


def stage(folder, original):
    match.stage(folder, original)
    constants = (folder/"match.hpp").read_text()
    controls = {}
    includes = []
    for arm in ("short", "straight", "packed", "linear", "high"):
        trial, header, params = lift.implementation(original, arm)
        compact = arm in ("packed", "linear", "high")
        factors = ratios(original, trial, compact)
        if compact in controls:
            assert controls[compact] == factors
        else:
            controls[compact] = factors
        header = _replace(header, "(1u<<20)", str(match.LENGTH//2))
        header = _replace(header, "namespace direct {", f"namespace carry_{arm} {{")
        header = _replace(header, "#include <gfn_discovery_direct_plan.h>", params)
        (folder/f"{arm}.hpp").write_text(header)
        includes.append(f'#include "{arm}.hpp"')

    short, packed = controls[False], controls[True]
    for name, values in zip(("forward", "backward", "normalization"), short, strict=True):
        assert f"constexpr unsigned {name}[11] = {initializer(values)};" in constants
    assert short[2] == packed[2]
    assert short[1][:5] == packed[1][:5]
    assert all(a != b for a, b in zip(short[1][5:], packed[1][5:], strict=True))

    # One translation unit per multiplier. Share the ordinary oracle, the
    # physical normalization, the K header and the full exponent prefix.
    common, body = cases(Path(match.__file__).with_suffix(".cpp").read_text())
    (folder/"cases.inc").write_text(body)
    common = _replace(common, '#include "trial.hpp"', "\n".join(includes))
    source, calls = [common], []
    for arm, other in (("short", "straight"), ("packed", "linear"), ("high", "high")):
        compact = arm != "short"
        source.append(f"namespace test_{arm} {{")
        source.append(f"namespace trial = ::carry_{arm};")
        source.append(f"namespace other = ::carry_{other};")
        source.append(f"constexpr bool compact = {int(compact)};")
        source.append(f"constexpr bool compare_dots = {int(arm != other)};")
        if compact:
            source.append(f"constexpr unsigned forward[11] = {initializer(packed[0])};")
            source.append(f"constexpr unsigned backward[11] = {initializer(packed[1])};")
        source.extend(['#include "cases.inc"', "}"])
        label = arm if arm == other else f"{arm} and {other}"
        calls.append(f'    std::cout << "{label}\\n";')
        calls.append(f"    test_{arm}::run_checks();")
    source.extend(["} // namespace", "int main() {", *calls, "}"])
    path = folder/"compact.cpp"
    path.write_text("\n".join(source)+"\n")
    return path


def check(original):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        source = stage(folder, original)
        binary = folder/"compact"
        run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all",
             "-I", folder, "-I", Path(match.__file__).parent,
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             source, "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=45)
        run([binary], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable bridge and trajectory checks")
    check(match.parity.plan())
    check(match.ordinary.plan())
    check_bridges(bridge_plan)
