"""Replay the linked B, chain and alternate segment launches without a CUDA SDK."""

from argparse import ArgumentParser
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_match_preflight import DECLARATIONS
from gfn_discovery_middle_reference import check_header
from gfn_discovery_mont_pair import FUNNEL
import gfn_discovery_shift_launch as sdk
from gfn_family_ordinal_link import LINK, UNIT
from gfn_family_spacing_check import exponent, plan
from gfn_family_spacing_launch import recorder
from gfn_five_sources import _replace


ARMS = {"B": "both", "C": "chain", "A": "alternate"}
WIDTHS = (1584, 2442)

# A flipped exponent bit still encodes a legal multiplier. Compare the replay
# against the last verified launch string, independently of argument validation.
FLIPPED = r"""
        const auto correct = trace;
        broken.back() = 4 - factors[span-1];
        trace.clear();
        const int prior = transitions;
        advance(image, broken.data(), width, true);
        assert(transitions == prior+width && !events);
        assert(image.parity == planes[0] && image.next == planes[1]);
        assert(trace.size() == correct.size() && trace != correct);
        assert(trace.back() == (correct.back() == '1' ? '3' : '1'));
        assert(trace.compare(0, trace.size()-1, correct, 0, correct.size()-1) == 0);
        flipped_steps += width;
        std::printf("Last factor 2 rejected before launch, flipped bit changed only final carry %c to %c\n",
                    correct.back(), trace.back());
"""


def trace_source(name):
    """Use the same geometry, pointer checks and comparison strings for all arms."""
    src = recorder(WIDTHS)
    src = src.replace("both_segment", f"{name}_segment")
    src = _replace(src, "reuse_transform::detail::both", f"reuse_transform::detail::{name}")
    src = _replace(src, "B calls", "segment calls")
    src = _replace(src, "int main() {", "int main() {\n    int flipped_steps = 0;")
    src = _replace(src, "std::vector<unsigned> broken(width, 1);",
                   """std::vector<unsigned> broken(factors+span-width, factors+span);
        const int before_bad = transitions;""")
    src = _replace(src, "catch (const std::exception&) {", """catch (const std::invalid_argument& error) {
        assert(std::strcmp(error.what(), "unsupported parity multiplier") == 0);""")
    src = _replace(src, "assert(trace.empty());", """assert(trace.empty() && transitions == before_bad);
        assert(image.parity == planes[0] && image.next == planes[1]);""")
    anchor = "width, samples, calls, issued);"
    src = _replace(src, anchor, anchor + FLIPPED)
    return _replace(src, "transitions == rejected*span", "transitions == rejected*span+flipped_steps")


def preflight(folder: Path):
    """Syntax-check both generated units and launch each actual host segment."""
    if not __debug__:
        raise RuntimeError("Enable the launch checks")
    folder = folder.resolve()
    trial = (folder/UNIT).read_text()
    dispatch = re.findall(r"case '([A-Z])':\s+run\(r,slot,(\w+)_segment::Buffers\{", trial)
    assert len(dispatch) == len(ARMS) and dict(dispatch) == ARMS
    prefix = check_header((folder/"parity_schedule.h").read_text())
    bits = exponent(plan().radix).digits(2)
    assert bits.startswith(prefix) and len(bits) == (1 << 20)+1

    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        runtime = sdk.RUNTIME+sdk.WARP+sdk.EXTRA+sdk.SHUFFLE+sdk.HOST+DECLARATIONS+FUNNEL
        (work/"cuda_runtime.h").write_text(runtime)
        (work/"cooperative_groups.h").write_text(sdk.STUB)
        (work/"sys").mkdir()
        (work/"sys/random.h").write_text("#pragma once\n")
        flags = [sdk.CLANG, "-std=c++17", "-I.", "-I", folder, "-x", "cuda",
                 "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib"]
        for unit in (UNIT, LINK):
            run([*flags, "-isystem", "/opt/homebrew/include", "-fsyntax-only", folder/unit],
                cwd=work, check=True, timeout=30)
        host = [*flags, "--cuda-host-only", "-fsanitize=undefined", "-fsanitize-trap=undefined", "-c"]
        run([*host, folder/LINK, "-o", "link.o"], cwd=work, check=True, timeout=30)
        for label, name in ARMS.items():
            (work/"trace.cu").write_text(trace_source(name))
            run([*host, "trace.cu", "-o", "trace.o"], cwd=work, check=True, timeout=30)
            run(["/usr/bin/clang++", "trace.o", "link.o", "-o", "trace"],
                cwd=work, check=True, timeout=30)
            print("Recording", label, name, flush=True)
            run([work/"trace"], cwd=work, input=bits[1:], text=True, check=True, timeout=30)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    preflight(parser.parse_args().folder)
