"""Compare two straight-line SM75 carry extracts using Clang 22, without a GPU.

Counts describe virtual PTX before assembly. Register allocation, spills,
occupancy, execution time and the surrounding transform need separate tests.
"""

import argparse
from collections import Counter
from pathlib import Path
import re
import subprocess


SOURCE = Path(__file__).with_suffix(".cu")
THREADS = 5120 * 128


def compile_ptx(clang, biased):
    # Clang defaults to PTX 4.2 without a toolkit. Turing requires at least 6.3.
    command = [
        clang, "-x", "cuda", "--cuda-device-only", "--cuda-gpu-arch=sm_75",
        "-nocudainc", "-nocudalib", "-Xclang", "-target-feature", "-Xclang", "+ptx78",
        "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror",
        f"-DUSE_TABLE={int(biased)}", "-S", "-o", "-", str(SOURCE),
    ]
    return subprocess.check_output(command, text=True)


def summarize(ptx, biased):
    if ".version 7.8" not in ptx or ".target sm_75" not in ptx or ptx.count(".entry ") != 1:
        raise ValueError("expected a single T4 kernel using PTX 7.8")
    # Count the short inline assembly statements as well as LLVM's output.
    lines = [line.partition("//")[0].strip() for line in ptx.splitlines()]
    body = [line for line in lines if line.endswith(";") and not line.startswith(".")]
    if body.count("bar.sync 0;") != 1:
        raise ValueError("expected one synthetic handoff")
    barrier = body.index("bar.sync 0;")
    mix = Counter(line.split()[0].rstrip(";") for line in body)
    if any(op.startswith(("@", "bra", "call")) or ".local." in op for op in mix):
        raise ValueError("expected fully unrolled code with no local-memory accesses")

    # Before the barrier: one packed width mask plus eight (u, S.low32, S.top64).
    # After: eight incoming carries. Each table plane adds two packed u32s.
    words = 2 if biased else 0
    before, after = body[:barrier], body[barrier+1:]
    memory = Counter()
    for phase, loads32, loads64, stores64 in ((before, 9+words, 16, 8), (after, words, 8, 24)):
        actual = Counter()
        for line in phase:
            op = line.split()[0]
            if op.startswith(("ld.global.", "st.global.")):
                actual[op[:2], int(op[-2:])] += 1
        if actual != Counter({("ld", 32): loads32, ("ld", 64): loads64, ("st", 64): stores64}):
            raise ValueError(f"unexpected global memory mix {actual}")
        memory.update(actual)

    def names(phase):
        return set(re.findall(r"%(?:rd|r|p)[0-9]+", "\n".join(phase)))

    # Straight-line LLVM PTX uses fresh names. Count the names on both sides,
    # including address temporaries. These are virtual values of mixed widths.
    crossing = names(before) & names(after)
    counts = {
        "PTX per thread": len(body),
        "Before barrier": len(before),
        "After barrier": len(after),
        "Global load bytes": 4*memory["ld", 32] + 8*memory["ld", 64],
        "Global store bytes": 8*memory["st", 64],
        "Shared names %r (32 bit)": sum(re.fullmatch(r"%r\d+", x) is not None for x in crossing),
        "Shared names %rd (64 bit)": sum(x.startswith("%rd") for x in crossing),
        "Shared names %p (predicate)": sum(x.startswith("%p") for x in crossing),
    }
    return counts, mix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clang", default="/opt/homebrew/opt/llvm@22/bin/clang")
    args = parser.parse_args()
    version = subprocess.check_output([args.clang, "--version"], text=True).splitlines()[0]
    print(version, "sm_75 PTX 7.8")
    base, base_ops = summarize(compile_ptx(args.clang, False), False)
    biased, biased_ops = summarize(compile_ptx(args.clang, True), True)
    print(f"{'Eight pairs per thread':30} {'Balanced':>8} {'Biased':>8} {'Delta':>8}")
    for left, right in ((base, biased), (base_ops, biased_ops)):
        for name in sorted(left.keys() | right.keys()):
            a, b = left[name], right[name]
            print(f"{name:30} {a:8d} {b:8d} {b-a:+8d}")
    extra = biased["Global load bytes"] - base["Global load bytes"]
    print("Extra requested bytes for one 5120-line pass", THREADS*extra)
    print("Counts precede assembly. Physical registers, spills, occupancy and timing are unmeasured.")


if __name__ == "__main__":
    main()
