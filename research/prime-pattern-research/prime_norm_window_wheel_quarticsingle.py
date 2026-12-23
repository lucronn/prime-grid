"""Test the one-comparison sum inside the short product and production butterflies."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import re
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticrotation as rotation


HERE = Path(__file__).resolve().parent
PROBE = Path(__file__).with_suffix(".cpp")
CLANG = "/opt/homebrew/opt/llvm@22/bin/clang++"
FIELDS = [p for p, _, _ in (*rotation.limb.FIELDS, *rotation.limb.CONFIRM_FIELDS)]
SELECTOR = "if constexpr (std::is_same_v<decltype(P), SingleComparison>)"


def ptx(folder, p, header):
    device = header.replace("#define BOTH inline",
                            "#define BOTH __attribute__((device,always_inline)) inline")
    (folder/"row_primitives.hpp").write_text(device)
    program = check_output([
        CLANG, "--cuda-device-only", "-nocudainc", "-nocudalib", "--cuda-gpu-arch=sm_75",
        "-Xclang", "-target-feature", "-Xclang", "+ptx75", "-std=c++17", "-x", "cuda",
        "-O3", "-S", "-I", folder, "-I", HERE, f"-DFIELD={p}ULL", PROBE, "-o", "-",
    ], text=True)
    results = {}
    for name, body in re.findall(r"\.entry (\w+)\(.*?\n\{(.*?)\n\}", program, re.S):
        counts = Counter(re.findall(r"^\s*([a-z][\w.]*)\s*[^;\n]*;", body, re.M))
        assert counts["ret"] == 1 and not counts["call"]
        results[name] = counts
    assert set(results) == {"addition", "product", "forward", "inverse"}
    return results


def replay(folder, single):
    (folder/"row_primitives.hpp").write_text(single)
    (folder/"single_fields.hpp").write_text("".join(f"verify<{p}ULL>();\n" for p in FIELDS))
    exe = folder/"replay"
    build = ["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-DQUARTER_TURN",
             "-I", folder, "-I", HERE, "-o", exe]
    outputs = []
    sanitizer = ["-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all"]
    for flags, instrumented in ((sanitizer, True), (["-O3"], False)):
        run([*build, *flags, PROBE], check=True)
        output = check_output([exe], text=True)
        outputs.append(output)
        run([*build, *flags, Path(rotation.__file__).with_suffix(".cpp")], check=True)
        args = [exe, "instrumented"] if instrumented else [exe]
        lines = check_output(args, text=True).splitlines()
        assert sum(line.startswith("CHECK ") for line in lines) == len(FIELDS)
        if not instrumented:
            assert "QUARTER 524288 510" in lines
            assert sum(line.startswith("TIME ") for line in lines) == 192
    assert outputs[0] == outputs[1]
    print(outputs[0], end="")
    print("Independent radix-two replay, dense basis and UBSan passed")


def fold_turns(header):
    """Select the production folded butterfly for all host row calls."""
    signature = "template<bool inverse, auto P, bool fold = false>"
    assert header.count(signature) == 1
    return header.replace(signature, signature.replace("false", "true"))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--fold", action="store_true", help="compare folded signs to the one-comparison row")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="quartic-single-") as tmp:
        folder = Path(tmp)
        rotation.header(folder, "quarter")
        baseline = (folder/"row_primitives.hpp").read_text()
        # The independent host oracle passes an untagged modulus. Force
        # the production branch in this isolated copy for the whole row.
        assert baseline.count(SELECTOR) == 1
        single = "#define QUARTIC_SINGLE\n" + baseline.replace(SELECTOR, "if constexpr (true)")
        if args.fold:
            baseline, single = single, fold_turns(single)
        replay(folder, single)
        for p in FIELDS:
            old = ptx(folder, p, baseline)
            new = ptx(folder, p, single)
            for name, before in old.items():
                after = new[name]
                assert before["mad.wide.u32"] == after["mad.wide.u32"]
                assert before["mad.wide.u32"] == {"addition": 0, "product": 6,
                                                  "forward": 24, "inverse": 24}[name]
                print(p, name, before.total(), after.total(), "comparisons",
                      sum(n for op, n in before.items() if op.startswith("setp.")),
                      sum(n for op, n in after.items() if op.startswith("setp.")))
                if args.fold and name in ("addition", "product"):
                    assert after == before
                else:
                    assert after.total() < before.total()


if __name__ == "__main__":
    main()
