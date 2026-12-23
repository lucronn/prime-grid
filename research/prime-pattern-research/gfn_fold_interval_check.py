"""Replay both generated fold workers against independent signed terminal data and CUDA output."""

from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path
from random import Random
import re
from subprocess import run
import sys
from tempfile import TemporaryDirectory

from gfn_direct_sass import path
from gfn_floor_interval_preflight import ISOLATED
from gfn_fold_interval_replay import configuration, parser
from gfn_fold_interval_t4 import KERNEL, TRANSFORM, gfn_t4, sustained
import gfn_half_fold_check as oracle
from gfn_warp_quartet import COMPILER


CHECK = r"""
#include "gfn_fold_transform.cuh"
#include <cassert>
#include <iostream>

int main() {
    using namespace fold_transform;
    std::vector<Bank> banks(1);
    int edges = 0, checks = 0;
    for (U field : primes) {
        detail::make_roots(banks.data(),field);
        const S q = field, nq = banks[0].first[0].quotient;
        assert(nq == -q);
        constexpr int64_t K = int64_t(1)<<30;
        // Probe both sides of every shift discontinuity, including signed limits.
        for (int j=-4; j<=4; ++j) {
            for (int delta=-2; delta<=2; ++delta) {
                const int64_t value = j*K/2+delta;
                if (value < -2*K || value >= 2*K) continue;
                const S v = S(value);
                const auto floor_div = [](int64_t a) { return a/K-(a%K<0); };
                assert(detail::fold(v,nq)==value-q*floor_div(value));
                assert(detail::lift_negative(v,nq)==value+(value<0 ? q : 0));
                if (value>=-3*K/2 && value<3*K/2)
                    assert(detail::half_fold(v,nq)==value-q*floor_div(value+K/2));
                ++edges;
            }
        }
        assert(detail::fold(-1,0)!=q-1 && detail::lift_negative(-1,q)!=q-1);
        int count;
        assert(std::cin >> count);
        for (int k=0; k<count; ++k) {
            int index;
            S input[16], expected[16];
            assert(std::cin >> index);
            for (S& v : input) assert(std::cin >> v);
            for (S& v : expected) assert(std::cin >> v);
            detail::terminal(input,q,banks.data(),deep+index);
            for (int i=0; i<16; ++i) {
                assert(input[i]==expected[i]);
                ++checks;
            }
        }
    }
    assert(checks==80256);
    std::cout << "Signed boundary cases " << edges << ", exact terminal outputs " << checks << '\n';
}
"""


def fixtures():
    rng = Random(202612212342)
    for q in oracle.fields():
        rows = []
        for index in oracle.INDICES:
            root = oracle.terminal_root(q, index)
            inverse, t = oracle.encode(pow(root[0], -1, q), q)
            for raw in oracle.samples(oracle.terminal_bound(q), q, rng):
                positive, _ = oracle.square(raw[:8], 1, oracle.MASK, root, q)
                negative, _ = oracle.square(raw[8:], -1, 0xff, root, q)
                negative = [oracle.half_fold(value, q) for value in negative]
                lo, hi = [], []
                for a, b in zip(positive, negative, strict=True):
                    lo.append(a+b-q*((a+b)//oracle.K))
                    hi.append((a-b)*inverse-q*(((a-b)*t)//oracle.R))
                rows.append(" ".join(map(str, (index, *raw, *lo, *hi))))
        yield str(len(rows))
        yield from rows


def stage(root):
    headers = []
    for point in ("one", "four"):
        folder = root/point
        folder.mkdir()
        trial = configuration(point)
        data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
        assert len(data) == len(trial.files) == 59
        for name, text in data.items():
            (folder/name).write_text(text)
        result = run([sys.executable, "-I", "-B", "-S", "-c", ISOLATED, Path(trial.driver).stem],
                     cwd=folder, capture_output=True, check=True, timeout=10)
        build = trial.build("g++-13", False)
        assert json.loads(result.stdout) == [trial.identity, list(trial.files), build,
                                             trial.build("g++-13", True), trial.success, trial.window]
        (folder/"compile.json").write_text(json.dumps(build))
        bits = parser.check_sources(point, folder, gfn_t4.sources(folder, trial.files))
        assert len(bits) == 3197 and bits[29:1613].count("1") == {"one": 784, "four": 796}[point]
        headers.append((data[TRANSFORM], data["gfn_oriented.cuh"], data["gfn_dither_ntt.h"]))
        # Only the input bank, namespaces and data layout change in the two timed paths.
        control, revised = data[sustained.SEGMENT].split("// Included in pair_trial")[1:]
        control = control[control.index("double ring_slice("):]
        revised = revised[revised.index("double fold_slice("):]
        revised = revised.replace("fold_transform::Bank* bank, ", "").replace("bank", "engine.roots")
        revised = revised.replace("fold_transform::detail", "pair_transform::oct_detail")
        revised = revised.replace("fold_ring", "ring").replace("fold_slice", "ring_slice")
        assert revised.strip() == control.strip()
        pipeline = data[KERNEL].replace("fold_transform::detail", "pair_transform::oct_detail")
        assert pipeline.replace("fold_transform", "pair_transform").replace("fold_ring", "ring") == data[sustained.KERNEL]
    assert headers[0] == headers[1]
    with TemporaryDirectory() as tmp:
        program = Path(tmp)/"verify"
        run([*COMPILER, "-I", root/"one", "-x", "c++", "-", "-o", program],
            input=CHECK, text=True, check=True, timeout=30)
        run([program], input="\n".join(fixtures())+"\n", text=True, check=True, timeout=20)


def read_assembly(folder):
    kernels = {}
    for body in (folder/"assembly.txt").read_text().split("Function : ")[1:]:
        name = body.splitlines()[0].strip()
        if not name.startswith(("_ZN4ring8pipeline", "_ZN9fold_ring8pipeline",
                                "_ZN14fold_transform6detail", "_ZN14pair_transform10oct_detail")):
            continue
        ins = []
        for address, text in re.findall(r"/\*([a-f0-9]+)\*/\s+([^;\n]+);", body):
            assert int(address, 16) == 16*len(ins)
            ins.append(" ".join(text.replace(".reuse", "").split()))
        assert name not in kernels
        kernels[name] = ins
    assert len(kernels) == 10
    return kernels


def ring_ops(ins, revised):
    """Bound the compared sections by the branch destinations on this compiler build."""
    if revised:
        carry, dispatch, forward, held, inverse, end = 593, 1304, 1325, 2049, 2758, 3483
        entries = (91, 86, 1322, 1319, 1324)
    else:
        carry, dispatch, forward, held, inverse, end = 591, 1270, 1285, 2091, 2878, 3682
        entries = (90, 85, 1282, 1279, 1284)
    targets = (carry, dispatch, held, inverse, end)
    for entry, target in zip(entries, targets, strict=True):
        assert " BRA " in ins[entry] and int(ins[entry].split()[-1], 16) == target*16
    for stop in (dispatch, held, inverse):
        assert ins[stop-1] == "BRA "+hex(16*end)
    assert ins[end+2].endswith(" EXIT")
    roles = [(carry, dispatch, 32*16*128), (forward, held, 22*16*128),
             (held, inverse, 22*16), (inverse, end, 22*16*127)]
    ops = Counter()
    for lo, hi, warps in roles:
        body = Counter()
        for line in ins[lo:hi]:
            op = line.split()[int(line.startswith("@"))]
            if op.startswith(("CALL", "BRA", "JMP", "RET", "BRX", "EXIT")):
                assert op == "BRA.DIV" or line == "BRA "+hex(end*16)
            body[op] += 1
            ops[op] += warps
        assert body["BAR.SYNC"] == (2 if lo == carry else 1)
        assert body["SHFL.BFLY"] == 8*body["BRA.DIV"] == (0 if lo == carry else 8)
        assert body["STG.E.SYS"] == (11 if lo == carry else 16)
    return ops


def audit(root):
    """Check emitted code from the two complete executables without a GPU."""
    for point in ("one", "four"):
        folder = root/point
        trial = configuration(point)
        parser.check_sources(point, folder, gfn_t4.sources(folder, trial.files))
        kernels = read_assembly(folder)
        log = (folder/"full_compiler.txt").read_text()
        for threads, kib, prefix in parser.KERNELS:
            label, = (v for v in log.split("Function properties for _ZN") if v.startswith(prefix))
            assert " 0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in label.splitlines()[1]
            regs, shared = map(int, re.search(r"Used (\d+) registers,[^\n]*?(\d+) bytes smem", label).groups())
            assert kib*1024 == shared
            if threads == 512 or kib == 17:
                assert regs <= (64 if threads == 512 else 80)
        for revised in (False, True):
            tag = "14fold_transform6detail" if revised else "14pair_transform10oct_detail"
            prefix = "9fold_ring" if revised else "4ring"
            middle, = [v for k,v in kernels.items() if k.startswith("_ZN"+tag+"6middle")]
            ops, spans, predicates = path(middle[:middle.index("EXIT")+1])
            assert (spans, predicates) == (([], 0) if revised else ([106,107,108,102], 520))
            for mult in (1, 3):
                body, = [v for k,v in kernels.items() if k.startswith(f"_ZN{prefix}8pipelineILi{mult}E")]
                all_ops = ring_ops(body, revised)
                all_ops.update({op: count*45056 for op,count in ops.items()})
                products = [all_ops[op]+all_ops[op+".U32"] for op in ("IMAD", "IMAD.HI", "IMAD.WIDE")]
                print(point, prefix, mult, "body visits", all_ops.total(),
                      "low, high, wide", *products, "IMAD.X", all_ops["IMAD.X"],
                      "global reads", sum(v for op,v in all_ops.items() if op.startswith("LDG.")))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and compiler checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("action", choices=("stage", "audit"))
    cli.add_argument("folder", type=Path)
    args = cli.parse_args()
    if args.action == "stage":
        stage(args.folder)
    else:
        audit(args.folder)
