"""Check the six-product fingerprint against full keys and independently verified hits."""

from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

from gfn_discovery_fingerprint_receipt import group, self_test
from gfn_discovery_fingerprint_t4 import HEADER, configuration, grid, windows
from gfn_discovery_grid_preflight import BUILTINS, HOST, RUNTIME, SERIAL_GATE, serial
from gfn_five_sources import _replace


# Feed exact boundary cases to the actual CUDA routines in the serial replay.
# Use a synthetic payload in which the two selected entries give one lookup
# and then fail full confirmation. The exact benchmark fixtures run afterwards.
BOUNDARIES = r"""
    const Big q = (Big(2251799811588095ULL)<<32) + 4185915393u;
    const W k = W(q>>22);
    const Position p(k);
    require(q==p.q && q*fingerprint::inverse128(q)==1,"inverse");
    const Big inverse = fingerprint::inverse128(q);
    auto tag = [inverse](Big x,Big y) {
        const Big u = inverse*y;
        return fingerprint::tag(U(x),U(x>>32),U(x>>64),U(u),U(u>>32),U(u>>64),U(u>>96));
    };
    const auto test = [&](Big x,Big y,U left,U r) {
        fingerprint::Table t{};
        std::fill(t.heads,t.heads+buckets,end);
        require(tag(x,y)==left && 0u-tag(q-x,y)==r,"tag carry");
        t.insert(left,2);
        Control c{};
        c.k=k;
        c.bits=83;
        Output out{};
        Hit h{};
        fingerprint::probe(t,p,screen.grid,c,k,0,r,&out,&h);
        require(!out.errors && out.checks==1 && !out.hits,"boundary lookup");
    };
    test(Big(1283752838157047ULL)<<32 | 4270294504u,Big(2111813741539496ULL)<<32 | 2283190130u,
         2976832061u,2976832070u);
    for (U delta : {0u,11u,16u}) {
        const Big y = (Big(1)<<(127-delta))%q*2%q;
        test(1,y,(~0u)>>delta,delta==0 ? 2 : (delta==11 ? 2097155 : 65538));
    }
"""


def layout(words):
    from array import array

    flat = array("I")
    flat.frombytes(bytes.fromhex(words))
    # Constant header, seed table and slot map, ten prefix levels, 220
    # common products and 859 pairs, followed by the direct and cached keys.
    pair_start = 16+2*grid.SEEDS+10+grid.PREFIX
    pairs = flat[pair_start:pair_start+859]
    for i, code in enumerate(pairs):
        a, b = code&1023, code>>10
        bound = 173 if i<223 else 119
        assert 0 < min(a,b) <= max(a,b) <= bound
    start = pair_start+859+2*grid.AXIS
    left = flat[start:start+grid.AXIS]
    right = flat[start+grid.AXIS:start+2*grid.AXIS]
    assert all(174 <= (code&1023) < 397 for code in left)
    assert all(120 <= (code&1023) < 438 for code in right)
    assert {(code>>10)&1023 for code in left} <= set(range(120,174))
    assert {(code>>10)&1023 for code in right} == set(range(1,120))-{3,4,5}
    assert sorted(code>>20 for code in right) == list(range(grid.AXIS))


def preflight(data, index):
    trial = configuration(index)
    assert set(data)==set(trial.files)
    assert len({k for r in (0,1) for _,k,_ in windows(r)})==32
    layout(data[grid.TABLE])
    self_test()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        worker = f"""
from gfn_discovery_grid_case import RUN
from gfn_discovery_fingerprint_t4 import configuration
t = configuration(RUN)
assert t.files == {trial.files!r} and t.identity == {trial.identity!r}
assert t.build("g++-13",False) == {trial.build("g++-13",False)!r}
assert t.build("g++",False) == {trial.build("g++",False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, timeout=10, check=True)
        (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+BUILTINS)
        run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I.", "-x", "cuda",
             "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "-include", "cuda_runtime.h",
             "-fsyntax-only", grid.UNIT], cwd=folder, check=True, timeout=30)
        gate = _replace(SERIAL_GATE, "if (arm) join<true>", "if (arm) fingerprint::screen")
        gate = _replace(gate, "else join<false>", "else join<true>")
        (folder/HEADER).write_text("#define FINGERPRINT_SERIAL\n"+data[HEADER])
        serial(folder, data, serial_gate=gate, parse_group=group, setup=BOUNDARIES)
    print("Verified layout, worker, sm_75 syntax, four boundaries and 14 paired windows")
