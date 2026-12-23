"""Compile and replay isolated inverse/forward steps on both constant encodings."""

from itertools import product
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_thirteen_binary import BANK, FIRST, K, R, WORD, centered, forward, inverse, roots, samples
from gfn_discovery_thirteen_mirror import SEED, emitted_cap, inverse_constants, missing, recover, twisted
from gfn_dither_columns_ptx import ROOT, RUNTIME, kernel_bodies
from gfn_pair_connected import COMPILER


MODES = ("Original", "Separate", "Shared", "Compact")
HEADER = '#include "gfn_discovery_thirteen_quartet.cuh"\nusing namespace quartet;\n'
ENTRY = """
extern "C" __global__ void NAME(const Input* x, Output* result, Plan p,
                                const Constant* back, const Constant* next, const S* codes) {
    const U i = blockIdx.x*blockDim.x+threadIdx.x;
    result[i] = apply<PARAMETERS>(x[i],p,back+4*i,next+2*i,codes+4*i);
}
"""
HOST = r"""
#include <iostream>

template<bool Montgomery, bool Large>
void check(const Input& inputs, const Plan& plan, const Constant* back,
           const Constant* next, const S* codes) {
    const Output outputs[] = {
        apply<Original,Montgomery,Large>(inputs,plan,back,next,codes),
        apply<Separate,Montgomery,Large>(inputs,plan,back,next,codes),
        apply<Shared,Montgomery,Large>(inputs,plan,back,next,codes),
        apply<Compact,Montgomery,Large>(inputs,plan,back,next,codes)
    };
    for (const auto& row : outputs) {
        for (const auto& v : {row.recovered,row.spectrum}) {
            std::cout << v.a << ' ' << v.b << ' ' << v.c << ' ' << v.d << ' ';
        }
    }
}

int main() {
    Plan p;
    while (std::cin >> p.q >> p.reciprocal) {
        Input input;
        for (auto v : {&input.inverse,&input.forward}) std::cin >> v->a >> v->b >> v->c >> v->d;
        for (bool mont : {false,true}) {
            Constant back[4], next[2];
            S codes[4];
            for (auto x : {&p.eta,&p.unit,&p.eta3,&p.negative_unit}) std::cin >> x->value >> x->aux;
            for (int j=0; j<4; ++j) {
                std::cin >> back[j].value >> back[j].aux;
                codes[j] = mont ? back[j].value : back[j].aux;
            }
            for (auto& x : next) std::cin >> x.value >> x.aux;
            if (!std::cin) return 1;
            if (mont) {
                if (p.q>(1<<30)) check<true,true>(input,p,back,next,codes);
                else check<true,false>(input,p,back,next,codes);
            } else {
                if (p.q>(1<<30)) check<false,true>(input,p,back,next,codes);
                else check<false,false>(input,p,back,next,codes);
            }
        }
        std::cout << '\n';
    }
}
"""


def encode(value, p, montgomery):
    if montgomery:
        c = centered(-WORD*value, p)
        return c, centered(c*pow(p, -1, WORD), WORD)
    c = centered(value, p)
    return c, (WORD*c+p//2)//p


def cases(rng):
    for _, powers in samples(rng):
        for p in BANK:
            eta, unit, eta3 = roots(p)
            for t in range(34):
                j = rng.randrange(1, R)
                while missing(j, powers, R) != 1:
                    j = rng.randrange(1, R)
                back = inverse_constants(-j-int(p in FIRST), powers, K-2, R, p)
                if t >= 32:
                    # A signed tie on the first return, under either A schedule.
                    value = next(c for c in range(1, 64) if encode(c, p, False)[1] % 8 == 0)
                    back = tuple(value*pow(eta, -i, p) % p for i in range(4))
                    v = encode(value, p, False)[1]
                    x = (-1)**t*(WORD//2)//(v & -v)
                    assert x*v % WORD == WORD//2 and abs(x) < 1 << 29
                    inv = raw = (x, 0, 0, 0)
                elif t < 16:
                    inv = tuple((1-2*((t >> k) & 1))*(p//2) for k in range(4))
                    raw = tuple((1-2*((t >> k) & 1))*emitted_cap(p) for k in range(4))
                else:
                    inv = tuple(rng.randint(-(p//2), p//2) for _ in range(4))
                    raw = tuple(rng.randint(-emitted_cap(p), emitted_cap(p)) for _ in range(4))
                phases = (back[2], back[0])
                data = [p, pow(p, -1, WORD), *inv, *raw]
                for method in (False, True):
                    for value in (eta, unit, eta3, -unit, *back, *phases):
                        data.extend(encode(value, p, method))
                yield data, inv, raw, back, phases


def host(folder):
    exe = folder/"check"
    run([*COMPILER, "-I", ROOT, "-x", "c++", "-", "-o", exe],
        input=HEADER+HOST, text=True, check=True, timeout=30)
    rows = list(cases(Random(SEED)))
    text = "".join(" ".join(map(str, row[0]))+"\n" for row in rows)
    result = run([exe], input=text, text=True, capture_output=True, check=True, timeout=30)
    tested = 0
    for (data, inv, raw, back, phases), line in zip(rows, result.stdout.splitlines(), strict=True):
        p = data[0]
        output = list(map(int, line.split()))
        assert len(output) == 64
        old = inverse(inv, back[0], p)
        new = recover(inv, back, p)
        for index in range(0, len(output), 8):
            original = index % 32 == 0
            expected = old if original else new
            returned = tuple(output[index:index+4])
            assert all(4*abs(x) <= 3*p and (x-y) % p == 0 for x, y in zip(returned, expected))
            assert expected == returned
            spectrum = forward(raw, p) if original else twisted(raw, phases, p)
            assert tuple(output[index+4:index+8]) == spectrum
            tested += 1
    print("Host inputs, checked outputs", len(rows), tested)


def compile_all(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    source = HEADER
    for mode, mont, large in product(MODES, (0, 1), (0, 1)):
        name = f"{mode}_{mont}_{large}"
        source += ENTRY.replace("NAME", name).replace("PARAMETERS", f"{mode},{mont},{large}")
    reports = {}
    for name, _, ops in kernel_bodies(folder, source):
        mode, mont, large = name.split("_")
        assert not any(code.startswith(("bra", "bar", "shfl")) for code in ops)
        def count(prefix):
            return sum(n for op, n in ops.items() if op.startswith(prefix))
        if int(mont):
            assert ops["mul.hi.s32"] == 18
        read = 4*ops["ld.global.b32"]+8*ops["ld.global.b64"]
        assert read == {"Original": 64, "Separate": 80, "Shared": 64, "Compact": 48}[mode]
        reports[mode, int(mont), int(large)] = (ops.total(), count("ld.global"), count("st.global"),
                                                read, count(("mul.", "mad.")))
    assert len(reports) == 16
    print("Virtual sites, global load/store, read bytes, mul/mad by size")
    for mont in (0, 1):
        for mode in MODES:
            small, large = (reports[mode, mont, i] for i in (0, 1))
            print("Montgomery" if mont else "Nearest", mode, small, large)
            assert small[1:3] == large[1:3]
            assert small[2] == reports["Original", mont, 0][2]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable compiler checks")
    with TemporaryDirectory() as tmp:
        host(Path(tmp))
        compile_all(Path(tmp))
