"""Exercise scaled field terms through GMP checks, lane exchange and two connected squares."""

from argparse import ArgumentParser
from pathlib import Path
from statistics import median
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from unittest.mock import patch

import gfn_skip_root_lift as root
import gfn_skip_slope_connected as connected
import gfn_skip_slope_rows as rows
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_skip_root_lift import CASES, COFACTORS, FIELDS, Q, R, kernel, layers, sources


SETUP = r"""
#include <cassert>
#include <chrono>
#include <cstddef>
#include <cstring>
#include <iostream>
#include "control.h"
#include "gfn_pair_transform.cuh"

using Clock = std::chrono::steady_clock;

template<class Make, class Buffer>
double measure(Make make, Buffer& table) {
    auto start = Clock::now();
    table = make();
    return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
}

int main() {
    using namespace pair_transform;
    constexpr size_t offset = offsetof(Bank,scaled);
    constexpr size_t end = offset + sizeof(RootTwin);
    static_assert(sizeof(Bank)==sizeof(control::Bank) && end==offsetof(Bank,twins));
    for (int pass=0; pass<10; ++pass) {
        std::vector<control::Bank> old;
        std::vector<Bank> current;
        double a, b;
        if (pass%2==0) {
            a = measure(control::roots,old);
            b = measure(roots,current);
        } else {
            b = measure(roots,current);
            a = measure(control::roots,old);
        }
        for (int j=0; j<fields; ++j) {
            const auto* x = reinterpret_cast<const char*>(&old[j]);
            const auto* y = reinterpret_cast<const char*>(&current[j]);
            assert(!std::memcmp(x,y,offset) && !std::memcmp(x+end,y+end,sizeof(Bank)-end));
            assert(current[j].scaled.a.value && current[j].scaled.b.value);
        }
        if (pass>=2) std::cout << a << ' ' << b << '\n';
    }
}
"""


def setup(folder):
    """Check the bank bytes and time full construction, alternating which arm goes first."""
    layout = layers.rounded.LAYOUT
    row = sources("row", "one")[layout]
    candidate = sources("combined", "one")
    assert row == sources("row", "four")[layout]
    assert candidate[layout] == sources("combined", "four")[layout]
    kernel.stage(folder, candidate)
    (folder/"control.h").write_text(row.replace("namespace pair_transform", "namespace control"))
    source = folder/"setup.cpp"
    source.write_text(SETUP)
    binary = folder/"setup"
    run(["clang++", "-std=c++17", "-O3", source, "-o", binary], check=True, timeout=30)
    result = run([binary], text=True, stdout=PIPE, check=True, timeout=20)
    times = [tuple(map(float, line.split())) for line in result.stdout.splitlines()]
    assert len(times) == 8
    print("Row and combined setup ms", times)
    print("Medians and paired delta ms", *(median(arm) for arm in zip(*times, strict=True)),
          median(b-a for a, b in times))


def centered_guard():
    """Choose either valid representative when two representatives fit the root caps."""
    caps = tuple(map(max, *root.root_caps()))
    inverses = tuple(pow(m, -1, q) for m, q in zip(COFACTORS, FIELDS, strict=True))
    code = kernel.guard_source()
    start = code.index("U factor(U q, int exponent)")
    stop = code.index("// Synthesize", start)
    code = code[:start]+f"""constexpr U inverse[] = {initializer(inverses)};
constexpr U limit_word[] = {initializer(caps)};

"""+code[stop:]
    code = _replace(code, """            const U x = mod(c*factor(q,5),q);
            src.words[j*n+i] = (random_word()&1) ? x-q : x;""",
                    """            const U x = mod(c*inverse[j],q);
            const bool lower = x>limit_word[j] || (q-x<=limit_word[j] && (random_word()&1));
            src.words[j*n+i] = lower ? x-q : x;
            assert(U(std::abs(S(src.words[j*n+i])))<=limit_word[j]);""")
    code = _replace(code, "coeff[0]*factor(primes[0],5)", "coeff[0]*inverse[0]")
    code = _replace(code, """    for (U& word : src.words) word = random_word();
    both<A>(src,draws);""",
                    """    // Corrupted stored words can exceed every clean range.
    // Both paths must be defined. Only clean arithmetic requires identical output.
    for (U fault : {0x80000000u, 0x7fffffffu, 0xffffffffu, 0u}) {
        for (U& word : src.words) word = fault ? fault : random_word();
        assert(!(block_replay<true,A>(src,draws)==actual));
        assert(!(block_replay<false,A>(src,draws)==actual));
    }""")
    return code


def recover(words, diagonal):
    """Combine the direct residues without the paired dots or rounded projection."""
    value = sum(t*m for t, m in zip(words, COFACTORS, strict=True))
    canonical = value % Q
    if canonical%2 != diagonal:
        canonical -= Q
    assert 1000*abs(canonical) < 995*Q
    tail, rem = divmod(canonical-value, Q)
    assert rem == 0 and abs(tail) <= 8
    return canonical, [*words, tail]


def exercise(folder, task, arm):
    compiler = [*layers.rounded.paired.COMPILER, "-I", folder, "-I", layers.rounded.ROOT]
    src = folder/"test.cpp"
    extra = []
    if task == "rows":
        compiler[1] = "-std=c++20"
        assert "-std=c++17" not in compiler
        text = Path(rows.__file__).with_suffix(".cpp").read_text()
        src.write_text(_replace(text, "random()%(2*q+1)-q", "random()%q-q/2"))
    else:
        extra = ["-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", "-lgmpxx", "-lgmp"]
        src.write_text(centered_guard() if task == "guard" else connected.fixture(True))

    for point, (shift, d, _) in CASES.items():
        data = sources(arm, point)
        if task == "connected":
            kernel.full.stage(folder, d, shift)
        kernel.stage(folder, data)
        if task == "rows":
            (folder/"row_lanes.h").write_text(rows.host_rows(data[kernel.ring.HEADER]))
        if task == "connected" and not (folder/"square.o").exists():
            host = folder/"square.cpp"
            host.write_text(layers.padded_host(True, row=True))
            obj = folder/"square.o"
            run([*compiler, "-DDITHER_COMBINED", "-c", host, "-o", obj], check=True, timeout=45)
            extra.insert(0, obj)
            transform = data[layers.rounded.LAYOUT]
        if task == "connected":
            assert transform == data[layers.rounded.LAYOUT]
        binary = folder/"test"
        run([*compiler, f"-DPACKED_D={d}UL", f"-DGFN_BASE_SHIFT={shift}",
             src, *extra, "-o", binary], check=True, timeout=45)
        lines = run([binary], check=True, stdout=PIPE, text=True, timeout=70).stdout.splitlines()
        print(arm, task, point, *(line for line in lines if not line.startswith("sample ")))
        if task == "connected":
            c = (d << shift)**4
            with patch.multiple(connected, D=root.D, recover=recover):
                for a in (3, 1):
                    connected.verify(lines, a, c)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("task", choices=("guard", "rows", "connected", "setup"))
    cli.add_argument("--arm", choices=("root", "combined"), default="combined")
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        if args.task == "setup":
            setup(Path(tmp))
        else:
            exercise(Path(tmp), args.task, args.arm)
