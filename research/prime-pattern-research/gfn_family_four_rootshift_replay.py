"""Check signed emission extremes, dense internal squares, checkpoint and launch paths."""

from contextlib import redirect_stdout
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from unittest.mock import patch

from gfn_discovery_parity_chain import cooperative_host
from gfn_dither_device import initializer
from gfn_family_four_connected import FACTOR, N, checkpoint, proof_prefix, tables
from gfn_family_four_rootshift import (
    CARRY, HEIGHT, M, PLAN, RING, V, base, build, nonsquare, output_limit, weighted_plan,
)
from gfn_five_sources import _replace
from gfn_fourth_link import linked, record
from gfn_fourth_port import rounded, staged_columns


OPTIONS = dict(mode="recover", guard="index", signed=True, addressing="epoch")
FLAGS = ["/usr/bin/clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all"]


def constants(p):
    roots = [pow(nonsquare(q), (q-1)//4, q) for q, *_ in p.fields]
    return "constexpr int fourth_root[11] = "+initializer(roots)+";\n"


EDGES = """
using namespace direct;

template<int A, bool Upper>
void verify(Projection x, S previous, const S* limits) {
    constexpr Plan plan = Upper ? twisted<A>() : parameters<A>();
    U out[22]{}, plain[11]{};
    auto copy = x, ref = x;
    const int bit = emit<A,Upper>(copy,previous,out,2);
    assert(bit==((x.terms[7]^previous)&1));
    assert(emit<A>(ref,previous,plain,1)==bit);
    for (int j=0; j<11; ++j) {
        const auto w = plan.output[j].weight;
        const S q = plan.q[j], y = S(out[2*j]);
        __int128 sum = 0;
        if (j<5) {
            for (int k=0; k<6; ++k) sum += I(x.terms[k])*w[k];
            sum += I(x.h)*w[6];
            sum += I(previous)*w[7];
            sum += I(x.terms[6])*plan.alpha[j];
        } else {
            sum = I(x.h)*w[0]+I(previous)*w[1]+I(x.terms[j-5])*w[2];
        }
        const S low = S(U(sum)*(2u-U(q)));
        assert(sum-I(low)*q==__int128(y)*(I(1)<<32));
        assert(std::abs(I(y))<=limits[j] && out[2*j+1]==0);
        const I x0 = S(plain[j]), b = fourth_root[j];
        assert((y-x0*(Upper ? b : 1))%q==0);
        assert(((y-x0*(Upper ? 1 : b))%q!=0)==(x0!=0));
        if (Upper) assert(((y+x0*b)%q!=0)==(x0!=0));
    }
}

template<int A>
void cases(const S* lower, const S* upper) {
    for (int mask=0; mask<1024; ++mask) {
        auto edge = [=](int i) { return (mask>>i)&1 ? bounds[i] : -bounds[i]; };
        Projection x{};
        for (int i=0; i<7; ++i) x.terms[i] = edge(i);
        x.terms[7] = mask>>9;
        x.h = edge(7);
        for (int i=0; i<6; i+=2) x.common += W(I(x.terms[i])*x.terms[i+1]);
        verify<A,false>(x,edge(8),lower);
        verify<A,true>(x,edge(8),upper);
    }
}
"""


def extremes(folder):
    source = ["#include <cassert>\n#include <cstdint>\n#include <cstdlib>",
              "constexpr int bounds[] = "+initializer([*V, M, HEIGHT, HEIGHT])+";"]
    calls = []
    panels = base.work.panels()
    for case, radix in enumerate([base.RADIX, *(panels[k] for k in ("low", "high", "public"))]):
        files = build(radix, **OPTIONS)
        p = base.winner(radix)
        body = _replace(files[CARRY].removeprefix("#pragma once\n"), f"#include <{PLAN}>", files[PLAN])
        source.extend([f"namespace test{case} {{", body, constants(p), EDGES])
        for a in (1, 3):
            for name, plan in (("low", p), ("high", weighted_plan(p))):
                caps = initializer(output_limit(plan, a, i) for i in range(11))
                source.append(f"constexpr int {name}{a}[] = {caps};")
            calls.append(f"test{case}::cases<{a}>(test{case}::low{a},test{case}::high{a});")
        source.append("}")
    binary = folder/"extremes"
    source.extend(["int main() {", *calls, "}"])
    run([*FLAGS, "-x", "c++", "-", "-o", binary], input="\n".join(source),
        text=True, check=True, timeout=40)
    run([binary], check=True, timeout=10)
    print("Plan/multiplier pairs, signed emissions, field checks", len(calls),
          len(calls)*2048, len(calls)*2048*11)


def dense(folder, *, transform=None, weighted=True):
    radix = base.RADIX
    assert pow(radix, N, FACTOR) == FACTOR-1
    files = build(radix, **OPTIONS) if transform is None else transform(radix)
    assert weighted or transform is not None
    with patch.object(checkpoint, "plan", base.winner):
        files.update(tables(radix))
    files["rootshift_constants.hpp"] = constants(base.winner(radix))
    files["rootshift_constants.hpp"] += f"constexpr bool weighted_carry = {str(weighted).lower()};\n"
    cooperative = _replace(cooperative_host(), "namespace {", "namespace host_carry {")
    files["cooperative_host.hpp"] = _replace(cooperative, "using namespace ring;",
                                             "using namespace ring; using ring::pitch; using ring::fields;")
    files[RING] = _replace(files[RING], 'asm volatile("barrier.sync 2, 512;" ::: "memory");', "return;")
    replay = staged_columns(files[rounded.LAYOUT])
    replay = _replace(replay, "void replay(U* data, const Bank* w)",
                      "void replay(U* data, const Bank* w, bool after_columns=false)")
    if transform is not None:
        marker = "void replay(U* data, const Bank* w, bool after_columns=false)"
        replay = _replace(replay, marker, '#include "gfn_family_four_rootshift_native.h"\n'+marker)
        replay = _replace(replay, "    columns<true>(data,&staged);",
                          "    if (after_columns) columns<true>(data,&staged);\n"
                          "    else folded_inverse(data,&staged);")
    files["replay.hpp"] = _replace(replay, "    columns<false>(data,&staged);",
                                  "    if (!after_columns) columns<false>(data,&staged);")
    for name, body in files.items():
        (folder/name).write_text(body)
    checkpoint.device_check(folder)
    header = Path(__file__).with_suffix(".h").name
    source = Path(checkpoint.__file__).with_suffix(".cpp").read_text()
    marker = "template<int A>\nvoid advance("
    source = _replace(source, marker, '}\n#include "'+header+'"\nnamespace {\n'+marker)
    call = "    rotated_square::square<A>(live,scratch.digits,bank.get(),draws,false);"
    source = _replace(source, call, "    const Bits old = live.bits;\n"+call+
                      "\n    interface_check<A>(live,scratch.digits,draws,old,bank.get());")
    path, binary = folder/"test.cpp", folder/"test"
    path.write_text(source)
    run([*FLAGS, "-I", folder, "-I", checkpoint.ROOT, "-isystem", "/opt/homebrew/include",
         "-L/opt/homebrew/lib", path, "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=90)
    run([binary, str(checkpoint.DENOMINATOR)], check=True, timeout=180)


def launches(folder):
    with redirect_stdout(None):
        files = build(base.RADIX, source=linked(base.RADIX, False), **OPTIONS)
    for name, body in files.items():
        (folder/name).write_text(body)
    record(folder, proof_prefix(base.work.join.BALANCED)[1:])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable all numerical checks")
    for check in (extremes, dense, launches):
        with TemporaryDirectory() as temp:
            check(Path(temp))
