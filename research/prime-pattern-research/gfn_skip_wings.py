"""Place opposite orientations in the two halves of a transform warp."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import gfn_skip_root_check as checks
import gfn_skip_root_geometric as geometric
import gfn_skip_root_lift as lift
from gfn_five_sources import _replace
from gfn_skip_layers import EXTRA, RUNTIME, WARP, counts, padded_host, rounded


PINS = {
    "one": "cb02c376335c31626579685739e74a47a8fc6e02c63ba8d6436b90459b224e4a",
    "four": "e224f86e95cd8bcb945a3ae31f7063dc345b7848db42ca403a50491008dfcdd0",
}

# Store matched halves next to each other inside the unused single-root space.
BANK = """    Root first[single_capacity-44];
    RootTwin wings[20];
    RootTwin scaled[2];"""

BUILD = """    static_assert(single_capacity-44 >= head+2);
    bank->first[head] = out[1];
    bank->first[head+1] = oriented::encode(q-powers[1],q);
    const U aw = U(W(a)*powers[1]%q);
    for (int h=0; h<2; ++h) {
        bank->scaled[h] = {oriented::encode(a,q), oriented::encode(h ? q-aw : aw,q)};
        // The compile-time split and join still use their original operand order.
        for (int span : {8,16}) {
            const int count = span/2;
            for (int pair=0; pair<count/2; ++pair) {
                Root inv[2], fwd[2];
                for (int k=0; k<2; ++k) {
                    const int g = 2*pair+k;
                    const int j = count*h+g;
                    const U w = powers[span+j];
                    const U reciprocal = q-powers[2*span-1-j];
                    const U back = (k^h) ? w : reciprocal;
                    inv[k] = oriented::encode(k ? back : q-back,q);
                    const bool reverse = g & 2;
                    const U front = (int(reverse)^h) ? reciprocal : w;
                    fwd[k] = oriented::encode(reverse ? q-front : front,q);
                }
                const int i = 2*pair+h;
                bank->wings[(span==8 ? 0 : 12)+i] = {inv[0],inv[1]};
                if (span==16) bank->wings[4+i] = {fwd[0],fwd[1]};
            }
        }
    }"""

LAYERS = """        if constexpr (Base==2 && Depth==2 && Inverse) {
            const RootTwin a = table->wings[i];
            const RootTwin b = table->wings[2+i];
            return {{a.a,a.b,b.a,b.b}};
        } else if constexpr (Base==2 && Depth==3) {
            constexpr int plane = Inverse ? 12 : 4;
            const RootTwin a = table->wings[plane+i];
            const RootTwin b = table->wings[plane+2+i];
            const RootTwin c = table->wings[plane+4+i];
            const RootTwin d = table->wings[plane+6+i];
            return {{a.a,a.b,b.a,b.b,c.a,c.b,d.a,d.b}};
        } else if constexpr (Depth==0) {"""

MASK = """PAIR_INLINE int second_mask(int start) {
    const int j = start-32;
    return 4*((j&3)^((j>>3)&2));
}
"""


def exchange():
    lines = ["    ColumnWords y;"]
    for inverse in (False, True):
        lines.append("    } else {" if inverse else "    if constexpr (!Inverse) {")
        for k in range(8):
            if inverse:
                keep, send, local, peer = 2*k, 2*(k ^ 5)+1, k, 8+k
            else:
                keep, send, local, peer = k, 8+(k ^ 2), 2*k, 2*k+1
            lines.extend([
                f"        y.r{local} = x.r{keep};",
                "#if defined(__CUDACC__) || defined(__CUDA__)",
                f"        y.r{peer} = __shfl_xor_sync(0xffffffffu,x.r{send},16);",
                "#else",
                f"        y.r{peer} = partner.r{send};",
                "#endif",
            ])
    lines.extend(["    }", "    return y;", "}"])
    return "\n".join(lines)


def replace_count(source, old, new, count):
    if source.count(old) != count:
        raise ValueError(f"expected {count} occurrences of {old!r}")
    return source.replace(old, new)


def external_addresses(source, read_pitch, write_pitch):
    """Factor the only lane-dependent offsets out of sixteen loads and stores."""
    reads, writes = [], []
    original_reads, original_writes = [], []
    for i in (0, 2):
        reads.append(f"    const U* in{i} = src+(Inverse ? inside+{i}*32*{read_pitch} : "
                     f"outside+({i}^(2*(first-2)))*32*{read_pitch});")
    for i in (0, 1, 4, 5):
        writes.append(f"    U* out{i} = dst+(Inverse ? outside+({i}^(5*(first-2)))*32*{write_pitch} : "
                      f"inside+{i}*32*{write_pitch});")
    for i in range(16):
        original_reads.append(f"    x.r{i} = S(src[(Inverse ? inside : outside)+{i}*32*{read_pitch}]);")
        original_writes.append(f"    dst[(Inverse ? outside : inside)+{i}*32*{write_pitch}] = U(x.r{i});")
        reads.append(f"    x.r{i} = S(in{i & 2}[{i & ~2}*32*{read_pitch}]);")
        writes.append(f"    out{i & 5}[{i & ~5}*32*{write_pitch}] = U(x.r{i});")
    source = _replace(source, "\n".join(original_reads), "\n".join(reads))
    return _replace(source, "\n".join(original_writes), "\n".join(writes))


def transform(source):
    source = _replace(source, "    Root first[single_capacity-2];\n    RootTwin scaled;", BANK)
    source = _replace(source, "struct Bank {", "constexpr int head = 2*root_rows+4;\nstruct Bank {")
    source = _replace(source, "    static_assert(single_capacity-2 >= 2+2*root_rows);\n", "")
    source = _replace(source, "    bank->scaled = {oriented::encode(a,q), oriented::encode(U(W(a)*powers[1]%q),q)};", BUILD)
    source = _replace(source, "out[slot] = oriented::encode((j&2) ? reciprocal : w,q);",
                      """const bool flip = span==32 && j>=16;
                const bool parent = bool(j&2) != flip;
                out[slot] = oriented::encode(parent ? reciprocal : w,q);""")
    source = _replace(source, "return {{table->first[1]}};", "return {{table->first[head+start-1]}};")
    source = _replace(source, "        if constexpr (Depth==0) {", LAYERS)
    source = _replace(source, "const Bank* table, Root w) {", "const Bank* table, int start, Root w) {")
    source = replace_count(source, "q,w,roots.group[", "q,w,start,roots.group[", 32)
    source = _replace(source, "const RootTwin last = table->scaled;", "const RootTwin last = table->scaled[start-1];")
    source = _replace(source, "PAIR_INLINE int inverse_mask", MASK+"PAIR_INLINE int inverse_mask")
    source = replace_count(source, "forward_mask(second)", "second_mask(second)", 2)
    source = replace_count(source, ",1,1>(x,q,table,1);", ",1,1>(x,q,table,first-1);", 4)
    start = source.index("    const bool upper = lane & 16;")
    end = source.index("\n}", start)+2
    prefix = _replace(source[:start], "exchange(ColumnWords x, int lane", "exchange(ColumnWords x, int")
    source = prefix+exchange()+source[end:]
    source = external_addresses(source, "4096", "4096")
    return external_addresses(source, "input_pitch", "output_pitch")


def sources(arm, point):
    data = lift.sources("combined", point)
    assert lift.native.fingerprint(data) == PINS[point]
    if arm == "wings":
        data[rounded.LAYOUT] = transform(data[rounded.LAYOUT])
    elif arm != "combined":
        raise ValueError(arm)
    return data


def host(*args, **kwargs):
    s = padded_host(*args, **kwargs)
    # CPU arrays are in logical lane order, where bit 8 is the half-warp bit.
    s = _replace(s, "const int m = Forward ? mask<To,true>(lane) : 0;",
                 """const int m = !Forward ? 0 : (From==256 && To==16 && Lanes==512
            ? detail::second_mask(32+lane/16) : mask<To,true>(lane));""")
    for inverse in ("false", "true"):
        s = _replace(s, f"for (auto& a : x) scalar_run<{inverse},1,1>(a.data(),q,w,1);",
                     f"for (int lane=0; lane<512; ++lane) scalar_run<{inverse},1,1>(x[lane].data(),q,w,1+lane/256);")
    s = _replace(s, "S(data[pos+i*32*4096])", "S(data[pos+(i^(Inverse ? 0 : 2*(lane/256)))*32*4096])")
    return _replace(s, "data[pos+i*32*4096] = U(x[lane][i]);",
                    "data[pos+(i^(Inverse ? 5*(lane/256) : 0))*32*4096] = U(x[lane][i]);")


def full_square(folder):
    # Apply the same deliberate scale and sign errors to both half-warps.
    control = geometric.CHECK
    a = control.index("        const W lower =")
    b = control.index("        replay(original.data()", a)
    damage = control[a:b].replace("w->scaled.", "last.")
    loop = "        for (auto& last : w->scaled) {\n"+damage+"        }\n"
    with patch.multiple(geometric, CHECK=control[:a]+loop+control[b:],
                        padded_host=host, sources=lambda _, p: sources("wings", p)):
        geometric.geometric(folder)


def compiler(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    base = sources("combined", "one")
    new = sources("wings", "one")
    assert new[rounded.LAYOUT] == sources("wings", "four")[rounded.LAYOUT]
    (folder/rounded.ARITHMETIC).write_text(base[rounded.ARITHMETIC])
    old = counts(folder, base[rounded.LAYOUT])
    revised = counts(folder, new[rounded.LAYOUT])
    assert old["middle"] == revised["middle"]
    for name in ("forward", "inverse"):
        before, after = old[name], revised[name]
        print(name, before.total(), after.total(), "added", dict(after-before), "removed", dict(before-after))
        for key in before.keys() | after.keys():
            if key.startswith(("st.", "bar.", "shfl.", "ld.shared.")):
                assert before[key] == after[key]


def stage(root):
    for point in PINS:
        for arm in ("combined", "wings"):
            folder = root/f"{arm}_{point}"
            folder.mkdir(parents=True)
            data = sources(arm, point)
            lift.kernel.stage(folder, data)
            print(folder.name, lift.native.fingerprint(data))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("task", choices=("geometric", "compiler", "connected", "stage"))
    cli.add_argument("--dir", type=Path)
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        if args.task == "stage":
            if args.dir is None:
                cli.error("--dir required for staging")
            stage(args.dir)
        elif args.task == "compiler":
            compiler(path)
        elif args.task == "geometric":
            full_square(path)
        else:
            with patch.object(checks, "sources", sources), patch.object(checks.layers, "padded_host", host):
                checks.exercise(path, "connected", "wings")
