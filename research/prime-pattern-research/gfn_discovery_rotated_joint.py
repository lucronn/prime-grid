"""Build rotated square variants with joint octet reductions and short prefix paths."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

from gfn_discovery_rotated_carry import RADICES
from gfn_discovery_rotated_mad import MAD, WIDE as WIDE_TERM
from gfn_discovery_rotated_native import sources as original
from gfn_five_sources import _replace
from gfn_skip_layers import rounded


SCANS = ("tree", "serial", "anchor", "wide", "separate", "separate_wide")
TABLES = ("staged", "narrow", "compact", "negate", "both")
MODES = SCANS+TABLES+("control",)


TREE = """PAIR_INLINE S relative_scan(S* x, S q) {
    S u[8];
    #pragma unroll
    for (int i=0; i<8; ++i) u[i] = nearest_word(x[i],q);
    const S a = nearest_word(u[0]+u[1]+u[2],q);
    const S b = nearest_word(u[3]+u[4]+u[5],q);
    const S c = nearest_word(u[6]+u[7],q);
    x[0] = -a;
    x[1] = -u[1]-u[2];
    x[2] = -u[2];
    x[3] = 0;
    x[4] = u[3];
    x[5] = u[3]+u[4];
    x[6] = b;
    x[7] = b+u[6];
    return nearest_word(a+b+c,q);
}

"""


ANCHOR = MAD+"""PAIR_INLINE S relative_scan(const oriented::I* z, S* x, S q) {
    const S p2 = scan_step(z[2],0,q);
    const S p1 = scan_step(z[1],p2,q);
    const S a = scan_step(z[0],p1,q);
    const S p4 = scan_step(z[3],0,q);
    const S p5 = scan_step(z[4],p4,q);
    const S b = scan_step(z[5],p5,q);
    const S p7 = scan_step(z[6],0,q);
    const S c = scan_step(z[7],p7,q);
    x[0] = -a;
    x[1] = -p1;
    x[2] = -p2;
    x[3] = 0;
    x[4] = p4;
    x[5] = p5;
    x[6] = b;
    x[7] = b+p7;
    return nearest_word(a+b+c,q);
}

"""


SERIAL = MAD+"""PAIR_INLINE S scan(const oriented::I* z, S* x, S q) {
    S prefix = 0;
    #pragma unroll
    for (int i=0; i<8; ++i) {
        x[i] = prefix;
        prefix = scan_step(z[i],prefix,q);
    }
    return prefix;
}

"""


WIDE = WIDE_TERM+"""PAIR_INLINE S scan(const oriented::I* z, S* x, S q) {
    oriented::I prefix = 0;
    #pragma unroll
    for (int i=0; i<8; ++i) {
        x[i] = oriented::finish(prefix,q);
        prefix += scan_term(z[i],q);
    }
    return oriented::finish(prefix,q);
}

"""


START = """PAIR_INLINE void terminal(S* x, S q, const Bank* table, int start) {
    using oriented::I;
    const auto ends = table->ends[start-deep];
    const Root w = expand(ends.root,q);
    const Root inverse = expand(ends.inverse,q);
    I a[8], b[8];
    dot8<false>(x,w,q,a);
"""

JOIN = """    #pragma unroll
    for (int i=0; i<8; ++i) b[i] = a[i];
    dot8<true>(x+8,w,q,b);
    #pragma unroll
    for (int i=0; i<8; ++i) a[i] = 2*a[i]-b[i];
"""

FINISH = """    #pragma unroll
    for (int i=0; i<8; ++i) {
        x[i] = oriented::finish(b[i],q);
        x[i+8] = oriented::finish(a[i],q);
    }
"""

END = """    #pragma unroll
    for (int i=0; i<8; ++i) {
        x[i] = fold(x[i],-q);
        x[i+8] = floor_times(x[i+8],inverse,q);
    }
}

"""


def joint(mode):
    """The chained dot yields b=positive+negative, a=positive-negative."""
    helper = {"anchor": ANCHOR, "serial": SERIAL, "wide": WIDE, "tree": TREE}[mode]
    code = helper+START+JOIN
    if mode == "tree":
        code += FINISH
    code += "    if (q<=last_variable) {\n"
    if mode == "tree":
        code += """        const S sx = relative_scan(x,q);
        const S sy = relative_scan(x+8,q);
"""
    else:
        name = "relative_scan" if mode == "anchor" else "scan"
        code += f"""        const S sx = {name}(b,x,q);
        const S sy = {name}(a,x+8,q);
"""
    code += """        const S da = oriented::times(sx+sy,expand(ends.plus,q),q);
        const S db = oriented::times(sx-sy,expand(ends.minus,q),q);
"""
    if mode in ("tree", "anchor"):
        # The first relative prefix is minus the sum through index two.
        code += """        const S low = nearest_word(da+db+x[0],q);
        const S high = nearest_word(da-db+x[8],q);
"""
    else:
        code += """        const S low = da+db;
        const S high = da-db;
"""
    code += """        #pragma unroll
        for (int i=0; i<8; ++i) {
            x[i] = low-x[i];
            x[i+8] = high-x[i+8];
        }
"""
    if mode != "tree":
        code += "    } else {\n"+indent(FINISH)
    return code+"    }\n"+END


def indent(code):
    return "".join("    "+line for line in code.splitlines(keepends=True))


def separate(mode):
    """Avoid the wide joint combinations on S and retain them on ordinary T."""
    helper = WIDE if mode == "separate_wide" else SERIAL
    return helper+START+"""    if (q<=last_variable) {
        #pragma unroll
        for (int i=0; i<8; ++i) b[i] = 0;
        dot8<true>(x+8,w,q,b);
        const S sx = scan(a,x,q);
        const S sy = scan(b,x+8,q);
        const S da = oriented::times(sx,expand(ends.plus,q),q);
        const S db = oriented::times(sy,expand(ends.minus,q),q);
        const S low = nearest_word(da+db,q);
        const S high = nearest_word(da-db,q);
        #pragma unroll
        for (int i=0; i<8; ++i) {
            const S u = x[i], v = x[i+8];
            x[i] = low-u-v;
            x[i+8] = high-u+v;
        }
    } else {
"""+indent(JOIN+FINISH)+"    }\n"+END


def split_loads(header, narrow):
    """Read the correction pair only on S. Optionally recover the split low limb."""
    header = _replace(header, "struct alignas(16) EndRoots { S root, inverse, plus, minus; };",
                      """struct alignas(8) EndRoots { S root, inverse; };
struct alignas(8) Correction { S plus, minus; };""")
    header = _replace(header, "    EndRoots ends[deep];", """    EndRoots ends[deep];
    Correction correction[deep];""")
    header = _replace(header, "        ends.plus = S(v);", """        auto& correction = bank->correction[i];
        correction.plus = S(v);""")
    header = _replace(header, "            auto& ends = bank->ends[i];",
                      "            auto& correction = bank->correction[i];")
    header = _replace(header, "        const S da = oriented::times(sx+sy,expand(ends.plus,q),q);",
                      """        const auto correction = table->correction[start-deep];
        const S da = oriented::times(sx+sy,expand(ends.plus,q),q);""")
    header = header.replace("ends.plus", "correction.plus").replace("ends.minus", "correction.minus")
    if narrow:
        header = _replace(header, "    Root split[deep];", "    S split[deep];")
        header = _replace(header, "bank->split[i] = wrapping_root(out[deep+i],q);",
                          "bank->split[i] = out[deep+i].quotient;")
        header = _replace(header, "const Root w = table->split[start-deep];",
                          "const Root w = expand_weight(table->split[start-deep],-q,unit);")
    return header


def compact_edges(header):
    """Store just two 32-bit quotients for each column pair."""
    header = _replace(header, "    Root first[single_capacity-48];",
                      "    Root first[single_capacity-24];")
    header = _replace(header, "    RootTwin wings_front[16], wings_back[8];",
                      "    struct alignas(8) Pair { S a, b; } wings_front[16], wings_back[8];")
    start = header.index("    W wings_weight = wings_base;")
    end = header.index("    bank->first[unit_slot]", start)
    setup = header[start:end]
    assert setup.count(",q)") == 5
    setup = setup.replace(",q),", ",q).quotient,").replace(",q)\n", ",q).quotient\n")
    assert setup.count(".quotient") == 4
    header = header[:start]+setup+header[end:]
    for side, pos in (("front", "start-16"), ("back", "start-1")):
        header = _replace(header, f"        const RootTwin twin = w->wings_{side}[{pos}];",
                          f"""        const auto pair = w->wings_{side}[{pos}];
        const RootTwin twin = {{expand(pair.a,q),expand(pair.b,q)}};""")
    return header


def negate(header):
    for pointer in ("table", "w"):
        header = _replace(header, f"const S nq = {pointer}->first[0].quotient;", "const S nq = -q;")
    return header


def sources(mode, radix):
    """Keep the wing scheduling and output representation for every scan."""
    if mode not in MODES:
        raise ValueError(mode)
    if mode == "control":
        data = original("reference", 0)
        data[rounded.LAYOUT] = negate(data[rounded.LAYOUT])
        return data
    data = original("wings", radix)
    header = data[rounded.LAYOUT]
    for i in range(8):
        header = _replace(header, f"    raw[{i}] = I(", f"    raw[{i}] = (Negative ? raw[{i}] : 0) + I(")
    if mode.startswith("separate"):
        terminal = separate(mode)
    else:
        terminal = joint("tree" if mode in TABLES else mode)
        # The joined totals recover twice the individual signed totals.
        header = _replace(header, "const W ratio = (q-v)*reciprocal%q;",
                          "const W ratio = (q-v)*reciprocal%q*((q+1)/2)%q;")
    start = header.index("PAIR_INLINE S prefix(")
    end = header.index("PAIR_INLINE int column_lane", start)
    header = header[:start]+terminal+header[end:]
    if mode in TABLES:
        header = split_loads(header, mode == "narrow")
    if mode in ("compact", "both"):
        header = compact_edges(header)
    if mode in ("negate", "both"):
        header = negate(header)
    data[rounded.LAYOUT] = header
    if mode == "narrow":
        from gfn_discovery_parity_kernel import kernel
        from gfn_discovery_rotated_native import BANK_BYTES
        for name in (rounded.LAYOUT, kernel.dispatch.HEADER):
            data[name] = _replace(data[name], f"sizeof(Bank)=={BANK_BYTES}",
                                  f"sizeof(Bank)=={BANK_BYTES-4*131072}")
    return data


def stage(root, modes, endpoint, write):
    radix = min(RADICES) if endpoint == "low" else max(RADICES)
    for mode in modes:
        folder = root/f"{mode}_{endpoint}"
        if write:
            folder.mkdir(parents=True)
        payload = sources(mode, radix)
        for leaf, content in payload.items():
            if write:
                (folder/leaf).write_text(content)
            assert (folder/leaf).read_bytes() == content.encode()
        print(folder.name, "layout", sha256(payload[rounded.LAYOUT].encode()).hexdigest())


def replay(mode, endpoint, connected):
    from tempfile import TemporaryDirectory

    from gfn_discovery_rotated_chain import check
    from gfn_discovery_rotated_connected import main

    def generate(layout, radix):
        assert layout == "wings"
        return sources(mode, radix)

    radix = min(RADICES) if endpoint == "low" else max(RADICES)
    print("Checking", mode, endpoint)
    if connected:
        main(radix=radix, generate=generate)
    else:
        with TemporaryDirectory() as tmp:
            check(Path(tmp), "wings", radix=radix, generate=generate)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable layout validation")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "verify", "dense", "connected"))
    cli.add_argument("root", type=Path, nargs="?")
    cli.add_argument("--endpoint", choices=("low", "high"), default="high")
    cli.add_argument("--modes", nargs="+", choices=MODES)
    args = cli.parse_args()
    if args.action in ("dense", "connected"):
        if args.modes and "control" in args.modes:
            cli.error("The unrotated control uses the original parity oracle")
        for selected in args.modes or SCANS+TABLES:
            replay(selected, args.endpoint, args.action == "connected")
    elif args.root is None:
        cli.error("A build directory is required for stage and verify")
    else:
        stage(args.root, args.modes or MODES, args.endpoint, args.action == "stage")
