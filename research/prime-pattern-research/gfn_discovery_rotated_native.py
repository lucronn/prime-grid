"""Generate and compile the full rotated column, octet, carry and exit kernels."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import PIPE, run
from time import monotonic


MODES = ("reference", "front", "wings")
BANK_BYTES = 2_831_232+12*131_072


def front(header, radix):
    """Attach both eight-period weights to the first split and the last join."""
    from gfn_discovery_rotated_carry import VARIABLE
    from gfn_five_sources import _replace
    from gfn_skip_wings import replace_count

    header = _replace(header, "    Root first[single_capacity];", """    Root first[single_capacity-32];
    RootTwin forward[8], reverse[8];""")
    choices = "\n".join(f"        case {q}u: step = {radix%q}u; break;" for q in VARIABLE)
    header = _replace(header, "    bank->first[1] = out[1];", """    bank->first[1] = out[1];
    static_assert(unit_slot<single_capacity-32);
    U step = 1;
    switch (q) {
"""+choices+"""
    }
    const U back = power(step,q-2,q);
    W a = 1, b = 1;
    for (int i=0; i<8; ++i) {
        bank->forward[i] = {oriented::encode(U(a),q),oriented::encode(U(a*powers[1]%q),q)};
        bank->reverse[i] = {oriented::encode(U(b),q),oriented::encode(U(b*powers[1]%q),q)};
        a = a*step%q;
        b = b*back%q;
    }""")
    header = replace_count(header, ",1,1>(x,q,table,1);", ",1,1>(x,q,table,1+(lane&7));", 4)
    marker = "    const auto roots = layer_roots<Inverse,Base,0>(w,start);"
    pairs = []
    for i in range(8):
        pairs.append(f"        weighted_edge<Inverse>(x.r{i},x.r{i+8},roots,q);")
    header = _replace(header, marker, """    if constexpr (Base==1) {
        if (q<=last_variable) {
            const auto roots = Inverse ? w->reverse[start-1] : w->forward[start-1];
"""+"\n".join(pairs)+"""
            return x;
        }
    }
"""+marker)
    layer = "template<bool Inverse, int Base>\nPAIR_INLINE ColumnWords layer0("
    return _replace(header, layer, """template<bool Inverse>
PAIR_INLINE void weighted_edge(S& a, S& b, RootTwin weights, S q) {
    if constexpr (Inverse) {
        const S sum = a+b;
        const S delta = b-a;
        a = oriented::times(sum,weights.a,q);
        b = oriented::times(delta,weights.b,q);
    } else {
        const S x = oriented::times(a,weights.a,q);
        const S y = oriented::times(b,weights.b,q);
        a = x+y;
        b = x-y;
    }
}

"""+layer)


# Keep the exact last wrapping split, including its reversed selectors.
# The signed square sees the adjusted root. Only the inverse sees 1/w.
ROOTS = """    U octet_weight = 1;
    switch (q) {
CASES
    }
    W product = 1;
    for (int i=0; i<deep; ++i) {
        bank->split[i] = wrapping_root(out[deep+i],q);
        const W v = W(powers[deep+i])*octet_weight%q;
        const U inverse = q-powers[2*deep-1-i];
        auto& ends = bank->ends[i];
        ends.root = oriented::encode(U(v),q).quotient;
        ends.inverse = oriented::encode(inverse,q).quotient;
        ends.plus = S(v);
        ends.minus = S(product);
        if (S(q)<=last_variable) product = product*(q+1-v*v%q)%q;
    }
    if (S(q)<=last_variable) {
        if (!product) throw std::invalid_argument("singular rotated octet");
        W inv = power(U(product),q-2,q);
        for (int i=deep-1; i>=0; --i) {
            auto& ends = bank->ends[i];
            const W v = U(ends.plus);
            const W reciprocal = inv*U(ends.minus)%q;
            const W ratio = (q-v)*reciprocal%q;
            ends.plus = oriented::encode(U(ratio*(1+v)%q),q).quotient;
            ends.minus = oriented::encode(U(ratio*(q-1+v)%q),q).quotient;
            inv = inv*(q+1-v*v%q)%q;
        }
    }
"""


TERMINAL = """PAIR_INLINE Root expand(S t, S q) {
    return {oriented::rounded_high(t,q),t};
}

PAIR_INLINE S nearest_word(S x, S q) {
    return S(U(x)-U(q)*U(oriented::rounded_high(x,4)));
}

PAIR_INLINE S prefix(S* x, S t, S q) {
    S total = 0;
    #pragma unroll
    for (int i=0; i<8; ++i) {
        const S previous = total;
        total = nearest_word(total+x[i],q);
        x[i] = -previous;
    }
    return oriented::times(total,expand(t,q),q);
}

PAIR_INLINE void terminal(S* x, S q, const Bank* table, int start) {
    const auto ends = table->ends[start-deep];
    const Root w = expand(ends.root,q);
    const Root inverse = expand(ends.inverse,q);
    oriented::I a[8], b[8];
    dot8<false>(x,w,q,a);
    dot8<true>(x+8,w,q,b);
    #pragma unroll
    for (int i=0; i<8; ++i) {
        x[i] = oriented::finish(a[i],q);
        x[i+8] = oriented::finish(b[i],q);
    }
    S common = 0, difference = 0;
    if (q<=last_variable) {
        const S da = prefix(x,ends.plus,q);
        const S db = prefix(x+8,ends.minus,q);
        common = nearest_word(da+db,q);
        difference = nearest_word(da-db,q);
    } else {
        #pragma unroll
        for (int i=8; i<16; ++i) x[i] = half_fold(x[i],-q);
    }
    #pragma unroll
    for (int i=0; i<8; ++i) {
        const S plus = x[i], minus = x[i+8];
        x[i] = fold(plus+minus+common,-q);
        x[i+8] = floor_times(plus-minus+difference,inverse,q);
    }
}

"""


def terminal(header, radix):
    from gfn_discovery_rotated_carry import FIXED, VARIABLE
    from gfn_five_sources import _replace
    from gfn_skip_wings import replace_count

    assert max(VARIABLE) < min(FIXED) and all(radix % q for q in VARIABLE)
    choices = "\n".join(f"        case {q}u: octet_weight = {pow(radix,-8,q)}u; break;"
                        for q in VARIABLE)
    header = _replace(header, "struct Bank {", f"""constexpr S last_variable = {max(VARIABLE)};
struct alignas(16) EndRoots {{ S root, inverse, plus, minus; }};
struct Bank {{""")
    header = _replace(header, "    S tail[2*deep];\n    S back[deep];",
                      "    Root split[deep];\n    EndRoots ends[deep];")
    header = _replace(header, "sizeof(Bank)==2831232", f"sizeof(Bank)=={BANK_BYTES}")
    first = header.index("    for (int i=0; i<deep; ++i) {")
    last = header.index("template<int Count>\nstruct LayerRoots", first)
    header = header[:first]+ROOTS.replace("CASES", choices)+"}\n\n"+header[last:]
    first = header.index("        S natural = table->tail[start];")
    last = header.index("        wrapping_pair(x[0]", first)
    header = header[:first]+"        const Root w = table->split[start-deep];\n"+header[last:]
    first = header.index("PAIR_INLINE void terminal(")
    last = header.index("PAIR_INLINE int column_lane", first)
    header = header[:first]+TERMINAL+header[last:]
    for i in range(8):
        header = replace_count(header, f"(Negative ? raw[{i}] : 0) + ", "", 1)
    return header


def sources(mode, radix):
    import gfn_discovery_parity_kernel as parity
    import gfn_discovery_rotated_emit as emit
    from gfn_discovery_centered_pair import transform
    from gfn_five_sources import _replace

    assert mode in MODES
    data = parity.sources()
    layout = parity.rounded.LAYOUT
    data[layout] = transform(data[layout], "skipped")
    if mode == "reference":
        return data

    plan = emit.plan(radix)
    if mode == "front":
        body = front(data[layout], radix)
    else:
        from gfn_discovery_rotated_wings import transform as wings
        body = wings(data[layout], radix)
    data[layout] = terminal(body, radix)
    data[parity.rounded.ARITHMETIC] = parity.arithmetic([q for q, *_ in plan.fields])
    data[parity.kernel.PLAN] = "".join(emit.parameters(plan, a) for a in (1, 3))
    header = emit.carry().replace("namespace short_carry", "namespace direct")
    data[parity.kernel.CARRY] = _replace(header, emit.PLAN, parity.kernel.PLAN)
    key = parity.kernel.dispatch.HEADER
    data[key] = _replace(data[key], "sizeof(Bank)==2831232", f"sizeof(Bank)=={BANK_BYTES}")
    return data


def cases():
    from gfn_discovery_rotated_carry import RADICES
    yield "reference", "reference", 0
    for mode in MODES[1:]:
        for label, radix in (("low", min(RADICES)), ("high", max(RADICES))):
            yield mode+"_"+label, mode, radix


def stage(root, write):
    for name, mode, radix in cases():
        folder = root/name
        if write:
            folder.mkdir(parents=True)
        payload = sources(mode, radix)
        digest = sha256()
        for leaf, text in sorted(payload.items()):
            if write:
                (folder/leaf).write_text(text)
            assert (folder/leaf).read_bytes() == text.encode()
            digest.update(leaf.encode()+b"\0"+sha256(text.encode()).digest())
        print(name, "sources", digest.hexdigest())


def build(root, toolkit):
    def launch(folder, args):
        result = run(args, cwd=folder, stdout=PIPE, stderr=PIPE, text=True, timeout=75)
        if result.returncode:
            raise RuntimeError(result.stderr[-2000:])
        return result

    start = monotonic()
    nvcc = toolkit/"bin/nvcc"
    dump = toolkit/"bin/cuobjdump"
    assert "V13.0.88" in launch(root, [nvcc, "--version"]).stdout
    assert launch(root, ["g++-13", "-dumpfullversion"]).stdout.strip() == "13.3.0"
    for folder in sorted(x for x in root.iterdir() if (x/"square.cu").is_file()):
        flags = ["-ccbin", "g++-13", "-std=c++17", "-O3", "-I.", "-arch=sm_75",
                 "-Xptxas=-v", "--cubin", "square.cu", "-o", "square.cubin"]
        result = launch(folder, [nvcc, *flags])
        (folder/"compiler.txt").write_text(result.stderr)
        for name, tool, option in (("assembly", dump, "--dump-sass"),
                                   ("resource", dump, "--dump-resource-usage"),
                                   ("second", toolkit/"bin/nvdisasm", "--print-code")):
            (folder/(name+".txt")).write_text(launch(folder, [tool, option, "square.cubin"]).stdout)
        print(folder.name, sha256((folder/"square.cubin").read_bytes()).hexdigest())
    usage = getrusage(RUSAGE_CHILDREN)
    print("CPU, elapsed seconds and peak KiB", usage.ru_utime+usage.ru_stime, monotonic()-start,
          usage.ru_maxrss)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source and native assertions")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "build", "verify"))
    cli.add_argument("root", type=Path)
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = cli.parse_args()
    if args.action == "build":
        build(args.root.resolve(), args.toolkit.resolve())
    else:
        stage(args.root.resolve(), args.action == "stage")
