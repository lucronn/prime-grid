"""Preweighted C-X division on the signed full-size wings transform."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_skip_wings as wings
from gfn_five_sources import _replace
from gfn_skip_layers import FIELDS, HOST, N, R, rounded
from gfn_skip_scale_split import FIRST, S, T
from gfn_skip_slope import RADICES


BANK = """    Root first[single_capacity-104];
    RootTwin wings[20];
    RootTwin front[16];
    RootTwin scaled[16];"""


def prepare(point):
    """A field sees only the radix residue and its unweighted last scale."""
    rows = []
    for q in FIELDS:
        radix = RADICES[point] % q
        first = q in FIRST
        assert first == (q >= min(FIRST)) and (not first or radix)
        factor = S//q if first else S*(T//q)
        scale = R**(5 if first else 6)*pow((N//8)*factor, -1, q) % q
        rows.append(f"        case {q}u: a = {scale}u; c = {radix}u; break;")
    return """    U a, c;
    switch (q) {
"""+"\n".join(rows)+"""
        default: throw std::invalid_argument("unknown split field");
    }
    static_assert(single_capacity-104 >= head+2);
    const bool divide = q>=first_min;
    const U step = divide ? c : 1u;
    const U back = power(step,q-2,q);
    const U wrap = power(back,8,q);
    for (int h=0; h<2; ++h) {
        W weight = 1;
        W scale = W(a)*back%q;
        const U sign_root = h ? q-powers[1] : powers[1];
        for (int i=0; i<8; ++i) {
            const int j = 8*h+i;
            bank->front[j] = {oriented::encode(U(weight),q),
                              oriented::encode(U(weight*sign_root%q),q)};
            bank->scaled[j] = {oriented::encode(U(scale),q),
                               oriented::encode(U(scale*sign_root%q),q)};
            weight = weight*step%q;
            scale = scale*back%q;
        }
"""


# Reuse the new table for scratch. The two factors have one denominator
# 1-v^2 in common, where v=w/C^8. One batch inverse suffices per field.
DEEP = """    W product = 1;
    for (int i=0; i<deep; ++i) {
        bank->tail[i] = out[deep+i].quotient;
        const U v = U(W(powers[deep+i])*wrap%q);
        bank->tail[deep+i] = oriented::encode(v,q).quotient;
        const U inverse = q-powers[2*deep-1-i];
        bank->back[i] = oriented::encode(inverse,q).quotient;
        if (divide) {
            bank->correction[i] = {S(v),S(product)};
            product = product*(q+1-W(v)*v%q)%q;
        }
    }
    if (divide) {
        if (!product) throw std::invalid_argument("singular terminal division");
        W inverse = power(U(product),q-2,q);
        for (int i=deep-1; i>=0; --i) {
            const W v = U(bank->correction[i].plus);
            const W inverse_pair = inverse*U(bank->correction[i].minus)%q;
            const W ratio = v*inverse_pair%q;
            const U plus = U(ratio*(1+v)%q);
            const U minus = U(ratio*(q-1+v)%q);
            bank->correction[i] = {oriented::encode(plus,q).quotient,
                                   oriented::encode(minus,q).quotient};
            inverse = inverse*(q+1-v*v%q)%q;
        }
    }
"""


TERMINAL = """PAIR_INLINE S wide_fold(S x, S nq) {
    const S d = oriented::rounded_high(x,4);
    return S(U(x)+U(d)*U(nq));
}

PAIR_INLINE S prefix(S* v, S quotient, S q, S nq) {
    S total = 0;
    #pragma unroll
    for (int i=0; i<8; ++i) {
        total = wide_fold(S(U(total)+U(v[i])),nq);
        v[i] = total;
    }
    const Root ratio = {oriented::rounded_high(quotient,q),quotient};
    return oriented::times(total,ratio,q);
}

PAIR_INLINE void terminal(S* x, S q, const Bank* table, int start) {
    const S nq = table->first[0].quotient;
    const Root w = load<deep>(table,start+deep,q);
    square8<false>(x,w,q,nq);
    square8<true>(x+8,w,q,nq);
    const Root inverse = load<deep,true>(table,start,q);
    S common = 0, difference = 0;
    if (q>=S(first_min)) {
        const Quotients pair = table->correction[start-deep];
        const S da = prefix(x,pair.plus,q,nq);
        const S db = prefix(x+8,pair.minus,q,nq);
        common = wide_fold(da+db,nq);
        difference = wide_fold(da-db,nq);
    } else {
        #pragma unroll
        for (int i=8; i<16; ++i) x[i] = half_fold(x[i],nq);
    }
    #pragma unroll
    for (int i=0; i<8; ++i) {
        const S a = x[i], b = x[i+8];
        x[i] = fold(S(U(a)+U(b)+U(common)),nq);
        x[i+8] = floor_times(S(U(a)-U(b)+U(difference)),inverse,q);
    }
}

"""


def transform(source, point):
    source = _replace(source, "struct Bank {", f"""constexpr U first_min = {min(FIRST)}u;
struct alignas(8) Quotients {{ S plus, minus; }};
struct Bank {{""")
    source = _replace(source, wings.BANK, BANK)
    source = _replace(source, "    S back[deep];", "    S back[deep];\n    Quotients correction[deep];")
    source = _replace(source, "sizeof(Bank)==2831232", "sizeof(Bank)==2831232+8*deep")
    start = source.index("    U a;\n    switch (q) {")
    end = source.index("        // The compile-time split", start)
    source = source[:start]+prepare(point)+source[end:]
    start = source.index("    for (int i=0; i<deep; ++i) {")
    end = source.index("\n}", start)
    source = source[:start]+DEEP+source[end:]
    source = _replace(source, "table->first[head+start-1]", "table->front[start-1].b")
    # Test the field once per lane and keep the front root live across all eight pairs.
    first = "    const auto roots = layer_roots<Inverse,Base,0>(w,start);"
    preweight = """    if constexpr (!Inverse && Base==1) {
        if (q>=S(first_min)) {
            const Root front = w->front[start-1].a;
"""+"\n".join(f"            x.r{i} = oriented::times(x.r{i},front,q);" for i in range(8))+"""
        }
    }
"""
    source = _replace(source, first, preweight+first)
    source = wings.replace_count(source, ",1,1>(x,q,table,first-1);",
                                 ",1,1>(x,q,table,1+8*(first-2)+(lane&7));", 4)
    source = _replace(source, "        if constexpr (Negative) return half_fold(z,nq);\n", "")
    start = source.index("PAIR_INLINE void terminal(S* x, S q, const Bank* table, int start)")
    end = source.index("PAIR_INLINE int column_lane", start)
    return source[:start]+TERMINAL+source[end:]


def sources(point):
    data = wings.sources("wings", point)
    data[rounded.LAYOUT] = transform(data[rounded.LAYOUT], point)
    return data


def host(*args, **kwargs):
    """The combined host exports void pair_replay_square(uint32_t* data)."""
    source = wings.host(*args, **kwargs)
    source = wings.replace_count(source, "q,w,1+lane/256);", "q,w,1+8*(lane/256)+(lane&7));", 2)
    begin = source.index("#else\nint main()", source.index("#ifdef DITHER_COMBINED"))
    return source[:begin]+"#else\n"+geometric_main()+"#endif\n"



ORACLE = """        int field = 0;
        while (field<fields && primes[field]!=q) ++field;
        assert(field<fields);
        const bool divide = field<6;
        const U c = U((oriented::I(w->front[1].a.value)+q)%q);
        // CHECK_RADIX
        W cofactor = 1;
        for (int j=0; j<(divide ? 6 : fields); ++j)
            if (primes[j]!=q) cofactor = cofactor*primes[j]%q;
        const W scale = divide ? 1 : (W(1)<<32)%q;
        int negative = 0, positive = 0;
"""


CHECK = r"""            // Multiply the result by C-X with the negacyclic sign at zero.
            const auto out = oriented::I(S(data[i]));
            assert(4*std::abs(out)<=3*oriented::I(q));
            negative += out<0;
            positive += out>0;
            const auto previous = i ? oriented::I(S(data[i-1])) : -oriented::I(S(data[size-1]));
            const auto plain = divide ? out*c-previous : out;
            const W residue = W((plain%q+q)%q);
            const W expected = W((coefficient%q+q)%q)*scale%q;
            assert(residue*cofactor%q==expected);
        }
        assert(positive && negative);
        // Damage both half-warp orientations and all eight low-degree classes.
        for (auto& last : w->scaled) {
            const W lower = W(oriented::I(last.a.value)+q)%q;
            const W upper = W(oriented::I(last.b.value)+q)%q;
            last.a = oriented::encode(U(4*lower%q),q);
            last.b = oriented::encode(U(q-upper),q);
        }
        replay(original.data(),w);
        int bad_scale = 0, bad_root = 0;
        for (int i=0; i<size; ++i) {
            const W clean = W(oriented::I(S(data[i]))+q)%q;
            const W damaged = W(oriented::I(S(original[i]))+q)%q;
            if (i<size/2) {
                assert(damaged==4*clean%q);
                bad_scale += damaged!=clean;
            } else {
                assert((damaged+clean)%q==0);
                bad_root += damaged!=clean;
            }
        }
        assert(bad_scale>0 && bad_root>0);
        std::cout << "q, checked, negative, positive, wrong scale, wrong root " << q << " "
                  << size << " " << negative << " " << positive << " " << bad_scale
                  << " " << bad_root << std::endl;
    }
}
"""


def geometric_main():
    body = HOST[:HOST.index("            const W expected =")]
    body = _replace(body, "ACTIVE", "{" + ",".join(map(str, FIELDS)) + "}")
    body = _replace(body, "CHECK_SHIFT", "assert(w->first[0].quotient == -S(q));")
    body = _replace(body, "        for (U& item : data) if (rng()&1) item -= q;", wings.geometric.INPUT)
    begin = body.index("        const W scale = W(length)")
    end = body.index("        for (int i=0; i<size; ++i) {", begin)
    return body[:begin]+ORACLE+body[end:]+CHECK


def geometric(folder, point):
    headers = sources(point)
    for name in (rounded.ARITHMETIC, rounded.LAYOUT, "gfn_dither_ntt.h"):
        (folder/name).write_text(headers[name])
    source = host(True, row=True)
    shift, d, _ = wings.lift.CASES[point]
    radix = (d << shift)**4
    independent = ",".join(str(radix % q) for q in FIELDS)
    source = _replace(source, "// CHECK_RADIX", f"""constexpr U expected_radix[] = {{{independent}}};
        assert(c==(divide ? expected_radix[field] : 1u));""")
    src = folder/"geometric.cpp"
    src.write_text(source)
    binary = folder/"geometric"
    run([*rounded.paired.COMPILER, "-I", folder, "-I", rounded.ROOT, src, "-o", binary],
        check=True, timeout=45)
    print("Point", point, flush=True)
    run([binary], check=True, timeout=90)


def compiler(folder, point):
    """Check device-only compilation and the combined host entry without a GPU."""
    data = sources(point)
    control = wings.sources("wings", point)
    assert {key for key in data if control[key]!=data[key]} == {rounded.LAYOUT}
    print(point, wings.lift.native.fingerprint(data))
    for name in (rounded.ARITHMETIC, rounded.LAYOUT, "gfn_dither_ntt.h"):
        (folder/name).write_text(data[name])
    source = folder/"combined.cpp"
    source.write_text(host(True, row=True))
    run([*rounded.paired.COMPILER, "-DDITHER_COMBINED", "-I", folder, "-I", rounded.ROOT,
         source, "-fsyntax-only"], check=True, timeout=30)
    (folder/"cuda_runtime.h").write_text(wings.RUNTIME+wings.WARP+wings.EXTRA)
    old = wings.counts(folder, control[rounded.LAYOUT])
    new = wings.counts(folder, data[rounded.LAYOUT])
    for phase, ops in new.items():
        before = old[phase]
        for op in before.keys() | ops.keys():
            if op.startswith(("bar.", "shfl.", "ld.shared.", "st.")):
                assert before[op] == ops[op]
        print(phase, before.total(), ops.total(), "conditional branches", ops["bra"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable transform checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--point", choices=tuple(wings.PINS))
    cli.add_argument("--compiler", action="store_true")
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        for point in ((args.point,) if args.point else wings.PINS):
            if args.compiler:
                compiler(Path(tmp), point)
            else:
                geometric(Path(tmp), point)
