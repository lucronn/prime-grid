"""Preweight the upper half of the internal fourth-power carry by a fourth root."""

from contextlib import redirect_stdout

from gfn_discovery_rotated_joint_bounds import bounds as joint_bounds
import gfn_discovery_rotated_wings as wings
import gfn_family_four_carry_gaps_interval as base
from gfn_discovery_direct_kernel import CARRY, PLAN, RING
from gfn_discovery_parity_check import LIMIT, R, nonsquare
from gfn_discovery_prefix_weight import weighted_plan
from gfn_family_four_carry_gaps import V, M
from gfn_five_sources import _replace
from gfn_fourth_port import column, rounded


MODES = ("branch", "fence", "project", "exchange", "recover")
HEIGHT = 10_801_059


def output_limit(p, a, i):
    """Only the coefficient of the local h depends on C."""
    q = p.fields[i][0]
    w = p.output_weights(a, i)
    if i < 5:
        mass = sum(x*abs(y) for x, y in zip(V, w[:6], strict=True))
        mass += M*abs(w[6])+HEIGHT*abs(w[7])
    else:
        mass = V[i-5]*abs(w[2])+HEIGHT*abs(w[1])
    mass += HEIGHT*(q//2)
    assert mass < 1 << 63 and max(V)+q//2 < LIMIT
    cap = (mass+LIMIT*q)//R
    assert cap < q
    return cap


def ranges(p):
    upper = weighted_plan(p)
    for i, (q, _, _, scale) in enumerate(p.fields):
        beta = pow(nonsquare(q), (q-1)//4, q)
        assert beta*beta % q == q-1 and upper.fields[i][3] == beta*scale % q
        naive = sum(V)+M+2*HEIGHT if i < 5 else V[i-5]+2*HEIGHT
        first = 2*((naive*(q//2)+q*LIMIT)//R)
        error = q//4 if i < 5 else abs(wings.center(R, q))
        second = sum((LIMIT*q+first*e)//R for e in (error, q//2))
        third = second+(LIMIT*q+second*(q//2))//R
        actual = max(output_limit(p, a, i)+output_limit(upper, a, i) for a in (1, 3))
        levels = wings.bounds(q, first=actual)
        slack, _, _ = wings.terminal_bounds(q, levels[-1])
        if i < 5:
            joint_bounds(q)
        print("q, loose third, first, peak, slack", q, third, actual, max(levels),
              round(float(slack), 7))


def change_carry(data, p, mode, guard):
    assert mode in MODES
    assert data[PLAN] == base.work.parameters(p)
    params = base.work.parameters(weighted_plan(p))
    assert params.count("parameters<") == 2
    data[PLAN] += ("template<int A>\nDIRECT_STEP constexpr Plan twisted();\n"
                   +params.replace("parameters<", "twisted<"))
    start = data[CARRY].index("template<int A>\nDIRECT_STEP uint8_t emit(")
    emit = _replace(data[CARRY][start:], "template<int A>", "template<int A, bool Upper=false>")
    emit = _replace(emit, "constexpr Plan plan = parameters<A>();",
                    "constexpr Plan plan = Upper ? twisted<A>() : parameters<A>();")
    data[CARRY] = data[CARRY][:start]+emit
    ring = data[RING]
    entry = ring.index("RING_STEP void advance(")
    emit_at = "    next[index] = direct::emit<A>(y,h,current,plane);"
    split = {"recover": "    const auto x = direct::recover",
             "exchange": "    const int flip = ",
             "project": "    auto y = direct::project"}.get(mode, emit_at)
    begin, end = ring.index(split, entry), ring.index(emit_at, entry)+len(emit_at)
    lower = ring[begin:end].replace("\n", "\n    ")
    upper = _replace(lower, "direct::emit<A>", "direct::emit<A,true>")
    fence = '#if defined(__CUDA_ARCH__)\n        asm volatile("" ::: "memory");\n#endif\n'
    if mode == "fence":
        upper += "\n"+fence.rstrip()
    elif mode != "branch":
        upper = fence+("    "+upper)
    half = {"first": "first >= rows/2", "row": "row >= rows/2", "index": "index >= length/2"}
    data[RING] = (ring[:begin]+f"    if ({half[guard]}) {{\n    "+upper+
                  "\n    } else {\n    "+lower+"\n    }"+ring[end:])


def change_forward(header):
    """The standalone entry uses a separate function with the original four-cycle root."""
    marker = "template<bool Before, bool Inverse, bool Held, class Roots>"
    start = header.index(marker)
    end = header.index("\n}", start)
    call = "x = column_run<false,1,1>(x,q,table,1);"
    assert header.count(call) == 2
    block = _replace(header[start:end], call, "plain_split(x);")
    pairs = "\n".join(f"    plain_pair(x.r{i},x.r{i+8});" for i in range(8))
    helper = """PAIR_INLINE void plain_pair(S& a, S& b) {
    const S x = a;
    a = x+b;
    b = x-b;
}

PAIR_INLINE void plain_split(ColumnWords& x) {
"""+pairs+"\n}\n\n"
    return header[:start]+helper+block+header[end:]


def dispatch(data, signed, block, addressing):
    header = data[column.HEADER]
    start = header.index("            const int t = carry_tile(word);")
    stop = header.index("\n        }\n    }", start)
    body = header[start:stop]
    if signed:
        body = """            const int t = S(word)>>24;
            Staged& a = staged[0];
            const int first = first_row(id);
            if (t<=0) {
                if (t<0) continue;
                initialize<A>(work,draws,a.carry,first,edge_slope,parity);
            }
            advance<A>(work,draws,a.carry,first,t,edge_slope,parity,next);"""
    if block:
        ring = _replace(data[RING], "template<int A>\nRING_STEP void advance",
                        "template<int A, bool Upper>\nRING_STEP void advance")
        data[RING] = _replace(ring, "if (index >= length/2)", "if constexpr (Upper)")
        call = "advance<A>(work,draws,a.carry,first,t,edge_slope,parity,next);"
        spaces = " "*(12 if signed else 16)
        body = _replace(body, call, ("\n"+spaces).join((
            "if (id>=24) {", "    "+call.replace("<A>", "<A,true>"),
            "} else {", "    "+call.replace("<A>", "<A,false>"), "}")))
    header = header[:start]+body+header[stop:]
    if addressing in ("epoch", "both"):
        header = _replace(header, "for (int epoch=0;", "for (unsigned long long epoch=0;")
    if addressing in ("pairs", "both"):
        header = _replace(header, "const U offset = (word&0x00ffe008u)<<1;",
                          "const auto offset = (word&0x00ffe008u)*2ull;")
    data[column.HEADER] = header


def build(radix, mode, guard="first", *, source=None, signed=False, addressing="base"):
    with redirect_stdout(None):
        if source is None:
            source = base.port_data(radix, False)
        data = base.build(source, plain_exit=True, radix=radix)
    if mode != "control":
        change_carry(data, base.winner(radix), "recover" if mode == "block" else mode, guard)
        data[rounded.LAYOUT] = change_forward(data[rounded.LAYOUT])
    if signed or mode == "block":
        dispatch(data, signed, mode == "block", addressing)
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable the signed checks")
    ranges(base.winner(base.RADIX))
