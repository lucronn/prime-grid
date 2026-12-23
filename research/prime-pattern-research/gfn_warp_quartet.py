"""Direct four-term signed square using the named-register warp layout."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_warp_scalar as scalar
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_pair_envelope import COFACTORS, FIELDS, N, R, SignedCarry, center, word_bounds
from gfn_warp_exchange import COMPILER, CONNECTED, EXTRA, RUNTIME, TRANSFORM, WARP, kernels, rounded


# Use two of the four rows previously reserved for the terminal split.
# The pre-permuted roots in the preceding level may have opposite orientation.
PARENT_ROOTS = """
    for (int i=0; i<deep; ++i) {
        const auto square_root_entry = [&](int index) {
            const int64_t r = out[index].value;
            const Root result = oriented::encode(U(r*r%q),q);
            if (oriented::rounded_high(result.quotient,S(q))!=result.value)
                throw std::runtime_error("quartet root did not round trip");
            return result.quotient;
        };
        bank->tail[3*deep+i] = square_root_entry(4*deep+i);
        bank->tail[4*deep+i] = square_root_entry(6*deep-1-i);
    }
"""


TERMINAL = """
// Square modulo X^4 - W. Reversed parents return the square divided
// by W. Their saved root is the reciprocal, before the sibling sign.
template<bool Reverse, bool Negative>
PAIR_INLINE void quartet(S* v, Root root, S q) {
    using oriented::I;
    const S a = oriented::reduce(v[0],q);
    const S b = oriented::reduce(v[1],q);
    const S c = oriented::reduce(v[2],q);
    const S d = oriented::reduce(v[3],q);
    I t0, t1, t2, t3;
    if constexpr (Reverse) {
        const S A = oriented::times(Negative ? -a : a,root,q);
        const S B = oriented::times(Negative ? -b : b,root,q);
        t0 = I(a)*A+I(c)*c+2*(I(b)*d);
        t1 = 2*(I(A)*b+I(c)*d);
        t2 = I(b)*B+I(2*A)*c+I(d)*d;
        t3 = 2*(I(A)*d+I(B)*c);
    } else {
        const S C = oriented::times(Negative ? -c : c,root,q);
        const S D = oriented::times(Negative ? -d : d,root,q);
        t0 = I(a)*a+I(c)*C+I(b)*(2*D);
        t1 = 2*(I(a)*b+I(c)*D);
        t2 = I(b)*b+2*(I(a)*c)+I(d)*D;
        t3 = 2*(I(a)*d+I(b)*c);
    }
    const auto finish = [&](I value) {
        const S z = oriented::finish(value,q);
        if constexpr (Negative) return oriented::center(z,q);
        return oriented::reduce(z,q);
    };
    v[0] = finish(t0);
    v[1] = finish(t1);
    v[2] = finish(t2);
    v[3] = finish(t3);
}

PAIR_INLINE void terminal(S* x, S q, const Bank* table, int start) {
    const Root w = load<deep>(table,start+3*deep,q);
    quartet<false,false>(x,w,q);
    quartet<false,true>(x+4,w,q);
    const Root reciprocal = load<deep>(table,start+4*deep,q);
    quartet<true,false>(x+8,reciprocal,q);
    quartet<true,true>(x+12,reciprocal,q);
}

"""


def layout():
    source = scalar.layout()
    source = _replace(source, "        else bank->back[i-7*deep] = r.quotient;\n    }",
                      "        else bank->back[i-7*deep] = r.quotient;\n    }"+PARENT_ROOTS)
    start = source.index("// Fuse the last forward split")
    end = source.index("PAIR_INLINE int column_lane", start)
    return source[:start]+TERMINAL+source[end:]


def recovery_pair(weights):
    folded = [f"{w*(2-q)%R}u" for w, q in zip(weights, FIELDS, strict=True)]
    return initializer(weights)+", "+initializer(folded)


def plan(d, shift, *, omitted_scale=2):
    """Compensate for the factor of two per unnormalized inverse level omitted."""
    assert omitted_scale in (2, 4, 8)
    weights = SignedCarry((d << shift)**4, 1).weights
    revised = [center(omitted_scale*w, q) for w, q in zip(weights, FIELDS, strict=True)]
    for w, q, m in zip(revised, FIELDS, COFACTORS, strict=True):
        assert abs(w) <= q//2 and (w*m*(N//(2*omitted_scale))-R**6) % q == 0
        assert (w*m*(N//2)-R**6) % q != 0
    return "".join(_replace(rounded.paired.carry.specialization(d, mult, shift=shift),
                            recovery_pair(weights), recovery_pair(revised)) for mult in (1, 3))


def host_source():
    source = _replace(scalar.host_source(), "const W scale = W(length)*", "const W scale = W(length/2)*")
    source = _replace(source, "if (canonical != scale*source[i]%q)",
                      "if (source[i]) assert(canonical != 2*scale*source[i]%q);\n"
                      "            if (canonical != scale*source[i]%q)")
    return source.replace(".back[", ".tail[4*deep+").replace("->back[", "->tail[4*deep+")


def check_ranges():
    word_bounds()
    for q in FIELDS:
        assert 7*q < 2*R and 4*q*q < 2**63
        # A rounded weight with input <= q has magnitude < 9q/14.
        assert 2*9*q < 14*(R//2)
        assert 4*q*q + (R//2)*q < (R//2)*R
        # The widest centered sibling fits below 9q/14 after one correction.
        assert 14*(4*q*q+(R//2)*q) < 23*q*R
        assert (14+9)*q < 14*(R//2)
    print("Range checked for all fields, largest numerator bound", 4*max(FIELDS)**2)


def counts(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    totals = []
    for label, source in (("scalar", scalar.layout()), ("quartet", layout())):
        (folder/rounded.LAYOUT).write_text(source)
        total = 770*8257*256
        for name, ops in kernels(folder, "#include <gfn_pair_transform.cuh>\n"):
            middle = "middle" in name
            assert ops["bar.sync"] == (2 if middle else 1)
            assert ops["bar.warp.sync"] == (2 if middle else 0)
            assert ops["shfl.sync.bfly.b32"] == (0 if middle else 8)
            if middle:
                assert ops["ld.global.b32"] == (31 if label == "scalar" else 25)
            print(label, name.partition("detail")[2].partition("EE")[0], sum(ops.values()),
                  "scalar global loads", ops["ld.global.b32"])
            total += sum(ops.values())*len(FIELDS)*(N//16)
        totals.append(total)
    assert totals[0] == 9_094_660_608
    print("Virtual totals including carry", totals, "reduction %", 100*(1-totals[1]/totals[0]))


def check(folder, *, host_program=host_source, omitted_scale=2):
    host = folder/TRANSFORM.name
    host.write_text(host_program())
    compiler = [*COMPILER, "-I", folder, "-I", rounded.ROOT]
    run([*compiler, host, "-o", folder/"square"], check=True, timeout=40)
    run([folder/"square"], check=True, timeout=60)
    obj = folder/"layout.o"
    run([*compiler, "-DDITHER_COMBINED", "-c", host, "-o", obj], check=True, timeout=40)
    connected = folder/CONNECTED.name
    connected.write_text(CONNECTED.read_text())
    for shift, d in ((4, 55_826_137_939), (1, 425_666_959_249)):
        rounded.stage_grid(folder, d, shift)
        (folder/rounded.paired.carry.PLAN).write_text(plan(d, shift, omitted_scale=omitted_scale))
        flags = [f"-DPACKED_D={d}ULL", f"-DGFN_BASE_SHIFT={shift}"]
        run([*compiler, *flags, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             connected, obj, "-lgmpxx", "-lgmp", "-o", folder/"connected"],
            check=True, timeout=40)
        run([folder/"connected"], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("--static", action="store_true")
    args = cli.parse_args()
    check_ranges()
    with TemporaryDirectory() as tmp:
        counts(Path(tmp))
        if not args.static:
            check(Path(tmp))
