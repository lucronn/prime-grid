"""Alternating centered and biased layers for the signed generalized Fermat square."""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import floor, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_fold_reuse as fold
import gfn_half_fold_check as half
import gfn_wave_seeds as seeds
from gfn_aligned_octet_shift import HOST
from gfn_aligned_octet_transform import arithmetic, counts, shorter
from gfn_direct_sixteen import EXTRA, RUNTIME, WARP, padded_host, rounded
from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_oriented import largest
from gfn_pair_envelope import DELTA, LARGE, N, R, SMALL, SPAN_RISK, TABLE, exponential_lower


K = R//4
ORDER = N//4
FIELDS = largest(11, 1_103_626_242, ORDER)
Q = prod(FIELDS)
GUARD = F(995, 1000)
CONTROL = "twin_both_half"


def layers(q, reverse):
    """For inverse layers M is the largest input to either arm of the next join."""
    pad = max(q-K, 2*(K-q))
    for d in range(-2, 2):
        assert -pad <= d*K-d*q < (d+1)*K-d*q <= q+pad
    # The first inverse pair may consist of two weighted outputs.
    magnitude = q+2*((q+3)//4) if reverse else q
    sequence = [magnitude]
    for depth in (range(16, 0, -1) if reverse else range(18)):
        if depth%2 == int(reverse):
            magnitude += (R//2*q+magnitude*(q//2))//R
        else:
            magnitude = q+pad+(magnitude*(q//2)+R-1)//R
        sequence.append(magnitude)
    return sequence


def ranges():
    assert FIELDS[0] == 2105*ORDER+1 and all((q-1) % ORDER == 0 for q in FIELDS)
    rejected = largest(1, 2112*ORDER+2, ORDER)[0]
    assert rejected == 2112*ORDER+1 and max(layers(rejected, False)) >= R//2
    records = []
    for q in FIELDS:
        forward = layers(q, False)
        inverse = layers(q, True)
        assert max(forward+inverse) < R//2
        assert inverse[-1] < 2*q
        terminal = half.folded_bound(forward[-1], q)
        raw = half.raw_bounds(q, terminal, 0xff)
        join = max(x+half.folded_bound(x, q) for x in raw)
        assert join < R//2
        assert max(q-K, 2*(K-q)) < q//4
        records.append((max(forward), max(inverse), forward[-1], max(raw), join, inverse[-1]-2*q))
    print("Field indices", [q//ORDER for q in FIELDS])
    print("Peaks forward, inverse, terminal, uncorrected, join, excess over 2q",
          *map(max, zip(*records, strict=True)))
    print("Next prime, forward peak under same recurrence", rejected, max(layers(rejected, False)))


def certificate():
    """The diagonal parity doubles the reconstruction period from Q to 2Q."""
    assert 5443*LARGE**2 < Q < 10543*SMALL**2
    assert 3*Q+SMALL < 64000*SMALL*(SMALL-1)
    assert all(SMALL <= (d << shift)**4 <= seeds.LIMIT**4 for shift, d, _ in CASES.values())
    delta = DELTA+F(64002, SMALL)
    rho = F(1, TABLE)
    gamma = rho+4*rho**2
    second = F(1, 4)+rho**2+(1+delta)**2*rho
    incoming = N*(2*(1+delta)/SMALL+F(1, SMALL**2))
    assert 2*delta < rho and gamma < F(15264, 10**9)
    assert 4*second**2 < seeds.guard.VAR and 2*((1+delta)**2+gamma) < seeds.guard.BOUND
    distance = GUARD*Q/LARGE**2-2*(1+delta)**2-N*gamma-incoming
    variance = (N//2)*seeds.guard.VAR
    exponent = distance**2/(2*variance+2*seeds.guard.BOUND*distance/3)
    risk = seeds.guard.SLOTS/exponential_lower(F(floor(1000*exponent), 1000), 150)
    assert risk < SPAN_RISK
    print("Q/C², strip T, independent exponent, risk", Q/LARGE**2, Q/SMALL**2,
          float(distance), float(exponent), float(risk))
    # Use the earlier grouped proof after confirming the exact retained endpoint.
    seeds.certify()
    retained = distance+GUARD*Q*(F(1, seeds.LIMIT**8)-F(1, LARGE**2))
    print("Retained ratio, T", Q/seeds.LIMIT**8, float(retained))
    for g, terms, tilt in ((512, 4, F(162, 10000)), (1024, 6, F(142, 10000))):
        ordinary = seeds.adaptive_log(g, terms, tilt)
        fixed = seeds.adaptive_log(g//2, 2, tilt, split_self=(terms == 6))
        score = tilt*retained-(N//(2*g))*ordinary-2*fixed
        lower = F(floor(score*1000), 1000)
        risk = seeds.guard.SLOTS/exponential_lower(lower, 150)
        assert risk < SPAN_RISK
        print("Retained group, exponent floor, span risk", g, float(lower), float(risk))


BUTTERFLIES = """
PAIR_INLINE void split(S& a, S& b, Root root, S q, S nq, bool reverse, bool skip) {
    const S input = reverse ? b : a;
    const S other = reverse ? a : b;
    const S x = skip ? input : fold(input,nq);
    const S y = skip ? oriented::times(other,root,q) : floor_times(other,root,q);
    const S sum = skip ? x+y : (x-q)+y;
    const S difference = x-y;
    a = reverse ? difference : sum;
    b = reverse ? -sum : difference;
}

template<bool Last>
PAIR_INLINE void join(S& a, S& b, Root root, S q, S nq, bool swap,
                      bool direct, bool skip, bool biased) {
    // Only the biased inputs require subtracting q. Narrow after the subtraction.
    const S sum = biased ? S(U(a)+U(b)-U(q)) : a+b;
    const S delta = direct || swap ? a-b : b-a;
    const S plain = Last ? oriented::reduce(sum,q) : (skip ? sum : fold(sum,nq));
    const S weighted = Last || skip ? oriented::times(delta,root,q) : floor_times(delta,root,q);
    a = swap ? weighted : plain;
    b = swap ? plain : weighted;
}

"""


def layout():
    """Keep the fixed octet's oriented exchanges and restrict the root order."""
    source = fold.layout(CONTROL)
    header = "out[0] = {S(q),-S(q)};"
    source = shorter(_replace(source, header, "out[0] = {S(q),0};"))
    source = _replace(source, "out[0] = {S(q),S(((W(1)<<32)+q/2)/q)};", header)
    begin = source.index("PAIR_INLINE S lift_negative(")
    end = source.index("PAIR_INLINE S half_fold(", begin)
    source = source[:begin]+BUTTERFLIES+source[end:]
    for i in range(3):
        source = _replace(source, f"Negative ? half_fold(v[{i}],nq) : oriented::center(v[{i}],q)",
                          f"half_fold(v[{i}],nq)")
    # The separate terminal split at global depth 17 is always corrected.
    assert source.count("quotient,false,false);") == 8
    begin = source.index("    if constexpr (Inverse) join<Base==1>")
    end = source.index("\n}", begin)
    return source[:begin]+"""    constexpr bool skip_forward = Base==1 || (Depth&1);
    constexpr bool skip_inverse = Base!=1 && !(Depth&1);
    constexpr bool biased = skip_inverse || (Base==8192 && Depth==3);
    const S nq = table->first[0].quotient;
    if constexpr (Inverse) join<Base==1>(a,b,w,q,nq,swap,direct,skip_inverse,biased);
    else split(a,b,w,q,nq,!direct && reverse,skip_forward);"""+source[end:]


def stage(folder):
    (folder/rounded.ARITHMETIC).write_text(arithmetic(FIELDS))
    (folder/rounded.LAYOUT).write_text(layout())


def geometric(folder):
    stage(folder)
    host = padded_host(True, row=True).split("#ifdef DITHER_COMBINED")[0]
    body = _replace(HOST, "ACTIVE", "{" + ",".join(map(str, FIELDS)) + "}")
    body = _replace(body, "CHECK_SHIFT", "assert(w->first[0].quotient == -S(q));")
    src = folder/"geometric.cpp"
    src.write_text(host+body)
    run([*rounded.paired.COMPILER, "-I", folder, "-I", rounded.ROOT, src, "-o", folder/"geometric"],
        check=True, timeout=45)
    run([folder/"geometric"], check=True, timeout=60)


def compiler(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    old = counts(folder, fold.layout(CONTROL))
    stage(folder)
    revised = counts(folder, layout())
    totals = []
    for label, records in (("original", old), ("skipped", revised)):
        per_lane = []
        for phase in ("forward", "middle", "inverse"):
            ops = records[phase]
            per_lane.append(ops.total())
            print(label, phase, ops.total(), {op:n for op,n in sorted(ops.items())
                  if op.startswith(("mul.", "mad.", "bar.", "shfl.", "shr.", "ld.global"))})
            for op in ops.keys() | old[phase].keys():
                if op.startswith(("ld.shared.", "st.", "bar.", "shfl.")):
                    assert ops[op] == old[phase][op]
        totals.append(sum(per_lane)*len(FIELDS)*(N//16))
    print("Transforms alone", totals, 100*(1-totals[1]/totals[0]))
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions for range and transform checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("bounds", "compiler", "geometric"))
    args = parser.parse_args()
    ranges()
    if args.only in (None, "bounds"):
        certificate()
    with TemporaryDirectory() as tmp:
        if args.only in (None, "compiler"):
            compiler(Path(tmp))
        if args.only in (None, "geometric"):
            geometric(Path(tmp))
