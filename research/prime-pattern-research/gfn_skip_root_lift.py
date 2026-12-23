"""Certify two scaled roots and generate direct signed CRT terms for the parity row."""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import floor
from pathlib import Path
from unittest.mock import patch

import gfn_skip_layers as layers
import gfn_skip_slope as prior
import gfn_skip_slope_kernel as kernel
import gfn_skip_slope_native as native
from gfn_five_sources import _replace
from gfn_skip_parity_shift import sources as shift_parity
from gfn_skip_slope import (BASE, CASES, COFACTORS, FIELDS, GUARD, LARGE, N, Q,
                            R, SCALE, SLACK, SMALL, SPLIT, TABLE, UNIT, center, dot, nearest)
from gfn_skip_slope_counts import ROW_PINS


STEP = 1 << 29
D = BASE-195401*STEP
WEIGHTS = tuple(nearest(D, q) for q in FIELDS)
WIDE = tuple(3*q//4 for q in FIELDS)
FACTORS = tuple(R**5*pow((N//8)*m, -1, q) % q for m, q in zip(COFACTORS, FIELDS, strict=True))
ARMS = ("row", "parity", "root", "combined")


def scale(radix, a):
    return nearest(a*Q << 77, D*radix**2)


def choose():
    """The error term varying with u is proportional to sum(T_j |D mod q_j| M_j)/D."""
    weights = tuple(t*m for t, m in zip(WIDE, COFACTORS, strict=True))
    best = None
    for u in range(-(1 << 18), (1 << 18)+1):
        den = BASE+u*STEP
        cost = sum(abs(center(den, q))*w for q, w in zip(FIELDS, weights, strict=True))
        if best is None or cost*best[1] < best[0]*den:
            best = cost, den
    assert best[1] == D
    print("Denominator, reciprocal error", D, float(F(best[0], D*Q)))


def bound(den, caps):
    error = sum(F(t*abs(center(den, q)), den*q) for t, q in zip(caps, FIELDS, strict=True))
    packed = 3*10543*(error+F(STEP//2, den))+F(996*den, 1000 << 78)
    return error, packed+F(1, UNIT)+F(sum(caps)+8, 2*SCALE)+SLACK


def root_caps():
    """Use actual rounding residues at the final level, for either square root of −1."""
    plain, weighted = [], []
    for q, m, a in zip(FIELDS, COFACTORS, FACTORS, strict=True):
        seed = next(x for x in range(2, 128) if pow(x, (q-1)//2, q) == q-1)
        w = pow(seed, (q-1)//4, q)
        assert w*w % q == q-1 and (a*(N//8)*m-R**5) % q == 0
        last = layers.layers(q, True)[-1]
        assert last < R//2
        for out, factor in ((plain, a), (weighted, a*w)):
            residual = abs(center(R*factor, q))
            out.append((q*(R//2)+last*residual)//R)
    return plain, weighted


def certificate():
    plain, weighted = root_caps()
    caps = tuple(map(max, plain, weighted))
    assert all(t <= lim for t, lim in zip(caps, WIDE, strict=True))
    old = [bound(prior.D, t)[1] for t in (plain, weighted, caps)]
    print("Old bounds for sum, difference and unrestricted pairing", *map(float, old))
    assert old[0] < F(2, TABLE) < old[1]
    error, total = bound(D, WIDE)
    top = dot(caps, WEIGHTS)
    bias = error+F(top*abs(D-BASE), BASE*D)
    ratio = sum(F(t, q) for t, q in zip(caps, FIELDS, strict=True))
    assert ratio < F(714, 100) and top < 8*BASE and GUARD+bias < 1
    assert D % STEP == 0 and D//STEP < R//2
    packed = floor(((GUARD+error)*D+STEP//2)/STEP)
    assert packed < R//2 and packed*STEP*1000 < 996*D
    k = scale(SMALL, 3)
    assert 0 < scale(LARGE, 1) <= k < R and (R//2)*k < 1 << 63
    assert 5443*LARGE**2 < Q < 10543*SMALL**2
    assert F(3*Q, SMALL**2*(SMALL-1)) < SLACK and total < F(2, TABLE)
    print("Clean T, sum of ratios, top, bias, S bound, max K, error", caps, float(ratio),
          top, float(bias), packed, k, float(total))

    # Valid paired factors, dense sums, and correction through the last output.
    mass = sum(WIDE)+8
    assert max(WIDE)+max(WEIGHTS) < R//2
    assert max(6*max(WIDE)**2, 5*max(WEIGHTS)**2, mass*SPLIT) < 1 << 63
    high = mass*(UNIT//2+1)+((R//2*k) >> 18)+UNIT+mass+1
    assert high < 1 << 63
    adjustment = high//UNIT+1
    rows = []
    for t, q in zip(WIDE, FIELDS, strict=True):
        numerator = mass*(q//2)+adjustment
        z = (numerator+q*(R//2))//R
        emit = t*(q//2)+z*(q//2+1)
        assert numerator < 1 << 63 and z < R//2 and emit < q*(R//2)
        rows.append((z, (emit+q*(R//2))//R))
    print("Adjustment, quotient and emitted bounds", adjustment, *map(max, zip(*rows)))
    with patch.multiple(prior, D=D, LIMITS=WIDE, MASS=mass):
        assert prior.bound(D, 77, 10543) == total
        prior.check_risks()


def transform(source):
    # The aligned pair fits in spare slots before the existing twin planes.
    source = _replace(source, "Root first[single_capacity];", """Root first[single_capacity-2];
    RootTwin scaled;""")
    source = _replace(source, "    bank->first[1] = out[1];", """    bank->first[1] = out[1];
    static_assert(single_capacity-2 >= 2+2*root_rows);
    U a;
    switch (q) {
"""+"\n".join(f"        case {q}u: a = {a}u; break;" for q, a in zip(FIELDS, FACTORS, strict=True))+"""
        default: throw std::invalid_argument("unknown lift field");
    }
    bank->scaled = {oriented::encode(a,q), oriented::encode(U(W(a)*powers[1]%q),q)};""")
    return _replace(source, "    if constexpr (Inverse) join<Base==1>(a,b,w,q,nq,swap,direct,skip_inverse,biased);",
                    """    if constexpr (Inverse && Base==1) {
        static_assert(!direct && !swap && !biased && Depth==0);
        const RootTwin last = table->scaled;
        const S sum = S(U(a)+U(b));
        const S delta = S(U(b)-U(a));
        a = oriented::times(sum,last.a,q);
        b = oriented::times(delta,last.b,q);
    } else if constexpr (Inverse) join<false>(a,b,w,q,nq,swap,direct,skip_inverse,biased);""")


def direct_carry(source):
    """Raw inverse words now equal t. Use defined word wrap even after a bad store."""
    first = source.index("// Recover a signed lift")
    last = source.index("template<bool Paired, int Count", first)
    source = source[:first]+source[last:]
    edits = (
        ("recover(src[j*n+i],p.weights[j],p.folded[j],p.q[j])", "S(src[j*n+i])", 2),
        ("I common;", "W common;", 1),
        ("const Row& row, I common", "const Row& row, W common", 1),
        ("x[k]+row.a[k+1]", "S(U(x[k])+U(row.a[k+1]))", 1),
        ("x[k+1]+row.a[k]", "S(U(x[k+1])+U(row.a[k]))", 1),
        ("I value = 0;", "W value = 0;", 1),
        ("return value;", "return I(value);", 1),
        ("return S(value>>32)-correction;", "return S(U(value>>32)-U(correction));", 1),
        ("const I high_part = dot<Paired>(x.t,p.frac_hi,x.common)+projection+(I(draw)<<14);",
         "const W high_part = W(dot<Paired>(x.t,p.frac_hi,x.common))+W(projection)+(W(draw)<<14);", 1),
        ("(high_part+(low_part>>24))>>30", "I(high_part+W(low_part>>24))>>30", 1),
        ("dot<Paired>(x.t,p.matrix[j],x.common)+small", "I(W(dot<Paired>(x.t,p.matrix[j],x.common))+W(small))", 1),
        ("(i ? prev.z[j] : -prev.z[j])", "(i ? I(prev.z[j]) : -I(prev.z[j]))", 2),
    )
    for old, new, count in edits:
        assert source.count(old) == count, old
        source = source.replace(old, new)
    return source


def sources(arm, point):
    key = "row_"+point
    data = native.sources(key)
    assert native.fingerprint(data) == ROW_PINS[key]
    if arm == "row":
        return data
    if arm == "parity":
        return shift_parity(data)
    if arm not in ARMS:
        raise ValueError("invalid root layout")
    shift, d, _ = CASES[point]
    carry = kernel.full.carry
    header = layers.rounded.LAYOUT
    data[header] = transform(data[header])
    with patch.multiple(kernel, D=D, WEIGHTS=WEIGHTS, scale=scale):
        data[carry.PLAN] = kernel.plan(d, shift)
        data[carry.KERNEL] = direct_carry(kernel.converter())
    if arm == "combined":
        data = shift_parity(data)
    return data


def stage(root):
    for arm in ARMS:
        for point in CASES:
            data = sources(arm, point)
            folder = root/(arm+"_"+point)
            folder.mkdir(parents=True)
            kernel.stage(folder, data)
            print(folder.name, native.fingerprint(data))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed range checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--stage", type=Path)
    args = cli.parse_args()
    if args.stage:
        stage(args.stage)
    else:
        choose()
        certificate()
