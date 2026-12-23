"""Deliver the scaled quotient in eleven words on the anchor grid."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random
from struct import pack
from tempfile import TemporaryDirectory

from gfn_aligned_carry import D_MAX, GUARD_INT, T_BOUND, paired
from gfn_aligned_kernel import (CARRY, EMIT, KERNEL, PLAN, READ, RUNTIME, WRITE,
                                compile_oracle, kernels, specialization)
from gfn_aligned_round import SharedRound, banks, kernel, record_check, vector_transfer
from gfn_anchor_grid import SHIFT, axes
from gfn_dither import TABLE, center, dot, shift
from gfn_five_sources import _replace
from gfn_pair_envelope import FIELDS, LARGE, R, SMALL, montgomery
from gfn_pair_kernel import ROOT, signed_source


LANES = 8257*256
BASELINE = 9_077_750_272
TRANSFORM = BASELINE-762*LANES
CORRECTION_BOUND = SHIFT*D_MAX*64000+(SHIFT//2)*sum(T_BOUND[:4])


def bounds():
    assert CORRECTION_BOUND < 2**55
    maxima = []
    for j, q in enumerate(FIELDS):
        row = (sum(T_BOUND[:4])+T_BOUND[j])*(q//2)+CORRECTION_BOUND
        word = row//R+q//2+1
        emit = (T_BOUND[j]+word)*(q//2)+word
        assert row < 2**63 and word < R//2 and 2*emit < q*R
        maxima.append((row, word, 2*emit/(q*R)))
    print("Short row, reduced word, ratio to final limit", *(max(c) for c in zip(*maxima)))


def groups():
    for x, y in product(combinations(range(6, 11), 2), combinations(range(6), 2)):
        yield y+x


def checks():
    rng = Random(20261221565)
    digest = sha256()
    counts = Counter()
    for group in groups():
        multiple = SHIFT*prod(FIELDS[j] for j in group)
        lo, hi = -(-SMALL//multiple), LARGE//multiple
        for d in (next(k for k in range(lo, lo+4) if k%2 == 0 and k%3),
                  next(k for k in range(hi, hi-4, -1) if k%2 == 0 and k%3)):
            for a in (1, 3):
                plan = SharedRound(group, d, a)
                b = plan.radix
                points = [0, GUARD_INT, -GUARD_INT, b//2, 1, -1, rng.randint(-GUARD_INT, GUARD_INT)]
                words = [plan.scaled_lift(x, rng.randrange(2048)) for x in points]
                slopes = shift([plan.projected_slope(t) for t in words])
                rows, quotients = [], []
                for t, slope in zip(words, slopes, strict=True):
                    small = plan.adjustment(t, slope, rng.randrange(TABLE))
                    z, old = plan.split(t, small)
                    quotients.append(z)
                    correction = SHIFT*(d*small+paired(t, plan.r))-a*sum(t)
                    assert abs(correction) <= CORRECTION_BOUND
                    row = old.copy()
                    for j, q in enumerate(FIELDS):
                        if j not in group:
                            diagonal = center(a*(plan.t//q), q)
                            short = paired([t[k] for k in group], plan.short_rows[j])
                            raw = short+correction+diagonal*t[j]
                            assert abs(raw) < 2**63
                            row[j] = montgomery(raw, q)
                            assert abs(row[j]) < R//2
                            counts["missing diagonal"] += (old[j]-row[j]) % q != 0
                        assert (R*row[j]-plan.factor[j]*z) % q == 0
                    rows.append(row)
                for i, (x, t, z) in enumerate(zip(points, words, quotients, strict=True)):
                    sign = 1 if i else -1
                    digit = a*x-b*z+sign*quotients[i-1]
                    for j, q in enumerate(FIELDS):
                        f = plan.factor[j]
                        own = center(plan.raw[j]*f, q)
                        prev = sign*rows[i-1][j]
                        value = t[j]*own+rows[i][j]*center(-b, q)+prev
                        assert 2*abs(value) < R*q
                        result = montgomery(value, q)
                        assert abs(result) < q and (result*R**2-f*digit) % q == 0
                        counts["stale"] += (rows[i][j]-rows[i-1][j]) % q != 0
                        counts["wrong wrap"] += i == 0 and 2*prev % q != 0
                        counts["missing scale"] += (f-1)*t[j]*plan.raw[j] % q != 0
                        counts["emitted"] += 1
                        digest.update(pack("<i", result))
    assert counts["emitted"] == 46_200 and min(counts.values()) > 0
    print("Endpoint and mutation counts", counts, "SHA", digest.hexdigest())


def compact(plan, sources):
    """Keep the first few T diagonals separate and fold the rest into their quotients."""
    assert 0 <= sources <= 7
    code = kernel(plan)
    if sources == 7:
        return code
    record = f"S z[fields], source[{sources}];" if sources else "S z[fields];"
    code = _replace(code, "S z[fields], source[7];", record)
    fill = """    #pragma unroll
    for (int j=0; j<7; ++j) result.source[j] = x.t[j+4];
"""
    for section in (WRITE, READ, fill):
        code = _replace(code, section, section.replace("7", str(sources)) if sources else "")
    code = _replace(code, "x.subtotal)+correction;", f"""x.subtotal)+correction
                             +(j>={4+sources} ? I(x.t[j])*p.matrix[j].a[4] : 0);""")
    direct = """
        const I value = I(x.t[j])*p.raw[j]+I(current.z[j])*p.cancel[j]
                      + (i ? prev.z[j] : -prev.z[j]);
"""
    if not sources:
        return _replace(code, EMIT, direct)
    combined = _replace(EMIT, "} else {", f"}} else if (j<{4+sources}) {{")
    combined = combined.removesuffix("        }\n")+"""        } else {
            value = I(x.t[j])*p.raw[j]+I(current.z[j])*p.cancel[j]
                  + (i ? prev.z[j] : -prev.z[j]);
        }
"""
    return _replace(code, EMIT, combined)


def endpoints():
    left, right = axes()
    for i in (0, -1):
        _, a, x = left[i]
        _, b, y = right[i]
        group = tuple(sorted(a+b))
        order = list(group)+[j for j in range(11) if j not in group]
        yield i, order, [SharedRound(group, x*y, v) for v in (1, 3)]


def counts(folder, tag):
    result = {}
    for name, ops in kernels(folder, CARRY):
        assert ops["bar.sync"] == 2 and ops["mul.hi.s64"] == 1
        multiplier = next(v for v in (1, 3) if f"Li{v}E" in name)
        total = sum(ops.values())
        wide = sum(v for k, v in ops.items() if ".wide." in k)
        transfers = sum(v for k, v in ops.items() if ".shared" in k)
        whole = TRANSFORM+LANES*total
        reduction = 100*(1-whole/BASELINE)
        print(tag, multiplier, "wide, shared, total, whole, reduction %, clears",
              wide, transfers, total, whole, round(reduction, 8), reduction > 2.48)
        result[multiplier] = total
    assert set(result) == {1, 3}
    return result


def study(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    banks()
    original = signed_source((ROOT/KERNEL).read_text(), False)
    winner = 0
    for i, order, plans in endpoints():
        eligible = []
        variants = range(8) if i == 0 else sorted({0, 7, winner})
        for sources in variants:
            source = compact(plans[0], sources)
            header = "".join(specialization(p, order, True, source_count=sources) for p in plans)
            (folder/PLAN).write_text(header)
            (folder/KERNEL).write_text(vector_transfer(source, True, source_count=sources))
            result = counts(folder, (i, sources))
            if sources == 7:
                assert set(result.values()) == {647}
            if sources == 0:
                assert set(result.values()) == {657}
            worst = max(result.values())
            if sources <= 3 and (BASELINE-TRANSFORM-LANES*worst)*10000 >= 248*BASELINE:
                eligible.append((worst, sources))
        if i == 0 and eligible:
            winner = min(eligible)[1]
        print("Endpoint, eligible variants", i, eligible)
        if eligible:
            print("Selected sources, shared bytes", winner, (13+winner)*1024)
        if winner:
            assert any(s == winner for _, s in eligible)
        for sources in sorted({0, winner}):
            source = compact(plans[0], sources)
            (folder/PLAN).write_text("".join(specialization(p, order, True, source_count=sources)
                                             for p in plans))
            (folder/KERNEL).write_text(source)
            compile_oracle(folder, plans[0], order, record_check(original, source, source_count=sources))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable host checks")
    bounds()
    checks()
    with TemporaryDirectory() as tmp:
        study(Path(tmp))
