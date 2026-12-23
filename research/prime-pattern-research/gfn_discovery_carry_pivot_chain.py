"""Host UBSan replay of the generated grouped carry, with fresh checkpoint constants."""

from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_discovery_carry_pivot import PivotPlan, certify, first, rescale, search
from gfn_discovery_carry_pivot_work import conversion, payload
from gfn_discovery_carry_triples import sharp, triples
from gfn_discovery_even_chain import check_source
from gfn_discovery_even_pair import even_plan
from gfn_discovery_middle_reuse_chain import checked_chain
from gfn_discovery_parity_chain import compile_staged, stage
from gfn_discovery_parity_check import BLOCK, GUARD, N, output_limit
from gfn_discovery_parity_dense import constants
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_parity_kernel import ROOT, kernel
from gfn_discovery_parity_schedule import controls, schedule
from gfn_dither_device import initializer
from gfn_five_sources import _replace


def dense_bound(p, even):
    """Recompute the guaranteed miss count for a larger representative."""
    c, q = p.radix, p.s*p.t
    amp = c//22+1
    length = N//8
    peak = 10*length
    second = N*(529*peak)**2
    assert max(peak*amp**2, second) < GUARD*q and second < p.s
    radius = sum(part*prime//p.s for part, (prime, *_) in zip(p.parts, p.fields[:5], strict=True))
    residual = Fraction(max(528*peak+radius, 3*(484*second+radius)), c)
    mass = sum(p.fixed)
    projection = Fraction(mass, 2*BLOCK**2)+Fraction(25 if even else 13, 2*BLOCK)
    assert 65536*(projection+residual) < 4
    mu = Fraction(p.t, c)
    error = 1+Fraction(mass, 2*BLOCK)+Fraction(mass, 2*BLOCK**2)
    top = mu*sum(v*r//p.t for v, r in zip(p.cofactors, p.fixed, strict=True))+error
    drift = Fraction(radius*(c+1), p.t)+error/mu+top/(2*BLOCK**2)
    threshold = int((Fraction(1, 2)+drift)*q/amp**2)
    assert 3*length < threshold < peak-7
    misses = (peak-threshold-1)//7+(peak-threshold+1)//2
    print("Adjusted radius, drift, guaranteed misses", radius, float(drift), misses)
    return misses


def checked_header(p, source, alternate, even):
    """For each actual inverse, also evaluate the original paired expressions."""
    checks = """
    const W reference = W(I(x[0])*x[1])+W(I(x[2])*x[3]);
    for (int j=0; j<6; ++j) {
        const S word = reduce(paired<5>(x,plan.first[j],reference),plan.q[5+j]);
        assert(result.p[j] == word);
        assert(result.sent[j] == S(U(x[5+j])-U(word)));
    }
"""
    if alternate:
        checks += """
    {
        const auto original = result;
"""+conversion(p, alternate)+"""
        for (int j=0; j<6; ++j) {
            assert(result.p[j] == original.p[j]);
            assert(result.sent[j] == original.sent[j]);
        }
        result = original;
    }
"""
    anchor = "    // D_i has the parity" if even else "    // Off-diagonal terms"
    return _replace(source, anchor, checks+anchor)


def run(folder, plan, mode, alternate=None, even=False):
    controls(plan)
    data = payload(plan, mode, even)
    data[kernel.CARRY] = checked_header(plan, data[kernel.CARRY], alternate, even)
    stage(folder, data)
    limits = {q: sharp(q) for q, *_ in plan.fields}
    (folder/"parity_constants.hpp").write_text(constants(plan, limits=limits))
    (folder/"parity_schedule.h").write_text(schedule(plan))
    restart = "gfn_discovery_parity_restart.h"
    text = (ROOT/restart).read_text()
    start = text.index("constexpr I scales[] = ")
    end = text.index(";", start)
    scales = initializer(scale for *_, scale in plan.fields)
    (folder/restart).write_text(text[:start]+"constexpr I scales[] = "+scales+text[end:])
    source = folder/"pivot.cpp"
    chain = check_source() if even else checked_chain()
    source.write_text(_replace(chain, "misses>=634195", f"misses>={dense_bound(plan, even)}"))
    compile_staged(folder, source=source)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable trajectory and compiler assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--even", action="store_true", help="Check the doubled pair basis")
    args = parser.parse_args()
    p = first()
    _, pairs, pivot, _ = search(p)
    if args.even:
        certify(p, pairs, {q: output_limit(q) for q in PRIMES}, even=True)
        doubled = rescale(even_plan(p), tuple(2*x for x in pairs))
        cases = [("double-even pairs", doubled, "pairs", None)]
    else:
        tripled, _ = triples(p)
        cases = [
            ("pairs", PivotPlan(p, pairs), "pairs", None),
            ("two triples", tripled, "groups", "hybrid"),
            ("one pivot", PivotPlan(p, pivot), "groups", None),
        ]
    for label, plan, mode, alternate in cases:
        print("Checking", label)
        with TemporaryDirectory() as tmp:
            run(Path(tmp), plan, mode, alternate, args.even)
