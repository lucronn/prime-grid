"""Exact controls and interval replay for the real dyadic tower bound."""
from collections import Counter
from itertools import combinations, product
from time import process_time

from flint import acb, acb_poly, arb, ctx, fmpz, fmpz_poly

from grid_parallel_realnorm import direct_norm, resultant_norm, traces


X = fmpz_poly([0, 1])
FIRST_ANALYTIC = 117
EXACT_LEVELS = (8, 9, 10, 12)


def constants():
    m = FIRST_ANALYTIC
    assert (1 << (m-3)) >= (1 << 52) * (m+1) * 24**12
    assert (1 << (m-4)) < (1 << 52) * m * 24**12
    assert 31 * 99 * 17 > 32 * 100 * 16
    assert (1 << 10) > 17 * 3 * 10

    minimum = 110_730_937
    threshold = 100_000_000 * arb(10).log() / arb.const_log2()
    assert 3*(minimum-1)-1 < threshold < 3*minimum-1
    assert minimum+1 < 1 << 27
    assert 13 * 8_517_001 + 52 + 27 <= minimum
    print("First analytic level, minimum prize level", m, minimum)


def ramification_controls():
    """Check full norm valuations with variable content and multiplicity."""
    checked = 0
    for b in range(1, 5):
        extension = 16
        conductor = (1 << b) * extension
        minimal = X**(conductor//2) + 1
        uniformizer = 1-X**extension
        for content in range(3):
            for multiplicity in range(7):
                primitive = (X-1)**multiplicity + uniformizer * X**6
                value = primitive * uniformizer**content
                norm = abs(int(minimal.resultant(value)))
                assert norm and (norm & -norm) == 1 << (extension*content + multiplicity)
                checked += 1
    print("Full norm valuations", checked)


def templates():
    # Each signed pair (b, i, sign) represents sign*T_(b*R/8 + i).
    positions = [(0, 2), (0, 3)]
    positions.extend((1, i) for i in range(-3, 4))
    positions.extend((2, i) for i in range(-3, 0))
    for size in (1, 2):
        for slots in combinations(positions, size):
            for signs in product((1, -1), repeat=size):
                yield tuple((b, i, s) for (b, i), s in zip(slots, signs))


def unit_cases():
    phi = fmpz_poly.cyclotomic
    assert 1 + X + X**2 + X**3 + X**4 == phi(5)
    assert 1 + X**2 + X**3 + X**4 + X**6 == phi(5)*phi(6)
    assert sum(X**i for i in range(7)) == phi(7)
    assert (X + X**2 + X**3)**2 + (1 + X - X**3 - X**4)**2 == phi(3)**2 * phi(12)
    return {
        ((0, 2, 1),),
        ((0, 3, 1),),
        ((0, 2, 1), (0, 3, 1)),
        ((2, -2, 1), (2, -1, 1)),
        ((2, -2, -1), (2, -1, -1)),
    }


def norm_intervals(seed):
    """Log₂ of absolute real norms, using conjugate pairs of embeddings."""
    width = max(1, *(abs(i) for _, i, _ in seed))
    logs = [arb(0) for _ in range(FIRST_ANALYTIC)]
    eighth_root = acb(1, 1) / arb(2).sqrt()
    for a in (1, 3):
        u = eighth_root**a
        coefficients = [acb(0) for _ in range(2*width+1)]
        coefficients[width] = 1
        for b, i, sign in ((0, 1, 1),) + seed:
            phase = sign * u**b
            coefficients[width+i] += phase
            coefficients[width-i] += phase.conjugate()
        leading = abs(coefficients[-1])
        assert leading > 0
        roots = acb_poly(coefficients).roots(tol=arb(2)**-300, maxprec=512)
        assert len(roots) == 2*width
        for m in range(4, FIRST_ANALYTIC):
            leading *= leading
            roots = [z*z for z in roots]
            if m >= EXACT_LEVELS[0]:
                logs[m] += (leading.log() + sum(abs(z-u).log() for z in roots)) / arb.const_log2()
    return logs


def check_templates():
    trace = {m: traces(m) for m in (8, 9)}
    units = unit_cases()
    counts = Counter()
    small = []
    for seed in templates():
        logs = norm_intervals(seed)
        for m in EXACT_LEVELS:
            indices = (1,) + tuple(s * (b * (1 << (m-3)) + i) for b, i, s in seed)
            norm = direct_norm(m, indices)
            assert norm % 2 == 1
            assert (norm == 1) == (seed in units)
            assert logs[m].overlaps(arb(norm).log() / arb.const_log2())
            counts["folds"] += 1
            if m in trace:
                assert norm == resultant_norm(trace[m], indices)
                counts["resultants"] += 1
            if 1 < norm and 2*norm < 1 << (3*m):
                small.append((m, indices, norm))

        if seed in units:
            counts["units"] += 1
            continue
        counts["growing"] += 1
        for m in range(10, FIRST_ANALYTIC):
            assert 17 * logs[m] > 1 << m
            counts["interval bounds"] += 1
        # 2 log₂|N| <= Q log₂ M(H) + 24 at the last finite level.
        last = FIRST_ANALYTIC-1
        assert 100 * (2*logs[last]-24) > 99 * (1 << (last-3))

    assert counts["units"] == 5 and counts["growing"] == 283
    assert [(indices, n) for m, indices, n in small if m == 9] == [((1, 66, 67), 66_128_383)]
    assert fmpz(66_128_383).is_prime()
    print("Checks", dict(counts))
    print("Small nonunit norms by level", dict(Counter(m for m, _, _ in small)))


if __name__ == "__main__":
    ctx.prec = 384
    ctx.threads = 1
    start = process_time()
    constants()
    ramification_controls()
    check_templates()
    print("CPU seconds", round(process_time()-start, 3))
