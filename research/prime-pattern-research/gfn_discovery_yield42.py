"""Estimate prime prevalence at small powers on the canonical five-prime grid."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import comb, exp, fsum, log, log1p, log2, prod, sqrt
from statistics import NormalDist
from time import process_time

from flint import arb, arb_mat, ctx, fmpz
import numpy as np

import gfn_core_rank as core
import gfn_discovery_parity_grid as grid
import gfn_tail_grid as shifted
from gfn_axis_separation import factor
from gfn_discovery_history import EULER
from gfn_sign_ranking import screen
from polynomial import tail
from structure import primes_through


DEPTHS = (11, 12, 14)
SEED = 202612220421
LIMIT = 1 << 20
PRIMES = primes_through(LIMIT)[1:]
REFERENCE = {2: 2.745626925667051, 4: 5.357927758170484,
             8: 4.185588799515763, 16: 7.342867083960422}
AUDITED_PRIMES = {
    2: "2ce73edb1ec030ecdf3c79bf4883467c8016173e0ac8de4d82e184b3021fb596",
    4: "961f498effa6142a9807947d231c807a7922f5deef4b09018e4380b137fcdc01",
}
FROZEN = {
    2: {
        0: "70365bc7d90f7659135d9bb6490b0434283d8fa11bf8500be00253f954dc7954",
        11: "c8c1bb6a6836752dc418073f6e74d8e73ec00d79e8e4421a16c2554cb7c61bcb",
        12: "7c2a20927491ede9b4ce191c1c91d715addf811a8185e0096e56e55262cef461",
        14: "2c8e2cd847109cb7a2fa61370d8ce349b591df1753f02f3e36d797c5938c618a",
    },
    4: {
        0: "9df577144fa0a9473468147491643ae507b9ec61eb55d7d07ec1d25a4c678415",
        11: "29436b69b1436401af5073083206321b3d3091faf51f209bb897c24ec825ed34",
        12: "c62ecdb5bc53fa30a98227a21aa25d9fe1252f6d3a0684844f46d7e8e2589d3e",
        14: "e0dfac670402d57dc903d500f6d970bd81be23c5d791826c1e450faddaba37b8",
    },
}


def l_product(degree):
    """Replace the principal eigenvalue by 1 in the group convolution matrix."""
    modulus = 2*degree
    units = range(1, modulus, 2)
    weights = {a: -(arb(a)/modulus).digamma()/modulus for a in units}
    shift = (1-sum(weights.values()))/degree
    matrix = [[weights[a*pow(b, -1, modulus) % modulus]+shift for b in units]
              for a in units]
    value = arb_mat(matrix).det()
    assert value > 0 and value.rad() < 1e-25
    return float(value)


@cache
def corrections(degree):
    modulus = 2*degree
    orders = {}
    for residue in range(1, modulus, 2):
        orders[residue] = next(j for j in range(1, degree+1) if pow(residue, j, modulus) == 1)

    def log_term(q):
        order = orders[q % modulus]
        first = log1p(-degree/q) if order == 1 else 0
        return first-(degree//order)*log1p(-1/q**order)

    constant = 2*exp(fsum(map(log_term, PRIMES)))/l_product(degree)
    assert abs(constant-REFERENCE[degree]) < 1e-11
    # Bound the tail at residue 1 and at all remaining odd integers.
    error = (degree**2*(1+LIMIT//modulus)+degree*(1+LIMIT//2))/(2*LIMIT*(LIMIT-degree))
    print("Degree, constant through 2^20, log tail (ppm)", degree, constant, error*1e6)
    progression = [q for q in PRIMES if q % modulus == 1]
    result = {}
    for b in DEPTHS:
        survival = exp(fsum(log1p(-degree/q) for q in progression if q < 1 << b))
        units = exp(fsum(log1p(-degree/((q-1)*(q-degree)))
                         for q in progression if q > 1 << b))
        relative = constant/(survival*EULER*b*log(2))
        result[b] = relative
        print("Bits, complete-period and unit sensitivity", b, relative, relative*units)
    return result


def historical():
    """Read only the published count totals for positives. Reconstruct denominators."""
    for name, shift, populations, counts in (
        ("core", 1, core.populations, [(244004, 223339, 29986), (202126, 185815, 12649)]),
        ("shifted", 4, shifted.populations, [(42377, 38879, 5235), (87841, 80615, 5507),
                                            (140316, 129048, 4399)]),
    ):
        for level, (data, totals) in enumerate(zip(populations(), counts, strict=True), 2):
            ds = data[0]
            degree = 1 << level
            positive = totals[-1]
            predicted = corrections(degree)
            start = 0
            for b, target in zip((11, 12), totals[:2], strict=True):
                moduli = [q for q in PRIMES if start < q < 1 << b and q % (2*degree) == 1]
                ds = ds[screen(ds, shift, level, moduli)]
                assert len(ds) == target
                rates = EULER*b/(degree*(shift+np.log2(ds)))
                expectation = rates.sum()
                print("Archive, degree, bits, survivors, primes, E, raw, adjusted",
                      name, degree, b, target, positive, expectation, positive/expectation,
                      positive/(expectation*predicted[b]))
                start = 1 << b


def sample(columns, rows):
    rng = np.random.Generator(np.random.PCG64(SEED))
    tags = rng.integers(0, 16, size=comb(len(grid.VARIABLE), 5), dtype=np.uint8)
    eligible = grid.unpack(r.unique for r in rows)
    ranks = np.full(eligible.shape, -1, dtype=np.int32)
    for i, mask, group in grid.family_ranks(columns, rows, eligible):
        ranks[i, mask] = group
    assert np.array_equal(ranks >= 0, eligible)
    split = tags[ranks]
    return ranks, {2: eligible & (split < 2), 4: eligible & (split == 2)}


def fingerprint(ids):
    return sha256(np.asarray(ids, dtype="<u4")).hexdigest()


def cut(columns, rows, degree, selected):
    """Group negative inverse column powers, then strike matching rows."""
    live = [int.from_bytes(buf, "little") for buf in np.packbits(selected, axis=1, bitorder="little")]
    start = 0
    for b in DEPTHS:
        for q in PRIMES:
            if q >= 1 << b:
                break
            if q <= start or q % (2*degree) != 1:
                continue
            groups = {}
            for j, (value, _) in enumerate(columns):
                key = q-pow(value, -degree, q)
                groups[key] = groups.get(key, 0) | (1 << j)
            for i, row in enumerate(rows):
                live[i] &= ~groups.get(pow(row.key, degree, q), 0)
        yield b, np.flatnonzero(grid.unpack(live)).astype(np.int32)
        start = 1 << b


def prepare(columns, rows, degree, selected):
    start = process_time()
    ids = np.flatnonzero(selected)
    assert fingerprint(ids) == FROZEN[degree][0]
    print("Degree, sample, digest", degree, len(ids), fingerprint(ids))
    left = np.array([log2(value) for value, _ in columns])
    right = np.array([log2(row.key) for row in rows])
    correction = corrections(degree)
    panels = {}
    for b, ids in cut(columns, rows, degree, selected):
        assert fingerprint(ids) == FROZEN[degree][b]
        i, j = divmod(ids, grid.SIZE)
        heights = degree*(left[j]+right[i])
        # log2(1 + C^-D) is less than 2^-315 on these two panels.
        assert heights.min() > 316
        p = EULER*b/heights
        effect = 2.802*sqrt((p*(1-p)).sum())/p.sum()
        panels[b] = ids, p
        print("Depth, survivors, digest, baseline, adjusted, 80% detectable change",
              b, len(ids), fingerprint(ids), p.sum(), p.sum()*correction[b], effect)
    print("Screen and preparation CPU seconds", process_time()-start, flush=True)
    return panels


def prove(columns, rows, degree, ids):
    start = process_time()
    atoms = grid.VARIABLE
    assert all(fmpz(p).is_prime() for p in atoms)
    parts = {r.d: tuple(factor(r.d).elements()) for r in rows}
    for d, factors in parts.items():
        assert prod(factors) == d and all(fmpz(p).is_prime() for p in factors)
    row_parts = [parts[r.d]+tuple(atoms[t] for t in r.pair) for r in rows]
    col_parts = [tuple(atoms[t] for t in triple) for _, triple in columns]
    positives = []
    for cell in ids.tolist():
        i, j = divmod(cell, grid.SIZE)
        base = rows[i].key*columns[j][0]
        if core.certify(base, degree, row_parts[i]+col_parts[j]) is not None:
            positives.append(cell)
    assert fingerprint(positives) == AUDITED_PRIMES[degree]
    print("Degree, proved primes, digest, CPU seconds", degree, len(positives),
          fingerprint(positives), process_time()-start, flush=True)
    return np.array(positives, dtype=np.int32)


def evaluate(rows, ranks, degree, panels, positives):
    z = NormalDist().inv_cdf(.9875)
    fraction = {2: 2/16, 4: 1/16}[degree]
    multipliers = np.array([r.d for r in rows])
    for b, (ids, rates) in panels.items():
        positions = np.searchsorted(ids, positives)
        assert np.array_equal(ids[positions], positives)
        hits = np.zeros(len(ids), dtype=np.float64)
        hits[positions] = 1
        expected = rates.sum()
        ratio = len(positives)/expected
        groups, indices = np.unique(ranks.ravel()[ids], return_inverse=True)
        residual = np.bincount(indices, weights=hits-ratio*rates)
        se = sqrt((1-fraction)*(residual**2).sum())/expected
        independent = sqrt((rates*(1-rates)).sum())/expected
        d = multipliers[ids//grid.SIZE]
        actual_by_d = np.bincount(d, weights=hits)
        expected_by_d = np.bincount(d, weights=rates)
        leave_out = (len(positives)-actual_by_d)/(expected-expected_by_d)
        leave_out = leave_out[expected_by_d > 0]
        assert len(leave_out) == 61
        adjust = corrections(degree)[b]
        print("Degree, bits, active groups, ratio, cluster interval, adjusted ratio and interval",
              degree, b, len(groups), ratio, ratio-z*se, ratio+z*se, ratio/adjust,
              (ratio-z*se)/adjust, (ratio+z*se)/adjust)
        print("Independent interval, leave-one-multiplier range",
              ratio-z*independent, ratio+z*independent, leave_out.min(), leave_out.max())
    before, after = (len(panels[b][0]) for b in (12, 14))
    predicted = 14*corrections(degree)[14]/(12*corrections(degree)[12])
    print("Matched lossless lift, predicted lift, random expected hits, expected misses",
          before/after, predicted, len(positives)*after/before, len(positives)*(1-after/before))


def main():
    if not __debug__:
        raise RuntimeError("The proof and inventory checks require assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--historical", action="store_true")
    parser.add_argument("--labels", action="store_true")
    args = parser.parse_args()
    with ctx.workprec(192):
        if args.historical:
            historical()
        degree = grid.N
        bound = tail(82, degree, Fraction(7*degree*21, 10), 0)
        bound += tail(82, 1, 0, 0, rational_only=True)+Fraction(1, 2*((1 << 82)-1))
        print("Conditional complete-period log correction at 82 bits", float(bound))
        columns = grid.axis()
        rows = grid.select(columns)
        ranks, samples = sample(columns, rows)
        panels = {d: prepare(columns, rows, d, selected) for d, selected in samples.items()}
        if args.labels:
            for d, panel in panels.items():
                positives = prove(columns, rows, d, panel[max(DEPTHS)][0])
                evaluate(rows, ranks, d, panel, positives)


if __name__ == "__main__":
    main()
