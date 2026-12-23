"""Certify compact-carry savings against the cheapest matched control.

Pass the compiled root containing 484, 538 and scales. All prices are
nonnegative, with at least one positive component. Only summed work can
be priced jointly. The peak-work proxy uses a separate maximum per axis.
"""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import combinations
from math import lcm
from pathlib import Path

from gfn_discovery_compact_price import (
    ARMS, BASE, CONTROLS, CORNERS, LENGTH, actual, fixture, implementation,
    interval, profile, savings, total, wait_range,
)
from gfn_discovery_compact_scale import CASES, audit
from gfn_skip_compact_weights import dot, rays


METRICS = ("visits", "spacing", "waits")
TRIALS = tuple(arm for arm in ARMS if arm not in CONTROLS)


def first_word(scores, arm):
    """A linear ratio on each cheapest-control cone attains its best at a ray."""
    controls = [scores[name] for name in CONTROLS]
    directions = rays([tuple(-x for x in row) for row in controls])
    prices = {w: min(dot(row, w) for row in controls) for w in directions}
    gain, weights = max((1 - Fraction(dot(scores[arm], w), best), w)
                        for w, best in prices.items())
    active = [name for name in CONTROLS if dot(scores[name], weights) == prices[weights]]
    # The ratio-matrix bound must be exact for a single word: the ray
    # above witnesses the lower bound and the mixture witnesses the upper.
    assert gain == minimax({"first": scores}, arm)[0]
    print(arm, "first saving", f"{float(gain):+.9%}", gain, "prices", weights, "ties", active)
    return gain


def dual_certificate(tight, optimum):
    """Find weights on tight rows forcing every control to cost at least optimum.

    Tight rows lie on one plane, so a convex combination needs at most
    three of them. Pad shorter supports with zeros to reuse the 3D rays.
    """
    for support in combinations(tight, min(3, len(tight))):
        columns = [row + (0,)*(3-len(row)) for row in zip(*support, strict=True)]
        for weights in sorted(rays([tuple(-x for x in col) for col in columns])):
            if min(dot(col, weights) for col in columns) == optimum*sum(weights):
                assert not any(weights[len(support):])
                return {tight[row]: w for row, w in zip(support, weights) if w}
    raise AssertionError("Missing lower certificate for the mixture optimum")


def minimax(cases, arm):
    """Minimize the largest ratio of a control mixture to the trial.

    Each row contains C_i/T for one word, conversion choice and metric.
    Multiply every row by the same denominator for integer ray arithmetic.
    For any prices, cheapest control <= mixture <= ratio * trial. Thus
    1 - 1/ratio bounds the saving. At fixed exit all component costs are
    affine in the count of interior triplings, so the endpoint inequalities
    cover every intermediate word, including the measured first word.
    """
    rows = {}
    for key, scores in cases.items():
        for i, axis in enumerate(METRICS):
            row = tuple(Fraction(scores[name][i], scores[arm][i]) for name in CONTROLS)
            assert min(row) > 0
            rows.setdefault(row, (key, axis))
    scale = lcm(*(x.denominator for row in rows for x in row))
    integers = {tuple(x.numerator*(scale//x.denominator) for x in row): label
                for row, label in rows.items()}
    optimum, mix = min((Fraction(max(dot(row, w) for row in integers), sum(w)), w)
                       for w in rays(integers))
    ratio = optimum/scale
    tight = {row: key for row, key in integers.items() if dot(row, mix) == optimum*sum(mix)}
    dual = dual_certificate(tight, optimum)
    # Check both witnesses in the original fractional matrix. The dual
    # only certifies optimality of this common mixture across scenarios.
    assert min(mix) >= 0 and sum(mix) > 0 and min(dual.values()) > 0
    assert max(dot(row, mix) for row in rows) == ratio*sum(mix)
    for i in range(len(CONTROLS)):
        assert sum(row[i]*dual.get(key, 0) for row, key in rows.items()) >= ratio*sum(dual.values())
    return 1 - 1/ratio, mix, dual


def uniform(label, cases, first):
    for arm in TRIALS:
        bound, mix, dual = minimax(cases, arm)
        assert first[arm] <= bound
        print(label, arm, "uniform ceiling", f"{float(bound):+.9%}", bound,
              "mix", mix, "dual", dual)


def charged(profiles, fees, trips, mode, word):
    return {arm: total((1, interval(data[mode], *word)), (trips, fees[arm]))
            for arm, data in profiles.items()}


def sensitivity(corners, mixed, peak):
    """Control savings and common spacing + delay * waits interval for all words."""
    base = [case["base"] for case in corners]
    assert set(base) == {BASE}
    for arm in ("short", "straight"):
        trial = [case[arm] for case in corners]
        gaps = [total((1, old), (-1, new)) for old, new in zip(base, trial, strict=True)]
        limits = wait_range((0, 0, 0), gaps)
        assert all(spacing > 0 > waits for _, spacing, waits in gaps)
        threshold = min(Fraction(spacing, -waits) for _, spacing, waits in gaps)
        assert limits == (0, threshold)
        print(arm, "vs base first", savings([BASE], [mixed[arm]]),
              "all words", savings(base, trial), "0 <= delay <", threshold, float(threshold))
        print(arm, "vs base peak", savings([case["base"] for case in peak],
                                          [case[arm] for case in peak]))
    # Verify one cheapest control per axis over all corners before
    # interpolating the corresponding ratio for intermediate words.
    best = [min(CONTROLS, key=lambda name: peak[0][name][i]) for i in range(3)]
    reference = [tuple(case[name][i] for i, name in enumerate(best)) for case in peak]
    for case, row in zip(peak, reference, strict=True):
        assert all(row[i] == min(case[name][i] for name in CONTROLS) for i in range(3))
    print("Peak reference per axis", *best)
    for arm in TRIALS:
        print(arm, "peak saving", savings(reference, [case[arm] for case in peak]))


def run(root):
    fees = audit(root)
    print("Axes", METRICS, "mix order", CONTROLS, "dual keys ((d, trips, interior, exit), axis)")
    for d in CASES:
        with redirect_stdout(None):
            profiles = {arm: profile(root/str(d)/arm, d) for arm in ARMS}
        original = fixture(d)
        fields = {arm: implementation(original, arm)[0].fields for arm in ARMS}
        assert fields["base"] == original.fields
        assert fields["straight"] == fields["short"]
        assert all(fields[arm] == fields["packed"] for arm in TRIALS)
        charges = {"base": (0, 0, 0), "short": fees[d, "short"], "straight": fees[d, "short"]}
        charges.update({arm: fees[d, "packed"] for arm in TRIALS})
        combined, first = {}, []
        word = actual(d)
        for trips in (0, 1):
            print(d, "round trips", trips, "first word", word)
            cases = {(d, trips, *corner): charged(profiles, charges, trips, "sum", corner)
                     for corner in CORNERS}
            peak = [charged(profiles, charges, trips, "peak", corner) for corner in CORNERS]
            mixed = charged(profiles, charges, trips, "sum", word)
            n, last = word
            for arm in ARMS:
                lo, hi = (cases[d, trips, k, last][arm] for k in (0, LENGTH-1))
                assert total((LENGTH-1-n, lo), (n, hi)) == total((LENGTH-1, mixed[arm]))
            sensitivity(cases.values(), mixed, peak)
            first.append({arm: first_word(mixed, arm) for arm in TRIALS})
            uniform((d, trips), cases, first[-1])
            combined.update(cases)
        uniform((d, "both"), combined, {arm: max(g[arm] for g in first) for arm in TRIALS})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic, native and bound checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
