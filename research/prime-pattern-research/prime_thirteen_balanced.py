"""Measure whether the denser of two balanced assignments predicts proved primes."""

from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from math import prod
from time import process_time_ns as clock

from flint import ctx, fmpz
import numpy as np

from gfn_core_rank import certify, replay
from gfn_sign_ranking import screen
from prime_thirteen_exponents import segment
from prime_thirteen_geometry_replay import OFFSETS
from structure import primes_through


PANELS = (
    (8, (17, 41, 73, 89), 1_000_000, 14_000_000),
    (16, (97, 113, 137, 193), 15_000_000, 32_000_000),
)
MULTIPLIERS = (502, 538)


@dataclass
class Panel:
    power: int
    factors: tuple
    x: np.ndarray
    bases: np.ndarray
    deep: np.ndarray
    choices: dict
    fees: dict


def fingerprint(name, values):
    print(name, values.shape, sha256(values.tobytes()).hexdigest())


def line_mask(center):
    return sum(1 << j for j, delta in enumerate(OFFSETS) if fmpz(center+delta).is_prime())


def yields(values):
    """Two totals per rectangle, first diagonal and then cross."""
    cells = values.reshape(-1, 2, 2)
    return cells[:, 0] + cells[:, 1, ::-1]


def orient(scores, random):
    diagonal, cross = yields(scores).T
    return np.where(diagonal == cross, random, cross > diagonal).astype(np.uint8)


def assignments(orientations):
    indices = np.arange(len(orientations))
    picked = np.zeros((2*len(indices), 2), dtype=bool)
    picked[2*indices, orientations] = True
    picked[2*indices+1, 1-orientations] = True
    return picked


def freeze(power, factors, low, high):
    begin = clock()
    a = prod(factors)
    assert all(fmpz(p).is_prime() and p % 8 == 1 for p in factors)
    assert all(fmpz(d//2).is_prime() and d % 2 == 0 for d in MULTIPLIERS)
    assert a > 12*30_030 and a*max(MULTIPLIERS)*high < 1 << 63
    x = low+1+8*np.flatnonzero(segment(low, high)[1::8])
    assert low % 8 == 0 and x.min() > max(MULTIPLIERS)
    bases = np.multiply.outer(a*x, MULTIPLIERS)
    steps = power.bit_length()-1
    early = [q for q in primes_through(4096) if (q-1) % (2*power) == 0]
    live = screen(bases.ravel(), 0, steps, early).reshape(bases.shape)
    rows = np.flatnonzero(live.all(axis=1))
    indices = rows[:min(32_768, len(rows)//256*256)]
    print("Power, x inputs, outputs passed, paired x, retained x",
          power, len(x), live.sum(), len(rows), len(indices))
    assert len(indices) > 0
    x = x[indices].astype("<u8")
    bases = bases[indices]
    random = np.random.default_rng(202612233000+power).integers(
        0, 2, size=len(indices)//2, dtype=np.uint8)
    fees = {"random": clock()-begin}

    begin = clock()
    masks = np.fromiter((line_mask(base//2) for base in bases.ravel().tolist()),
                        count=bases.size, dtype="<u2").reshape(bases.shape)
    totals = np.bitwise_count(masks)
    choices = {"random": random, "dense": orient(totals, random)}
    fees["dense"] = fees["random"]+clock()-begin

    begin = clock()
    late = [q for q in primes_through(16384) if q > 4096 and (q-1) % (2*power) == 0]
    deep = screen(bases.ravel(), 0, steps, late).reshape(bases.shape).astype(np.uint8)
    choices["direct"] = orient(deep, random)
    fees["direct"] = fees["random"]+clock()-begin

    print("Output bit range", *((int(b)**power+1).bit_length() for b in (bases.min(), bases.max())))
    print("Active x", x.min(), x.max(), "deep passes", deep.sum())
    print("Mask counts and untied rectangles", np.bincount(totals.ravel()),
          np.count_nonzero(np.diff(yields(totals), axis=1)))
    for name, data in dict(x=x, masks=masks, deep=deep, **choices).items():
        fingerprint(name, data)
    return Panel(power, factors, x, bases, deep, choices, fees)


def decisions(panel):
    flags = np.zeros_like(panel.bases, dtype=np.uint8)
    fees = np.empty((*flags.shape, 2), dtype=np.int64)
    for row, x in enumerate(panel.x.tolist()):
        for col, d in enumerate(MULTIPLIERS):
            start = clock()
            base = int(panel.bases[row, col])
            factors = (*panel.factors, 2, d//2, x)
            proof = certify(base, panel.power, factors)
            mid = clock()
            if proof is not None:
                replay(base, panel.power, proof, primes=factors)
                flags[row, col] = 1
            fees[row, col] = mid-start, clock()-mid
    assert np.all(flags <= panel.deep)
    fingerprint("Prime flags", flags)
    return flags, fees


def binomial_row(n):
    result = [1]
    for k in range(n):
        result.append(result[-1]*(n-k)//(k+1))
    return result


def upper_tail(outcomes, hits):
    """Exact probability of >= hits under independent random diagonal flips."""
    baseline = int(outcomes.min(axis=1).sum())
    differences = np.ptp(outcomes, axis=1)
    _, unit, double = np.bincount(differences, minlength=3).tolist()
    suffix = binomial_row(unit)
    for k in reversed(range(unit)):
        suffix[k] += suffix[k+1]
    count = 0
    for j, ways in enumerate(binomial_row(double)):
        required = max(0, hits-baseline-2*j)
        if required <= unit:
            count += ways*suffix[required]
    assert suffix[0] == 1 << unit
    return Fraction(count, 1 << (unit+double))


def uncertainty(outcomes, choices, power):
    chosen = outcomes[np.arange(len(choices)), choices]
    total = outcomes.sum(axis=1)
    ratio = 2*chosen.sum()/total.sum()
    probability = upper_tail(outcomes, int(chosen.sum()))
    print("Half total, lift, exact upper tail", total.sum()/2, ratio, float(probability))
    if power > 16:
        return
    rng = np.random.default_rng(202612234000+power)
    blocks = len(choices)//128
    draws = rng.integers(0, blocks, size=(19_999, blocks))
    selected = chosen.reshape(blocks, 128).sum(axis=1)[draws].sum(axis=1)
    population = total.reshape(blocks, 128).sum(axis=1)[draws].sum(axis=1)
    assert np.all(population > 0)
    low, high = np.quantile(2*selected/population, [.025, .975])
    print("Block 95% interval", low, high)
    return ratio >= 1.05 and probability < Fraction(1, 40) and low > 1


def evaluate(panel):
    print("Classifying power", panel.power)
    flags, costs = decisions(panel)
    print("All primes and all label CPU ms", flags.sum(), costs.sum()/1e6)
    outcomes = yields(flags)
    passed = uncertainty(outcomes, panel.choices["dense"], panel.power)
    hits, price = {}, {}
    for name, choice in panel.choices.items():
        mask = assignments(choice)
        assert np.all(mask.sum(axis=1) == 1) and np.all(mask.sum(axis=0) == len(choice))
        if name == "direct":
            mask &= panel.deep.astype(bool)
        hits[name] = int(flags[mask].sum())
        assert hits[name] == outcomes[np.arange(len(choice)), choice].sum()
        check, proof = costs[mask].sum(axis=0)
        total = panel.fees[name]+check+proof
        price[name] = total/hits[name]
        print(name, "tested, hits, missed, recall", mask.sum(), hits[name],
              int(flags.sum())-hits[name], hits[name]/flags.sum())
        print("Setup, test, proof, unselected label and per prime ms", panel.fees[name]/1e6,
              check/1e6, proof/1e6, (costs.sum()-check-proof)/1e6, price[name]/1e6)
    scheduled = (passed and hits["dense"] >= hits["direct"]
                 and price["dense"] < min(price["direct"], price["random"]))
    print("Criteria and schedule", bool(passed), bool(scheduled))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--labels", action="store_true", help="Decide both panels after freezing them")
    args = parser.parse_args()
    ctx.threads = 1
    panels = [freeze(*sample) for sample in PANELS]
    assert int(panels[0].bases.max())//2+12*30_030 < int(panels[1].bases.min())//2
    if args.labels:
        for panel in panels:
            evaluate(panel)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable sample and decision checks")
    main()
