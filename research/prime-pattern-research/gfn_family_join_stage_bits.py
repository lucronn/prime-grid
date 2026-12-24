"""Measure full proof-script weights on the released fourth-power fixtures."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
from time import process_time

from flint import ctx, fmpz
import gmpy2 as mp

from gfn_family_four_connected import N, SPAN, REFERENCE, component, even, load, proof_prefix
from gfn_family_four_timing import Z


def measure(z):
    start = process_time()
    a = (z & -z).bit_length()-1
    odd = z >> a
    w = prod(component(int(p), 37) for p, _ in fmpz(odd).factor())
    with redirect_stdout(None):
        head = proof_prefix(z)
    value, rem = divmod(mp.mpz(odd)**(4*N), w)
    length = value.bit_length()-1
    assert rem == 0 and value % 2 and length > 2*SPAN
    assert value >> (length-SPAN) == mp.mpz(head, 2)
    assert (int(value % (1 << 25))*w-1) % (1 << 25) == 0
    # Reduce the power before exact division, keeping W in the modulus.
    tail = mp.powmod(odd, 4*N, mp.mpz(w) << SPAN)
    assert tail % w == 0 and tail//w == value % (mp.mpz(1) << SPAN)
    # Verify native GMP popcount with Python's separate integer representation.
    raw = value.to_bytes(length//8+1, "little")
    weight = mp.popcount(value)-1
    assert int.from_bytes(raw, "little").bit_count()-1 == weight
    plain = (2+4*a)*N-1
    early = head[1:].count("1")
    print(z, a, plain, length, weight, early, sha256(raw).hexdigest(),
          f"{process_time()-start:.3f}", flush=True)
    return Fraction(weight, length), Fraction(early, SPAN)


def compare(weights, trial):
    lo, hi = min(weights), max(weights)
    assert 0 < lo <= hi < 1
    # At x the cost is (1-x)*A+x*B. The ratio of two such costs is
    # between the corresponding endpoint ratios, by weighted averaging.
    limit = max((hi-lo)/hi, (hi-lo)/(1-lo))
    print("Triple percentages and maximum relative cost reduction %",
          *(f"{float(100*x):.9f}" for x in (lo, hi, limit)))
    if trial:
        from gfn_family_join_stage_score import SCORED, STEPS, assess, parse

        log = trial.read_text(encoding="ascii")
        with redirect_stdout(None):
            times = assess(log)["per_launch"]
        _, _, _, stages = parse(log)
        middle = sum(Fraction(stages[r][1]) for r in SCORED)/(STEPS*len(SCORED))
        single, triple = map(Fraction, times)
        costs = [middle+(1-x)*single+x*triple for x in (lo, hi)]
        saving = 1-min(costs)/max(costs)
        assert 0 <= saving <= limit
        print("Illustrative mixed time reduction at observed rates %", f"{float(100*saving):.9f}")


def main():
    if not __debug__:
        raise RuntimeError("enable script checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("live", type=Path, nargs="?", help="40-bit census, omit to run the control")
    cli.add_argument("--trial", type=Path, help="optional paired timing log")
    args = cli.parse_args()
    print("z, v2, plain, mixed, triples, first-span triples, odd LE SHA256, CPU seconds")
    if args.live is None:
        measure(Z)
        return
    with redirect_stdout(None):
        live = load(args.live, "<u8", REFERENCE[40][2])
        assert len(live) == 4_093_353 and (live[1:] > live[:-1]).all()
        fixtures = even.census(live, depth=40)[-1][1::3]
    assert len(fixtures) == 7 and all(z & -z == 1 << a for a, z in enumerate(fixtures))
    del live
    pairs = [measure(z) for z in fixtures]
    full, early = zip(*pairs, strict=True)
    print("Greatest absolute first-span error in percentage points",
          f"{float(100*max(abs(x-y) for x, y in pairs)):.9f}")
    print("Full scripts")
    compare(full, args.trial)
    print("First spans")
    compare(early, args.trial)


if __name__ == "__main__":
    with ctx.workprec(224):
        main()
