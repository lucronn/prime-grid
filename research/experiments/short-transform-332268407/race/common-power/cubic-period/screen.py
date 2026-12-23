"""Test the compressed period screen and find a full-size counterexample."""
from collections import Counter
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import sys

from flint import arb, ctx, fmpz
from period import START, check, obstruction, period_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"plus-spectrum"))
from sieve import primes

COUNT = 1 << 12
WIDTH = 64
BOUND = 1 << 20
C = 2


def size_at(k):
    # (y-1)^4 < N < y^4, use a small relative correction at huge y.
    log_y = arb(C).log() + k*arb(3).log()
    lower = 4*(log_y + (1-arb(2)**-100).log())/arb(10).log()
    upper = 4*log_y/arb(10).log()
    digits = int(upper.floor().unique_fmpz()) + 1
    check(k > 100 and digits-1 < lower < upper < digits, "digit bound")
    return digits


def hits(q):
    # X^3=-1, X != -1.  X = 4*9^(START+3i). Split i into two base-64 digits.
    start = 4*pow(9, START, q) % q
    step = pow(9, 9, q)
    baby = {}
    residue = pow(start, 3, q)
    for lo in range(WIDTH):
        baby.setdefault(residue, []).append(lo)
        residue = residue*step % q
    target = q-1
    jump = pow(step, -WIDTH, q)
    for hi in range(WIDTH):
        for lo in baby.get(target, ()):
            i = WIDTH*hi+lo
            x = 4*pow(9, START+3*i, q) % q
            if x != q-1:
                check((x*x-x+1) % q == 0, "nonfactor")
                yield i
        target = target*jump % q


def example(k, divisor, product):
    check(bool(fmpz(divisor).is_prime()) and divisor > BOUND, "factor cutoff")
    x = 4*pow(fmpz(9), k, product) % product
    check((x*x-x+1).gcd(product) == 1, "primorial")
    # Different evaluation from the sieve. Check the factor and matrix to q².
    y = 2*pow(3, k, divisor**2)
    n = (y**4-y*y+1) % divisor**2
    check(n % divisor == 0, "false factor")
    a, b, h, t = period_matrix(C, k, divisor)
    check(h != 0 and (a*t-b*h+1) % divisor == 0, "degenerate period")
    check((a+t-2*(-1)**k*y**3) % divisor == 0, "trace")
    check(obstruction(C, k) == 1, "wrong order")
    return dict(k=k, digits=size_at(k), period=6*k+1, factor=divisor,
                n_mod_factor_squared=n, matrix_mod_factor=[a,b,h,t])


def scan():
    ctx.threads = 1
    ctx.prec = 160
    check(START % 3 == 2 and WIDTH**2 == COUNT, "range")
    check(size_at(START-3) < 100_000_000 <= size_at(START), "threshold in progression")
    indices = [START+3*i for i in range(COUNT)]
    obstructions = [obstruction(C, k) for k in indices]
    first = [0]*COUNT
    tested = 0
    witness = None
    for q in primes(BOUND*2):
        if q % 12 != 1:
            continue
        if q <= BOUND:
            tested += 1
            for i in hits(q):
                if not first[i]:
                    first[i] = q
        else:
            for i in hits(q):
                if not first[i] and obstructions[i] == 1:
                    witness = example(indices[i], q, fmpz.primorial_ui(BOUND))
                    break
            if witness:
                break
    check(witness is not None, "missing counterexample")
    overlap = Counter()
    for k, g, trial in zip(indices, obstructions, first):
        if g > 1:
            y = 2*pow(3, k, g)
            check((y**4-y*y+1) % g == 0 and period_matrix(C, k, g)[2] == 0,
                  "invalid obstruction")
        overlap[f"period_factor_{int(g>1)}_trial_factor_{int(trial>0)}"] += 1
    digest = sha256()
    for pair in zip(first, obstructions):
        for value in pair:
            digest.update(value.to_bytes(8, "little"))
    return dict(c=C, start=START, stride=3, count=COUNT, bound=BOUND,
                digits=[size_at(indices[0]), size_at(indices[-1])],
                eligible_trial_primes=tested, max_obstruction=max(obstructions),
                counts=dict(overlap), factor_pair_sha256=digest.hexdigest(),
                largest_trial_factor=max(first), example=witness)


if __name__ == "__main__":
    report = scan()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(report == json.loads(path.read_bytes()), "record changed")
    print(report)
