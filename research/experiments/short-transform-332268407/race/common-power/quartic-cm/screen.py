"""Sieve a quartic norm family by the four residue classes at each split prime."""
from hashlib import sha256
import json
from math import ceil, log, log1p, prod
from pathlib import Path
import sys

from flint import arb, ctx, fmpz
from criterion import K, LENGTH, parameter, require

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "plus-spectrum"))
from sieve import primes, sieve

BOUND = 1 << 20
BLOCK = 1 << 23


def forbidden(q):
    if q % 24 not in (1, 7):
        return []
    root2 = int(fmpz(2).sqrtmod(q))
    root3 = int(fmpz(-3).sqrtmod(q))
    omega = (root3 - 1) * pow(2, -1, q) % q
    d = pow(2, K, q)
    offset = pow(d, -1, q) + 65
    scale = pow(390, -1, q)
    hits = sorted((t * w - offset) * scale % q
                  for t in (root2, -root2) for w in (omega, -1 - omega))
    require(len(set(hits)) == 4, "coincident roots")
    for j in hits:
        c = (1 + parameter(j) * d) % q
        require((c**4 + 2*c*c*d*d + 4*d**4) % q == 0, "nonroot")
    return hits


def size_bounds():
    ctx.prec = 128
    first = parameter(0)
    last = parameter(LENGTH - 1)
    require(K % 12 == 0 and (32*(last*last+3)**2).bit_length() <= K,
            "separation bound")
    low, high = [4 * (K*arb(2).log() + arb(t).log()) / arb(10).log()
                 for t in (first, last + 2)]
    lower = 100_000_014
    upper = 100_000_050
    require(lower < low < high < upper, "digit range")
    return lower + 1, upper


def model(trial, digits):
    # Random integer conditional density after sieving, with no tail correction.
    survival = prod(1 - 1/q for q in trial)
    tests = []
    for decimal_log in (digits[0]-1, digits[1]):
        probability = 1 / (survival * log(10) * decimal_log)
        tests.append(ceil(-log(2) / log1p(-probability)))
    seconds = 365 * 86400 / max(tests)
    return dict(inverse_survival=round(1/survival, 9),
                median_tests_range=tests, seconds_each=round(seconds, 6),
                doublings_each=2*K, products_in_long_chain=8*K,
                required_products_per_second=ceil(8*K / seconds))


def scan():
    digits = size_bounds()
    trial = primes(BOUND)
    rows = []
    for q in trial:
        roots = forbidden(q)
        if q < 500:
            d = pow(2, K, q)
            direct = [j for j in range(q)
                      if ((1 + parameter(j)*d)**4 +
                          2*(1 + parameter(j)*d)**2*d*d + 4*d**4) % q == 0]
            require(roots == direct, "exhaustive root check")
        if roots:
            rows.append((q, q, roots))
    digest = sha256()
    total = 0
    first_live = last_live = None
    for first in range(0, LENGTH, BLOCK):
        mask = sieve(rows, first, min(BLOCK, LENGTH-first))
        digest.update(mask)
        total += mask.count(1)
        if 1 in mask:
            if first_live is None:
                first_live = first + mask.index(1)
            last_live = first + mask.rindex(1)
    return dict(k=K, length=LENGTH, digits=list(digits), cutoff=BOUND,
                trial_primes=len(trial), split_primes=len(rows),
                progressions=4*len(rows), survivors=total,
                first=first_live, last=last_live, sha256=digest.hexdigest(),
                model=model(trial, digits))


if __name__ == "__main__":
    report = scan()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    require(json.loads(path.read_bytes()) == report, "screen record changed")
    print(report)
