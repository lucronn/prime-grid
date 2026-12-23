"""Test truncated dyadic characters on the two real mixed progressions."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import isqrt
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import ctx, fmpz
from gmpy2 import powmod

from grid_proth_mix31 import replay as riesel_mask
from grid_proth_mixskip import project as project_minus
from grid_strip_holdout import small_primes
from proth_cm58wraplogarchive import project as project_plus
from proth_cm58wraplogreuse import WIDE, clear, survivors
from proth_cm58wraplogtagband import merged_masks
from proth_diffusion_extension import selected
from sieve import BASE, COUNT, EXPONENT

M = EXPONENT - 1
DEPTH = 18
LOW, HIGH = 1 << 31, 1 << 39
TABLE = Path(__file__).with_suffix(".csv")
TABLE_SHA = "22de840cf26a6151e60fc11416060b9b35ec0c8ed13de4a23c882e08e36ffb4b"
MASK_SHA = {
    -1: "2dad04b1bf66f3d93c9d0599e39ba6756185fb0f30ba3fc541387ff18d868b81",
    1: "d817d17a899ec8e7edaedf227be8798bdc0b658e9be5d9d2838b14080005a89d",
}


def primes():
    """Sieve the coefficients c of c*2^DEPTH ± 1, including partial ends."""
    step = 1 << DEPTH
    start, stop = LOW//step, HIGH//step + 1
    sievers = [(p, pow(step, -1, p)) for p in small_primes(isqrt(HIGH)) if p > 2]
    for sign in (-1, 1):
        flags = np.ones(stop - start, dtype=bool)
        for p, inv in sievers:
            flags[(-start - sign*inv) % p::p] = False
        q = (start + np.flatnonzero(flags))*step + sign
        yield q[(q > LOW) & (q < HIGH)].astype(np.uint64)


def false_hit(q, s):
    """At a simple prime, a local sum vanishes precisely when psi(q) = -1."""
    a = (q - 1) if q % 4 == 1 else (q + 1)
    v = (a & -a).bit_length() - 1
    symbol = 1 if q % 12 in (1, 11) else -1
    return (v > s and symbol == -1) or (v == s and symbol == 1)


def verify(rows):
    assert rows == sorted(set(rows))
    assert len(rows) == len({(a, i) for a, i, q in rows}) == len({q for a, i, q in rows}) == 103
    for sign, i, q in rows:
        assert sign in (-1, 1) and 0 <= i < (WIDE if sign == 1 else COUNT)
        assert LOW < q < HIGH and q % (1 << DEPTH) in (1, (1 << DEPTH)-1)
        assert fmpz(q).is_prime()
        d = 2+3*i if sign == 1 else 2*(BASE+6*i)
        # A simple divisor suffices. Compute in the original progression.
        residue = (d*pow(2, M, q*q) + sign) % (q*q)
        assert residue != 0 and residue % q == 0
        assert int(powmod(2, -M, q)) == (-sign*d) % q
        for s in range(3, HIGH.bit_length()):
            step = 1 << s
            target = 0 if fmpz(3).jacobi(q) == -1 else step
            assert false_hit(q, s) == (q % (2*step) in ((target-1) % (2*step), target+1))
    print("Distinct positions", Counter(sign for sign, i, q in rows))
    universal = [row for row in rows if all(false_hit(row[2], s) for s in range(3, 23))]
    assert universal == [(1, 237_455_229, 2_877_292_543)]
    print("False zeros at every depth from 3 to 22", universal)
    for s in range(3, HIGH.bit_length()):
        errors = [(a, b, q) for a, b, q in rows if false_hit(q, s)]
        if errors and (s == 3 or s >= DEPTH-1):
            print("Depth, false zero counts by sign, example", s,
                  Counter(a for a, b, q in errors), errors[0])


def apply(mask, sign, rows):
    indices = np.array(sorted({i for a, i, q in rows if a == sign}), dtype=np.uint64)
    assert selected(mask, indices).all()
    before = survivors(mask)
    clear(mask, indices)
    after = survivors(mask)
    assert before - after == len(indices)
    assert sha256(mask).hexdigest() == MASK_SHA[sign]
    print("Sign, before, after, updated SHA-256", sign, before, after, sha256(mask).hexdigest())


def check_cubes(negative, positive):
    """Check the divisor-exclusion hypothesis on both original bitmaps."""
    assert M % 3 == 2 and BASE % 6 == 5
    assert 2048**3 > max(BASE+6*COUNT, 3*WIDE)
    for root in range(1, 2048):
        i, rem = divmod(root**3 - BASE, 6)
        if rem == 0 and 0 <= i < COUNT:
            assert not (negative[i//8] >> (i % 8)) & 1
        t, rem = divmod(2*root**3 - 2, 3)
        if rem == 0 and t < WIDE:
            assert not (positive[t//8] >> (t % 8)) & 1
    print("All cube exceptions absent from the two starting masks")


def updated_masks(rebuild=False):
    negative = riesel_mask()
    positive = merged_masks()[0]
    assert survivors(negative) == 10_521_988 and survivors(positive) == 20_581_832
    check_cubes(negative, positive)
    rows = load()
    if rebuild:
        q = np.sort(np.concatenate(list(primes())))
        assert (q[1:] > q[:-1]).all()
        assert all(fmpz(p).is_prime() for p in q.tolist())
        assert (len(q), int(q.sum())) == (321_017, 87_005_991_810_892_203)
        print("Sieved primes, sum, SHA-256", len(q), int(q.sum()), sha256(q.astype("<u8")).hexdigest())
        generated = [(-1, i, p) for i, p in project_minus(negative, q)]
        generated.extend((1, i, p) for i, p in project_plus(positive, q))
        assert sorted(generated) == rows
    apply(negative, -1, rows)
    apply(positive, 1, rows)
    return negative, positive


def load():
    raw = TABLE.read_bytes()
    assert sha256(raw).hexdigest() == TABLE_SHA
    header, *data = raw.decode("ascii").splitlines()
    assert header == "sign,index,divisor"
    rows = [tuple(map(int, line.split(","))) for line in data]
    verify(rows)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for verification")
    ctx.threads = 1
    parser = ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    args = parser.parse_args()
    start = perf_counter()
    if args.rebuild:
        updated_masks(rebuild=True)
    else:
        load()
    print("Archive SHA-256 and seconds", sha256(TABLE.read_bytes()).hexdigest(),
          round(perf_counter()-start, 3))
