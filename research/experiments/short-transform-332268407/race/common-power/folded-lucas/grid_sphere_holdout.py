"""Withhold an independent set of columns before classifying the other labels."""
from hashlib import sha256
from math import isqrt
from time import perf_counter

import numpy as np
from flint import ctx, fmpz

from grid_sphere_cross import E, R
from grid_sphere_orbitsigns import remaining_labels
from grid_sphere_tracegroup import (LAST, pixels, seven_bit, solve, square_corrections,
                                    square_parts, traces)
from grid_strip_holdout import small_primes

# Both rotations advance by two steps from the viewer. Keep the old trial cutoff.
EXPERIMENTS = ((23, 39), (25, 41))
CUTOFF = 193


def columns(e, signed=False):
    """All and filtered moment prefixes, followed by the three level-seven rows."""
    D = e-2
    m = (D-1)//2
    width = 1 << D.bit_length()
    assert width <= 1 << (D-2)
    moments = [sum(1 << i for i in range(D+1) if (c & i) == i)
               for c in range(width)]
    shift = D+1+m+1
    table = []
    for c in range(width*3*7):
        t = 1+4*c
        bits = moments[c % width]
        if t % 3:
            filtered = bits % (1 << (m+1))
            bits |= filtered << (D+1)
            if signed and t % 3 == 2:
                bits |= filtered << (shift+24)
        table.append(bits | (seven_bit(e, t) << shift))
    rhs = 1 | (1 << D) | (1 << (D+1+m))
    size = shift+24
    if signed:
        # H_m has coefficients ceil(m/2) mod 2 and 1 at m-1 and m.
        rhs |= (2+((m+1)//2 % 2)) << (size+m-1)
        size += m+1
    return table, rhs, shift, size


def rough_labels(e):
    """Common screen on all labels above the viewer, indexing a=2i+1."""
    scale = 1 << e
    count = (isqrt(scale-LAST-1)+1)//2
    keep = bytearray([1])*count
    for p in small_primes(CUTOFF):
        if p % 8 not in (1, 7):
            continue
        root = int(fmpz(scale % p).sqrtmod(p))
        for value in (root, -root):
            i = (value-1)*pow(2, -1, p) % p
            keep[i::p] = bytes(len(range(i, count, p)))
    return count, [2*i+1 for i, valid in enumerate(keep) if valid]


def index(a):
    return a//4 if a % 4 == 1 else (-a)//4


def reserve(e, rough, parts, table, size):
    """Greedy independent columns, descending n, without consulting prime flags."""
    basis = {}
    reserved = []
    masks = []
    for a in rough:
        if a in parts:
            continue
        mask = table[index(a) % len(table)]
        row = mask
        while row:
            top = row.bit_length()-1
            if top not in basis:
                basis[top] = row
                reserved.append((a, (1 << e)-a*a))
                masks.append(mask)
                break
            row ^= basis[top]
        if len(basis) == size:
            break
    assert len(basis) == size and min(n for _, n in reserved) > 1 << (e-1)
    return reserved, masks


def predict(source, e, rough, signed=False):
    start = perf_counter()
    assert source >= 21 and e-source == 16
    table, rhs, shift, size = columns(e, signed)
    parts = square_parts(e)
    reserved, masks = reserve(e, rough, parts, table, size)
    hidden = {n for a, n in reserved}
    print("Reserved", len(hidden), "largest |t|", reserved[-1][0],
          "SHA-256", sha256(str(sorted(hidden)).encode()).hexdigest(), flush=True)

    # The viewer provides the source marks and visible target primes.
    seed = list(traces(source)) + list(square_corrections(source))
    visible = list(traces(e, high=LAST))
    corrections = list(square_corrections(e, parts))
    requests = {n for group in (seed, visible, corrections) for _, n in group}
    assert max(requests) < min(hidden)
    flags = pixels(n for n in requests if n <= LAST)
    extra = requests - flags.keys()
    for n in extra:
        flags[n] = bool(fmpz(n).is_prime())
    for t, n in seed:
        if flags[n]:
            rhs ^= seven_bit(source, t) << shift
    for group in (visible, corrections):
        for t, n in group:
            if flags[n]:
                rhs ^= table[t//4 % len(table)]

    # Every remaining large input to the prediction is paid for explicitly.
    queried = 0
    reused = 0
    other_primes = 0
    for a in rough:
        n = (1 << e)-a*a
        if n in hidden or a in parts:
            continue
        if n in flags:
            reused += 1
            prime = flags[n]
        else:
            prime = fmpz(n).is_prime()
            queried += 1
        if prime:
            rhs ^= table[index(a) % len(table)]
            other_primes += 1
    rank, answers = solve(reserved, masks, rhs)
    assert rank == len(answers) == len(hidden) and answers.keys() == hidden
    elapsed = perf_counter()-start
    print("Viewer lookups, extra cofactor tests, reused cofactor flags, other tests",
          len(flags)-len(extra), len(extra), reused, queried)
    print("Rough square exclusions, conditional answers, inferred primes, extra calls vs direct",
          len(rough)-queried-reused-rank, rank, sum(answers.values()),
          queried+len(extra)-len(rough))
    print("Predictions SHA-256", sha256(str(sorted(answers.items())).encode()).hexdigest(),
          "wall seconds", round(elapsed, 5), flush=True)
    return answers, other_primes, elapsed


def check(e, rough, answers, other_primes):
    start = perf_counter()
    primes = sum(int(fmpz((1 << e)-a*a).is_prime()) for a in rough)
    elapsed = perf_counter()-start
    assert primes == sum(answers.values()) + other_primes
    divisors = list(small_primes(isqrt((1 << e)-1)))
    for n, expected in answers.items():
        assert int(fmpz(n).is_prime()) == expected
        assert all(n % p for p in divisors if p*p <= n) == expected
    print("Direct primes, wall seconds, independently trial-divided", primes,
          round(elapsed, 5), len(answers))
    return elapsed


def full_size():
    """Count identical columns directly on the current prize-size candidate list."""
    m = (E-3)//2
    assert (E-2).bit_length() <= R-2 and R > 5
    signed_rows = np.zeros((2, 7), dtype=np.int64)
    for residue, labels in remaining_labels():
        third = (1+pow(2, R, 3)*residue) % 3
        assert third in (1, 2)
        t = (1+pow(2, R, 7)*(labels % 7)) % 7
        signed_rows[third-1] += np.bincount((pow(4, m, 7)*t) % 7, minlength=7)
    rows = signed_rows.sum(axis=0)
    assert rows.sum() == 12_266_645 and rows[1] == rows[6] == 0
    # All moment prefixes only have their constant bit set on this strip.
    # Rotation rows 0,2,5 each add one bit. Rows 3 and 4 have the same mask.
    groups = signed_rows[:, [0, 2, 5, 3]].copy()
    groups[:, 3] += signed_rows[:, 4]
    assert groups.min() > 1
    print("Prize-size rotated residues 0..6", rows.tolist())
    print("Sizes of the four identical-column groups", groups.sum(axis=0).tolist())
    print("Groups split by t mod 3", groups.tolist())


def main():
    ctx.threads = 1
    cases = []
    shared = predicted = direct = 0
    for source, e in EXPERIMENTS:
        start = perf_counter()
        count, rough = rough_labels(e)
        shared += perf_counter()-start
        print("Exponent, outside, rough", e, count, len(rough))
        answers, other, elapsed = predict(source, e, rough)
        predicted += elapsed
        cases.append((e, rough, answers, other))
    # Both sets of predictions are final before either independent check.
    for case in cases:
        direct += check(*case)
    print("Shared screening, prediction incl. screening, direct incl. screening",
          *(round(x, 5) for x in (shared, shared+predicted, shared+direct)))
    del cases
    start = perf_counter()
    count, rough = rough_labels(43)
    screened = perf_counter()-start
    print("Extra signed rule, exponent 43, outside, rough", count, len(rough))
    answers, other, elapsed = predict(27, 43, rough, signed=True)
    comparison = check(43, rough, answers, other)
    print("Signed prediction and direct incl. common screen",
          round(elapsed+screened, 5), round(comparison+screened, 5))
    full_size()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
