"""A shared Euler criterion and a pair-list sieve for 3**15 norm addresses."""
from hashlib import sha256
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_poly

from grid_parallel_sqjointalign import matches, roots, split_positions
from grid_parallel_sqjointclosed import norm_positions
from principal_factorial_screen import remainder_tree

GENERATORS = (
    (3, 1), (1, 3), (5, 3), (3, 5), (7, 3), (9, 1), (3, 7), (9, 5),
    (11, 3), (1, 9), (9, 7), (7, 9), (15, 1), (3, 11), (11, 9),
)
BOUND = 8_000_000
LIMIT = 8_030_000


def trial_roots(q, f, length):
    if q % 4 == 1:
        return roots(q, f, length)
    if (f*length)**2 % q == 2:
        return {(pow(f, -1, q), 0)}
    return set()


def check_trial():
    length, positions, parts = split_positions(GENERATORS[:4])
    cases = inert = hits = 0
    for q in range(3, 150, 2):
        if length % q == 0 or not fmpz(q).is_prime():
            continue
        for f in range(q):
            predicted = matches(q, trial_roots(q, f, length), parts)
            direct = {j for j, v in positions if ((1-f*j)**2 + (f*v)**2) % q == 0}
            assert predicted == direct
            cases += 1
            hits += len(direct)
            if q % 4 == 3:
                inert += len(direct)
    assert (cases, hits, inert) == (2142, 2450, 42)
    print("Small cases, hits, inert hits", cases, hits, inert)


def witness(r, s, length, j, modulus):
    first = pow(s, length**2-j**2, modulus)
    second = pow(r, abs(j), modulus)
    return first + second if j >= 0 else first*second + 1


def decode(selected, length, scale, labels):
    """Recover locations by signed digits, two Newton recurrences and integer roots."""
    lower = 2*(scale*length).bit_length()-4
    count = (selected.bit_length()-1)//lower
    assert 4*count < lower and selected.bit_length() <= (lower+4)*max(1, count)
    if not count:
        assert selected == 1
        return []
    if (length.bit_length()+2)*count+1 >= scale.bit_length():
        # Only needed for unusually dense groups at reduced precision.
        split = len(labels)//2
        assert split
        first = selected.gcd(prod(labels[:split]))
        return sorted(decode(first, length, scale, labels[:split])
                      + decode(selected//first, length, scale, labels[split:]))

    assert selected % scale == 1
    tail = selected//scale
    digits = [1]
    trace_sums = [0]
    sums = [count]
    polynomial = [1]
    x = fmpz_poly([0, 1])
    previous, current = fmpz_poly([2]), 2*x
    for i in range(1, count+1):
        digit = (tail+scale//2) % scale - scale//2
        digits.append(int(digit))
        tail = (tail-digit)//scale
        trace = -i*digits[i] - sum(digits[r]*trace_sums[i-r] for r in range(1, i))
        trace_sums.append(trace)
        residual = trace - sum(int(current[r])*sums[r] for r in range(i))
        value, remainder = divmod(residual, int(current[i]))
        assert not remainder
        sums.append(value)
        value, remainder = divmod(-sum(polynomial[r]*sums[i-r] for r in range(i)), i)
        assert not remainder
        polynomial.append(value)
        previous, current = current, 2*x*current + (x*x-length**2)*previous
    roots_found = fmpz_poly(polynomial[::-1]).roots()
    assert len(roots_found) == count
    return sorted(int(j) for j, multiplicity in roots_found)


def proof_batch(size, m, exponent):
    length, positions = norm_positions(GENERATORS[:size])
    assert (m*length+1)**2 < 1 << exponent
    scale = fmpz(m) << exponent
    labels = [2+(scale*length)**2 - (1 + scale*j)**2 for j, v in positions]
    assert all(n % 24 == 17 for n in labels)
    start = process_time()
    direct = [pow(fmpz(3), (n-1)//2, n) == n-1 for n in labels]
    direct_time = process_time() - start

    start = process_time()
    modulus = prod(labels)
    r = pow(fmpz(3), scale, modulus)
    s = pow(r, scale//2, modulus)
    shared_time = process_time() - start
    start = process_time()
    local = [witness(r % n, s % n, length, j, n) % n == 0
             for (j, v), n in zip(positions, labels, strict=True)]
    local_time = process_time() - start + shared_time
    start = process_time()
    aggregate = fmpz(1)
    for j, v in positions:
        aggregate = aggregate*witness(r, s, length, j, modulus) % modulus
    selected = aggregate.gcd(modulus)
    aggregate_time = process_time() - start + shared_time

    reference = [bool(n.is_prime()) for n in labels]
    assert direct == local == reference
    assert selected == prod(n for n, prime in zip(labels, reference, strict=True) if prime)
    expected = [j for (j, v), prime in zip(positions, reference, strict=True) if prime]
    assert decode(selected, length, scale, labels) == expected
    repeated = sum((modulus//n).gcd(n) > 1 for n in labels)
    return (len(labels), sum(reference), repeated, direct_time, local_time, aggregate_time)


def check_proof():
    print("Size, labels, primes, shared-factor labels, direct, local, aggregate seconds")
    expected = [(27, 2, 4), (81, 7, 21), (243, 6, 148), (729, 13, 496)]
    for size, counts in enumerate(expected, start=1):
        samples = [proof_batch(size, m, exponent) for m in (1, 5, 35)
                   for exponent in (64, 96, 128)]
        totals = [sum(values) for values in zip(*samples)]
        assert tuple(totals[:3]) == counts
        print(size, *totals)
    # Test the decoder by itself on a deliberately dense product.
    length, positions = norm_positions(GENERATORS[:3])
    scale = fmpz(1) << 512
    planted = [2+(scale*length)**2 - (1+scale*j)**2 for j, v in positions]
    assert decode(prod(planted), length, scale, planted) == [j for j, v in positions]
    print("Planted addresses decoded", len(planted))


def direct_hits(q, targets, parts):
    """Use a bounded array to compare all pairs against the one or two address roots."""
    _, left, right = parts
    left_mod = np.array(left, dtype=np.int64) % q
    b, w = (np.array(right, dtype=np.int64) % q).T
    allowed = {j for j, v in targets}
    out = set()
    for start in range(0, len(left), 32):
        j, v = left_mod[start:start+32].T
        indices = (v[:, None]*b + j[:, None]*w) % q
        for a in allowed:
            rows, cols = np.nonzero(indices == a)
            for row, col in zip(rows.tolist(), cols.tolist(), strict=True):
                j0, v0 = left[start+row]
                b0, w0 = right[col]
                out.add(v0*b0 + j0*w0)
    return out


def target():
    start = process_time()
    left_length, left = norm_positions(GENERATORS[:7])
    right_length, right = norm_positions(GENERATORS[7:])
    length = left_length*right_length
    assert length == 570293769463013709294469083763
    parts = left_length, left, right
    count = len(left)*len(right)
    assert count == 3**15
    assert 6*count < 332_192_812
    assert 1_640_000*(length.bit_length()+2)+1 < 166_096_407-length.bit_length()
    m = fmpz.primorial_ui(BOUND)//6
    exponent = 166_096_409 - m.bit_length() - length.bit_length()
    assert exponent == 154_558_997 and m % 3
    assert 2*(m.bit_length()+length.bit_length()+1) < exponent
    assert 100_000_000*arb(10).log() < 332_192_812*arb(2).log()
    assert 332_192_818*arb(2).log() < 100_000_004*arb(10).log()
    trial = [q for q in range(BOUND+1, LIMIT+1, 2) if fmpz(q).is_prime()]
    residues = remainder_tree(trial, m).tolist()
    active = []
    for q, value in zip(trial, residues, strict=True):
        f = value*pow(2, exponent, q) % q
        targets = trial_roots(q, f, length)
        if targets:
            active.append((q, targets))
    setup_time = process_time() - start
    start = process_time()
    results = {q: matches(q, targets, parts) for q, targets in active}
    scan_time = process_time() - start
    start = process_time()
    excluded = set()
    for q, hit in results.items():
        if not hit:
            continue
        f = int(m % q)*pow(2, exponent, q) % q
        for j in hit:
            v2 = length**2-2*j**2
            assert v2 > 0 and isqrt(v2)**2 == v2 and j % 3 == 0
            assert ((1 - f*j)**2 + f*f*v2) % q == 0
            excluded.add(j)
    digest = sha256(b"".join(j.to_bytes(16, "little", signed=True)
                             for j in sorted(excluded))).hexdigest()
    assert (len(trial), len(active)) == (1877, 475)
    assert all(q % 4 == 1 for q in results)
    assert sum(map(len, results.values())) == len(excluded) == 3456
    assert digest == "69c15abb635da5d94e04e384521765ac24d24a50b9886d0bbfc899cee57b63df"
    verify_time = process_time() - start
    print("Trials, active, inert active", len(trial), len(active),
          sum(q % 4 == 3 for q, targets in active))
    print("Pairs, excluded, remaining", sum(map(len, results.values())),
          len(excluded), count-len(excluded))
    print("First factor and address", min((q, j) for q, hit in results.items() for j in hit))
    print("Exclusion SHA256", digest)
    print("Setup, scan, verify, seconds per exclusion", setup_time, scan_time,
          verify_time, (setup_time + scan_time + verify_time)/len(excluded))

    sample = active[:8]
    start = process_time()
    for q, targets in sample:
        assert results[q] == direct_hits(q, targets, parts)
    direct_time = process_time() - start
    start = process_time()
    for q, targets in sample:
        assert results[q] == matches(q, targets, parts)
    match_time = process_time() - start
    print("Eight full, eight matches, setup-inclusive ratio", direct_time, match_time,
          (setup_time+direct_time)/(setup_time+match_time))
    print("Dense residue decimal TB, squaring writes at 320 GB/s in years",
          count*332_192_812/8e12,
          count*332_192_812*(2*exponent-1)/8/320e9/31557600)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    started = process_time()
    check_trial()
    check_proof()
    target()
    print("CPU seconds", process_time()-started)
