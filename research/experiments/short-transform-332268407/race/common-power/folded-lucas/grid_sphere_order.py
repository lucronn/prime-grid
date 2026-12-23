"""Class-order restriction and exact parity exclusions on the two sphere probes."""
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_strip_holdout import small_primes
from grid_translate_family import B, R, E, J, COUNTS, LIMIT, lifts, screen
from grid_translate_family import progressions as root_progressions
from proth_eta_onepole import class_number

DEGREE = E-2
MASK_SHA256 = "deac43991fed79718f94ce89260646f5fd9eea6f92e0e9d6e81499d9b6e07d4a"
MIRRORS = Path(__file__).with_name("grid_sphere_mirror.tsv")


def trace(n, q, modulus):
    """Trace of an nth power with initial trace 1 and norm q, reduced throughout."""
    left, right, norm = 2, 1, 1
    for bit in bin(n)[2:]:
        middle = (left*right-norm) % modulus
        if bit == "0":
            left, right = (left*left-2*norm) % modulus, middle
            norm = norm*norm % modulus
        else:
            left, right = middle, (right*right-2*q*norm) % modulus
            norm = norm*norm*q % modulus
    return left


def divisor_sum(limit):
    """Number of ordered pairs of positive integers with product at most limit."""
    mid = isqrt(limit)
    return 2*sum(limit//k for k in range(1, mid+1))-mid*mid


def form_bound(x):
    """Sum of 2^omega(a) over a <= x coprime to three, via Möbius inversion."""
    total = 0
    for d in range(1, isqrt(x)+1):
        if d % 3:
            n = x//(d*d)
            total += int(fmpz(d).moebius_mu()) * (
                divisor_sum(n)-2*divisor_sum(n//3)+divisor_sum(n//9))
    return total


def independently_count(x):
    """Accumulate squarefree divisors with the same floor quotient in small blocks."""
    squares = [q*q for q in small_primes(isqrt(x)) if q != 3]
    block = 1 << 20
    total = 0
    for start in range(1, x+1, block):
        stop = min(x+1, start+block)
        valid = np.ones(stop-start, np.uint8)
        valid[(-start) % 3::3] = 0
        for q2 in squares:
            if q2 >= stop:
                break
            valid[(-start) % q2::q2] = 0
        # Only floor quotients change at the following break points.
        cuts = [start]
        while cuts[-1] < stop:
            cuts.append(min(stop, 1+x//(x//cuts[-1])))
        idx = np.array(cuts[:-1], np.int64)
        counts = np.add.reduceat(valid, idx-start, dtype=np.int64)
        terms = x//idx
        total += int(np.sum((terms-terms//3)*counts))
    return total


def large_bound():
    assert DEGREE == 11*2389*12641
    assert all(fmpz(t).is_prime() for t in (11, 2389, 12641))
    assert DEGREE//11 < R
    assert trace(DEGREE, 2, 8) == 3
    x = isqrt((1 << 53)//3)
    upper = form_bound(x)
    assert upper == independently_count(x) == 332_066_199 < DEGREE
    print("Order, form bound, difference", DEGREE, upper, DEGREE-upper)


def progressions(a):
    """Independent roots on 1 + 2^R (a+12i), using square roots of 2^E."""
    for p in small_primes(LIMIT):
        if p % 8 not in (1, 7):
            continue
        target = pow(2, E, p)
        root = int(fmpz(target).sqrtmod(p))
        scale = pow(2, R, p)
        for z in (root, p-root):
            index = (z-1-scale*a)*pow(12*scale, -1, p) % p
            yield p, index


def layer_flags(a):
    """0 = trial survivor, 1 = nonunit square small part, 2 = forced zero."""
    start = -((J+a)//12)
    count = (J-a)//12-start+1
    assert -J <= a+12*start < -J+12 and J-12 < a+12*(start+count-1) <= J
    bad = np.zeros(count, np.uint8)
    square = np.zeros(count, np.uint8)
    for p, index in progressions(a):
        pos = (index-start) % p
        row = bad[pos::p]
        # Compute the valuation parity at this root without changing flags
        # that earlier primes set. Higher powers strike nested progressions.
        odd = np.ones(len(row), np.uint8)
        step = p
        while True:
            modulus = p*step
            scale = pow(2, R, modulus)
            z = 1+scale*(a+12*index)
            error = (z*z-pow(2, E, modulus)) % modulus
            assert error % step == 0
            index += step*((-error//step)*pow(24*scale*z, -1, p) % p)
            at = (index-start) % modulus
            if at >= count:
                break
            assert (at-pos) % p == 0
            odd[(at-pos)//p::step] ^= 1
            if step == p:
                square[at::modulus] = 1
            step = modulus
        row |= odd
    square[bad != 0] = 2
    return a+12*start, square


def mark_mirrors(first, flags):
    """Add the saved factors to a fresh layer, checking every affected position."""
    for line in MIRRORS.read_text(encoding="ascii").splitlines():
        q, j, status = map(int, line.split())
        i, offset = divmod(j-first, 12)
        if offset:
            continue
        assert 0 <= i < len(flags) and flags[i] == status < 2
        assert LIMIT < q < 1 << 53 and fmpz(q).is_prime()
        scale = pow(2, R, q*q)
        value = (((2 << (2*B))-j*j)*scale-2*j)*scale-1
        assert value % q == 0 and value % (q*q)
        # A separate local certificate: a parity hit would make q*n a square.
        if q % 24 == 7:
            assert any(pow(q*value_at(j, p), (p-1)//2, p) == p-1
                       for p in (5, 7, 11, 13, 17, 19, 23))
        flags[i] = 2


def value_at(j, p):
    return (pow(2, E, p)-(1+j*pow(2, R, p))**2) % p


def census():
    totals = np.zeros((2, 3), np.int64)
    final = np.zeros_like(totals)
    fingerprint = sha256()
    updated = sha256()
    layers = list(lifts(R, B))
    for a in sorted(COUNTS):
        first, flags = layer_flags(a)
        counts = np.bincount(flags, minlength=3)
        assert tuple(counts) == COUNTS[a]
        assert first % 12 == a
        # Compare every position with the independent lift of sqrt(2).
        events = list(root_progressions(layers, first))
        chunk = 1 << 22
        for start in range(0, len(flags), chunk):
            block = flags[start:start+chunk]
            reference = screen(start, len(block), events)
            assert np.array_equal(block, np.frombuffer(reference, np.uint8))
        totals[(a % 4)//2] += counts
        fingerprint.update(np.packbits(flags != 2, bitorder="little"))
        mark_mirrors(first, flags)
        final[(a % 4)//2] += np.bincount(flags, minlength=3)
        updated.update(np.packbits(flags != 2, bitorder="little"))
        del flags
    print("Roots 1 and 3, [clean, square, forced zero]", totals.tolist())
    print("Unresolved mask SHA-256", fingerprint.hexdigest())
    assert fingerprint.hexdigest() == MASK_SHA256
    assert tuple(totals.sum(axis=0)) == (23684705, 1656664, 101200319)
    print("After mirror factors", final.tolist())
    print("Final mask SHA-256", updated.hexdigest())
    assert updated.hexdigest() == "4b52714278057a2c3c62b3827a64121915dcbba4f4c1337e75c22fd538a063de"
    assert tuple(final.sum(axis=0)) == (23684516, 1656649, 101200523)


def scaled():
    """Compute the actual class numbers and smallest norm exponents on small inputs."""
    tests = powers = 0
    for b in range(1, 6):
        for r in range(2*b+2, 18-b):
            checked, nonunit = scaled_case(r, b)
            tests += checked
            powers += nonunit
    assert powers and tests
    print("Small prime times square cases, nonunit squares", tests, powers)


def scaled_case(r, b):
    tests = powers = 0
    e = 2*r+2*b+1
    period = e-2
    roots = {}
    for d in range(1, period, 2):
        if period % d:
            continue
        norm = 1 << (d+2)
        for x in range(1, isqrt(norm)+1, 2):
            factors = fmpz(norm-x*x).factor()
            p = prod(int(q) for q, k in factors if k % 2)
            if fmpz(p).is_prime():
                roots.setdefault(p, d)
    limit = isqrt(2 << (2*b))
    for j in range(-limit, limit+1):
        z = 1+j*(1 << r)
        if j % 2 == 0 or z % 3 == 0:
            continue
        n = (1 << e)-z*z
        factors = fmpz(n).factor()
        p = prod(int(q) for q, k in factors if k % 2)
        if not fmpz(p).is_prime():
            continue
        assert p % 24 == 7 and p not in roots
        order = class_number(p)
        bound = form_bound(isqrt(p//3))
        assert order % period == 0 and order <= bound
        tests += 1
        powers += p < n
    return tests, powers


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    scaled()
    large_bound()
    census()
    print("CPU seconds", round(process_time()-start, 3))
