"""Exact integral rotations on the second closed strip by a two-list norm match."""
from hashlib import sha256
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from grid_parallel_sqactual import rotate, rotation
from grid_parallel_sqjointclosed import (
    COEFFICIENTS, D, EXPONENT, PIVOTS, SCREEN, make_scale, norm_positions,
)
from grid_parallel_sqtheta import product
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree

LIMIT = 5_000_000


def split_positions(generators):
    split = len(generators)//2
    left_length, left = norm_positions(generators[:split])
    right_length, right = norm_positions(generators[split:])
    length, positions = norm_positions(generators)
    # The product's real part can be negative. Conjugation supplies the
    # opposite imaginary part with the same real sign, hence the same set.
    joined = sorted((v*b + j*w, abs(v*w - 2*j*b))
                    for j, v in left for b, w in right)
    assert length == left_length*right_length and joined == positions
    return length, positions, (left_length, left, right)


def roots(q, f, length):
    """The two possible j and both signs of the real component v."""
    if not f:
        return set()
    total = (2 + (f*(length % q))**2) % q
    if fmpz(total).jacobi(q) < 0:
        return set()
    root = int(fmpz(total).sqrtmod(q))
    i = int(fmpz(q - 1).sqrtmod(q))
    inverse = pow(f, -1, q)
    targets = set()
    for t in (root, -root):
        j = (t - 1)*inverse % q
        v = i*(inverse - j) % q
        targets.update(((j, v), (j, -v % q)))
    return targets


def matches(q, targets, parts):
    """Recover all integer addresses, keeping repeated right-hand residues."""
    left_length, left, right = parts
    inverse = pow(left_length, -2, q)
    table = {}
    for b, w in right:
        table.setdefault((b % q, w % q), []).append((b, w))
    out = set()
    for j, v in left:
        x = (v % q)*inverse % q
        y = (j % q)*inverse % q
        for a, u in targets:
            key = ((a*x - u*y) % q, (u*x + 2*a*y) % q)
            for b, w in table.get(key, ()):
                out.add(v*b + j*w)
    return out


def small_rotations():
    labels = circles = aligned = pairs = 0
    for p, a, b in ((127, 3, 1), (211, 3, 2), (223, 1, 3)):
        length, positions = norm_positions([(a, b)])
        scale = 4*p
        assert fmpz(p).is_prime() and p % 12 == 7 and 8*length < p
        total = 2 + (scale*length)**2
        for j, v in positions:
            n = total - (1 + scale*j)**2
            reps = set()
            for x in range(1, isqrt(n) + 1, 2):
                y = isqrt(n - x*x)
                if y*y == n - x*x:
                    reps.add((x, y))
            good = {(x, y) for x, y in reps if (total - x*x) % p in (1, p - 1)}
            assert good == {(abs(1 - scale*j), scale*v)}
            labels += 1
            circles += len(reps)
            aligned += len(good)
            for prime, exponent in fmpz(n).factor():
                q = int(prime)
                if exponent != 1 or isqrt(n//q)**2 == n//q:
                    continue
                partners = {}
                for x, y in reps:
                    partner = tuple(map(abs, rotate(x, y, rotation(q, 1, x, y))))
                    assert partner in reps and partner != (x, y)
                    partners[x, y] = partner
                assert all(partners[pair] == key for key, pair in partners.items())
                pairs += len(partners)//2
    assert (labels, circles, aligned, pairs) == (9, 36, 9, 58)
    print("Small labels, representations, aligned, toggled pairs", labels, circles, aligned, pairs)


def small_matches():
    length, positions, parts = split_positions([(3, 1), (3, 2), (1, 3), (3, 4)])
    cases = hits = multiple = 0
    for q in small_primes(149):
        if q % 4 != 1 or length % q == 0:
            continue
        for scale in range(q):
            targets = roots(q, scale, length)
            predicted = matches(q, targets, parts)
            actual = {j for j, v in positions if ((1 - scale*j)**2 + (scale*v)**2) % q == 0}
            assert predicted == actual
            cases += 1
            hits += len(actual)
            multiple += len(actual) > 1
    assert (cases, hits, multiple) == (1066, 2134, 480)
    print("Small residue cases, hits, multiple-address cases", cases, hits, multiple)


def target():
    length, positions, parts = split_positions([(a, D) for a in COEFFICIENTS])
    width = 166_096_409 - EXPONENT - length.bit_length()
    vertical = product([fmpz(v) for j, v in positions if j >= 0])
    base = 4*(fmpz.primorial_ui(SCREEN)//3)*vertical
    u = make_scale(base, length, width, False)
    digest = sha256(int(u).to_bytes((u.bit_length() + 7)//8, "big"))
    assert digest.hexdigest() == "a530d8bdb1b5dcf53da7bac132ebccc8c0b4b6058350112b3c4413d8f960eda7"
    assert EXPONENT % 2 and 2*(width + 1 + length.bit_length()) < EXPONENT - 1

    start = process_time()
    trial = [q for q in small_primes(LIMIT) if q > PIVOTS[-1] and q % 4 == 1]
    residues = remainder_tree(trial, u).tolist()
    active = []
    for q, value in zip(trial, residues, strict=True):
        f = (pow(2, EXPONENT, q) - 1)*value % q
        targets = roots(q, f, length)
        if targets:
            active.append((q, targets))
    input_time = process_time() - start
    start = process_time()
    found = {q: matches(q, targets, parts) for q, targets in active}
    match_time = process_time() - start

    lookup = {j: (k, v) for k, (j, v) in enumerate(positions)}
    sieve = bytearray([1])*len(positions)
    witnesses = []
    auxiliary = [r for r in small_primes(997) if r > 3]
    for q, addresses in found.items():
        if not addresses:
            continue
        q2 = q*q
        scale = (pow(2, EXPONENT, q2) - 1)*int(u % q2) % q2
        for j in addresses:
            index, v = lookup[j]
            x, y = (1 - scale*j) % q2, scale*v % q2
            n = (x*x + y*y) % q2
            assert n and n % q == 0
            move = rotation(q, 1, x, y)
            assert move[0] == q and abs(move[1]) < q
            rotate(x, y, move)
            r = next(r for r in auxiliary if pow(q, (r-1)//2, r) == r - 1)
            assert u % r == 0
            witnesses.append((q, index, r, *move[1:]))
            sieve[index] = 0

    sample = active[:48]
    start = process_time()
    for q, targets in sample:
        wanted = {j for j, v in targets}
        assert {j for j, v in positions if j % q in wanted} == found[q]
    direct_time = process_time() - start
    start = process_time()
    for q, targets in sample:
        assert matches(q, targets, parts) == found[q]
    sample_time = process_time() - start
    digest = sha256(sieve).hexdigest()
    assert digest == "bc7f03e838ccc7db91838a9515b06c6345650ec6339c25fa53df0aad0c133f77"
    assert (len(trial), len(active), len(witnesses), sieve.count(1)) == (32689, 16397, 291, 19394)
    assert sum(bool(js) for js in found.values()) == 291
    assert max(row[2] for row in witnesses) == 31
    assert min(witnesses) == (4001117, 6032, 5, -415275, 3979508)
    print("Trial primes, active, witnesses, remaining", len(trial), len(active),
          len(witnesses), sieve.count(1))
    print("Pivots with hits, labels hit", sum(bool(js) for js in found.values()), sieve.count(0))
    print("Through 4,200,000", len({row[1] for row in witnesses if row[0] <= 4_200_000}))
    print("Input seconds, full match, 48 direct, 48 match", input_time, match_time,
          direct_time, sample_time)
    print("First pivots q, index, nonsquare witness, c, d", sorted(witnesses)[:4])
    print("Largest auxiliary prime, survivor SHA256", max(row[2] for row in witnesses), digest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    small_rotations()
    small_matches()
    target()
    print("CPU seconds", process_time() - start)
