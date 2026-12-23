"""Transfer odd-modulus information and read an extra base-five digit of t."""
from collections import Counter
from itertools import chain, product
from math import isqrt
from time import process_time

import numpy as np
from flint import fmpz

from grid_parallel_sqjointmarks import (
    J, direct_marks, parity_indices, remove_cubes, small_primes,
)
from grid_parallel_sqphase import step, words

TOTAL = 2*3**27
R = 3**13


def certify(q, bits, period):
    """Act on every column at once using rows of the identity as bit strings."""
    points = [w for w in product(range(q), repeat=3)
              if (sum(x*x for x in w)-6) % q == 0]
    index = {w: j for j, w in enumerate(points)}
    scale = pow(3, -1, q)
    edges = []
    for w in points:
        edges.append([index[tuple(x*scale % q for x in step(w, i))] for i in range(3)])
    for branch in zip(*edges):
        assert sorted(branch) == list(range(len(points)))

    identity = [1 << i for i in range(len(points))]
    rows = identity
    proper = {period//int(p) for p, _ in fmpz(period).factor()}
    for k in range(1, period+1):
        rows = [rows[a] ^ rows[b] ^ rows[c] for a, b, c in edges]
        if k in proper:
            assert rows != identity
    assert rows == identity
    assert pow(3, period, q) == 1
    for j, source in ((J, 27), (J-1, 9)):
        assert pow(3, j, period << bits) == source
    assert isqrt(TOTAL)*2 < 2**bits
    print("Odd modulus, points, exact order, binary bits", q, len(points), period, bits)


def batches():
    """Enumerate the signed depth-13 tree in 27 batches of 59,049 triples."""
    for root in words(3):
        layer = np.array([root], dtype=np.int64)
        for _ in range(10):
            children = []
            for i in range(3):
                flipped = layer.copy()
                flipped[:, i] *= -1
                children.append(3*flipped-2*flipped.sum(axis=1, keepdims=True))
            layer = np.concatenate(children)
        yield layer


def lifted_points():
    """Cube the lower sphere, normalizing all three signs modulo three."""
    t, x, y = np.array(words(4), dtype=np.int64).T
    a = 3**9-2*t*t
    return np.column_stack((3**10*t-2*t**3, a*x, a*y))


def incidence_readout():
    """Select incidences divisible on both axes before taking parity."""
    all_t = []
    categories = [[] for _ in range(5)]
    lower = lifted_points()
    for layer in chain(batches(), [lower]):
        t, x, y = layer.T
        assert np.all(t*t+x*x+y*y == TOTAL)
        assert np.all(layer % 3 == 1)
        all_t.append(t.copy())
        both = (x % 5 == 0) & (y % 5 == 0)
        u = x[both] % 25 // 5
        v = y[both] % 25 // 5
        beta = (u*u+v*v) % 5
        for k in range(5):
            categories[k].append(t[both][beta == k])

    t = parity_indices(np.concatenate(all_t))
    primes = list(small_primes(65_536))
    fresh = remove_cubes(direct_marks(27, primes), direct_marks(9, primes))
    assert np.array_equal(t, np.sort(np.where(fresh % 3 == 1, fresh, -fresh)))
    n = TOTAL-t*t
    for k, parts in enumerate(categories):
        target = parity_indices(np.concatenate(parts))
        assert np.array_equal(target, t[n % 125 == 25*k])
    counts = np.bincount((n[n % 25 == 0]//25) % 5).tolist()
    assert len(t) == 157_282 and counts == [827, 4197, 4109, 4160, 4179]
    print("New marks, split by beta for multiples of 25", len(t), counts)
    return t


def lift_five(t):
    """Reconstruct t mod 125 or 625 from the transferred low residues."""
    target = 2*pow(3, pow(3, J, 500), 625) % 625
    assert target == 499 and TOTAL % 125 == 99
    original = t[(TOTAL-t*t) % 25 == 0]
    beta = ((TOTAL-original*original)//25) % 5
    # 2^25 * 3 * 25 preserves the binary address, signed convention and mod 25.
    modulus = 75 << 25
    offsets = np.array([pow(2*int(x), -1, 5) for x in original])
    assert modulus//25 % 5 == 1
    first = (original+modulus*offsets) % 125
    assert ((target-first*first) % 125 == 25*beta).all()
    assert np.all(first != original % 125)
    zero = first[beta == 0]
    roots = zero[:, None] + 125*np.arange(5)
    compatible = (target-roots*roots) % 625 == 0
    assert np.all(compatible.sum(axis=1) == 1)
    residues = first.copy()
    residues[beta == 0] = roots[compatible]
    print("Addresses changed, requiring 25 | s", len(first), len(zero))
    for a, expected in ((493, 18), (1357, 82), (3793, 318)):
        i, = np.flatnonzero(original == a)
        assert residues[i] == expected
        print("Source t, beta, new residue", a, int(beta[i]), int(residues[i]))


def predicted_sign(w, chi5):
    """Choose the root with 5 not dividing R+w and use reciprocity."""
    trace = w if (R+w) % 5 else -w
    value = -fmpz(R+trace).jacobi(5)
    if chi5 == -1:
        value *= -fmpz(2).jacobi(abs(2*R+trace))
    return value


def root_sign(root, modulus, chi5):
    """This character has the same value on both choices of the root."""
    argument = 1+root
    if chi5 == -1:
        argument *= 2+root
    return fmpz(argument).jacobi(modulus)


def signatures(t):
    """Check the predicted signs on the actual prime cores at exponent 27."""
    joint = Counter()
    split_signs = Counter()
    for w in t.tolist():
        n = TOTAL-w*w
        p = n
        if not fmpz(n).is_prime():
            p, = (int(q) for q, v in fmpz(n).factor() if v % 2)
        s = isqrt(n//p)
        assert fmpz(p).is_prime() and p*s*s == n and p % 24 == 5
        chi5 = fmpz(n).jacobi(5)
        chi7 = fmpz(n).jacobi(7)
        joint[chi5, chi7] += 1
        assert chi7 == fmpz(p).jacobi(7) != 0
        if chi5:
            assert chi5 == fmpz(p).jacobi(5)
        if s % 25:
            cofactor = n//25 if n % 5 == 0 else n
            chi = fmpz(cofactor).jacobi(5)
            assert chi == fmpz(p).jacobi(5)
            root = w*pow(R, -1, p) % p
            assert root**2 % p == 6
            sign = predicted_sign(w, chi)
            assert root_sign(root, p, chi) == root_sign(-root, p, chi) == sign
            split_signs[s % 5 == 0, chi, sign] += 1
    print("Joint signs at 5 and 7", dict(sorted(joint.items())))
    print("5 divides s, (p/5), extra sign", dict(sorted(split_signs.items())))
    assert sum(split_signs.values()) == 156_455
    assert split_signs[False, 1, 1] == 46_793 and split_signs[True, 1, -1] == 8376
    choices = [r for r in range(5, 840, 24)
               if fmpz(r).jacobi(5) == -1 and fmpz(r).jacobi(7) == 1]
    assert 1 in t and fmpz(TOTAL-1).jacobi(5) == -1 and fmpz(TOTAL-1).jacobi(7) == 1
    print("Possible prime residues at the first mod-35 address", choices)
    assert predicted_sign(1, -1) == 1
    for prime, sign in ((TOTAL-1, 1), (15_173, -1)):
        assert prime % 840 == 53 and fmpz(prime).is_prime()
        assert pow(6, (prime-1)//4, prime) == prime-1
        assert root_sign(int(fmpz(6).sqrtmod(prime)), prime, -1) == sign
    for prime, sign in ((610_047_725_141, -1), (18_341, 1)):
        assert prime % 840 == 701 and fmpz(prime).is_prime()
        assert pow(6, (prime-1)//4, prime) == 1
        root = int(fmpz(6).sqrtmod(prime))
        assert fmpz(1+root).jacobi(prime) == sign


def prime_filter():
    """Try the sign as a Jacobi test on the original and divided labels."""
    counts = Counter()
    for w in range(1, isqrt(TOTAL)+1, 2):
        n = TOTAL-w*w
        if w % 3 == 0 or n % 125 == 0:
            continue
        divided = n % 5 == 0
        if divided:
            if n % 25:
                continue
            n //= 25
        chi = fmpz(n).jacobi(5)
        root = w*pow(R, -1, n) % n
        assert root_sign(root, n, chi) == predicted_sign(w, chi)
        counts[divided, chi, bool(fmpz(n).is_prime())] += 1
    assert counts[False, 1, True] == 45_676 and counts[False, 1, False] == 214_676
    print("Divided, sign at 5, prime status of passing labels", dict(sorted(counts.items())))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    certify(35, 24, 336)
    certify(25, 25, 2040)
    signed = incidence_readout()
    lift_five(signed)
    signatures(signed)
    prime_filter()
    print("Python CPU seconds", process_time()-start)
