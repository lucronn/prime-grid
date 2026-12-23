"""Independent support and fixed-ratio certificates for the midpoint tree panels."""

from hashlib import sha256
from itertools import combinations
from math import gcd
from time import process_time

import gmpy2 as g
from flint import fmpz


FEATURES = range(48)
LAWS = {(i, i+1, 24+4*j+axis)
        for axis in range(2) for j in range(3) for i in [12*axis+2*j]}


def signs(m, n):
    z = g.powmod(3, m//2, n)
    values = [g.jacobi(w+c*u*3**j, n)
              for w in (z, z*z % n) for u in (1, m) for j in range(6) for c in (-1, 1)]
    if not all(values):
        return None
    assert all(values[i]*values[j] == values[k] for i, j, k in LAWS)
    return sum((v < 0) << i for i, v in enumerate(values))


def columns(rows):
    return [sum(((row >> bit) & 1) << j for j, row in enumerate(rows)) for bit in FEATURES]


def augmented_rank(rows):
    basis = {}
    for row in rows:
        value = row | (1 << 48)
        while value:
            bit = value.bit_length()-1
            if bit not in basis:
                basis[bit] = value
                break
            value ^= basis[bit]
    return len(basis)


def coverage(rows):
    full = (1 << len(rows))-1
    bits = columns(rows)
    minimum, maximum, total = len(rows), 0, 0
    for i, j, k in combinations(FEATURES, 3):
        a, b, c = bits[i], bits[j], bits[k]
        pairs = (a & b, a & ~b, b & ~a, full ^ (a | b))
        cells = [(pair & sign).bit_count() for pair in pairs for sign in (c, ~c)]
        if (i, j, k) in LAWS:
            assert cells.count(0) == 4
            cells = [x for x in cells if x]
        minimum = min(minimum, *cells)
        maximum = max(maximum, *cells)
        total += len(cells)
    assert minimum > 0 and total == 138344 and augmented_rank(rows) == 43
    return total, minimum, maximum


def shift_one():
    for e, low, high in ((4, 320001, 370001), (8, 370001, 490001)):
        data = {1: [], 2: []}
        for d in range(low, high, 2):
            b = 2*d
            if d % 3 == 0 or len(data[b % 3]) >= 160 or g.is_power(d):
                continue
            m = g.mpz(b)**(e//2)
            n = m*m+1
            if not g.is_probab_prime(n):
                continue
            assert fmpz(int(n)).is_prime()
            row = signs(m, n)
            assert row is not None
            data[b % 3].append((d, row))
            if all(len(rows) == 160 for rows in data.values()):
                break
        for group, rows in data.items():
            assert len(rows) == 160
            digest = sha256(''.join(f'{d} {r}\n' for d, r in rows).encode()).hexdigest()
            print("Shift 1", e, group, rows[-1][0], coverage([r for _, r in rows]), digest)


def sieve(low, high):
    """Mark d by all 16 roots of (16d)^16 = -1 for each possible small divisor."""
    marked = bytearray(high-low)
    primes = 0
    for q in range(33, 65536, 32):
        if not fmpz(q).is_prime():
            continue
        primes += 1
        a = 2
        while pow(a, (q-1)//2, q) == 1:
            a += 1
        root = pow(a, (q-1)//32, q)
        assert pow(root, 16, q) == q-1
        step = root*root % q
        residue = root*pow(16, -1, q) % q
        for _ in range(16):
            offset = (residue-low) % q
            for location in range(offset, high-low, q):
                marked[location] = 1
            residue = residue*step % q
    assert primes == 411
    return marked


def prove(b, m, n):
    """Base-two Fermat failures or one witness giving order > M at every divisor."""
    if g.powmod(2, n-1, n) != 1:
        return False
    parts = [(int(q), int(q)**(16*r)) for q, r in fmpz(b).factor()]
    for witness in range(3, 33):
        if g.powmod(witness, n-1, n) != 1:
            return False
        forced = 1
        for q, part in parts:
            if gcd(g.powmod(witness, (n-1)//q, n)-1, n) == 1:
                forced *= part
                if forced > m:
                    return True
    raise AssertionError(("unresolved", b))


def shift_four():
    low, high = 260001, 320001
    marked = sieve(low, high)
    data = {1: [], 2: []}
    zero_hits = zeros = 0
    digest = sha256()
    for d in range(low, high, 2):
        if marked[d-low] or d % 3 == 0 or g.is_power(d):
            continue
        b = 16*d
        m = g.mpz(b)**8
        n = m*m+1
        prime = int(prove(b, m, n))
        row = signs(m, n)
        digest.update(f"{d} {prime} {row}\n".encode("ascii"))
        if row is None:
            zeros += 1
            zero_hits += prime
        else:
            data[b % 3].append((row, prime))
    assert sum(map(len, data.values()))+zeros == 7389
    assert sum(p for rows in data.values() for _, p in rows)+zero_hits == 615
    print("Shift 4, E=16, zeros and prime zeros", zeros, zero_hits, digest.hexdigest())
    return data, zero_hits, zeros


def add(left, right):
    return tuple(a+b for a, b in zip(left, right, strict=True))


def last_question(mask, labels, bits, reward, tax):
    """Only four choices remain per literal. Skip both, keep both, or keep one."""
    positives = mask & labels
    p, n = positives.bit_count(), mask.bit_count()
    total = reward*p-tax*n
    best = max((0, 0, 0), (total, p, n))
    for bit in bits:
        hits, count = (positives & bit).bit_count(), (mask & bit).bit_count()
        gain = reward*hits-tax*count
        best = max(best, (gain, hits, count), (total-gain, p-hits, n-count))
    return best


def stratum(rows, reward, tax):
    labels = sum(prime << i for i, (_, prime) in enumerate(rows))
    bits = columns([r for r, _ in rows])
    full = (1 << len(rows))-1
    # One unordered pair supplies all four possible first-answer subtrees.
    best = [[(0, 0, 0), (0, 0, 0)] for _ in FEATURES]
    for i, j in combinations(FEATURES, 2):
        a, b = bits[i], bits[j]
        masks = (a & b, a & ~b, b & ~a, full ^ (a | b))
        both, left, right, neither = [last_question(m, labels, bits, reward, tax) for m in masks]
        best[i][0] = max(best[i][0], add(both, left))
        best[i][1] = max(best[i][1], add(right, neither))
        best[j][0] = max(best[j][0], add(both, right))
        best[j][1] = max(best[j][1], add(left, neither))
    return max(add(yes, no) for yes, no in best)


def run():
    start = process_time()
    shift_one()
    print("Shift 1 CPU", process_time()-start)
    data, zero_hits, zeros = shift_four()
    print("Cumulative CPU after generation", process_time()-start)
    for c, d, hits, count in ((49999, 65100, 523, 5186), (50000, 50000, 583, 6508)):
        # Compare every tree to hits/(c*N+d*count) by cross multiplication.
        reward, tax = c*7389+d*count, d*hits
        result = (reward*zero_hits-tax*zeros, zero_hits, zeros)
        for rows in data.values():
            result = add(result, stratum(rows, reward, tax))
        assert result == (hits*c*7389, hits, count), result
        print("C,D, maximum, hits, count", c, d, result, "CPU", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable proof and optimizer checks")
    run()
