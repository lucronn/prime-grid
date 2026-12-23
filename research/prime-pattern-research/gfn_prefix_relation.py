"""Rank and literal cross-ratio support for adjacent base-three powering states."""

from hashlib import sha256
from itertools import combinations, product
from math import comb, gcd, prod

from flint import fmpz
import gmpy2 as mp

from structure import primes_through


EDGES = list(combinations(range(4), 2))
POSITIONS = {edge: 2*i for i, edge in enumerate(EDGES)}
SIGNINGS = [(0, *s) for s in product((0, 1), repeat=3)]


def edge_signs(states, n, edges):
    word = 0
    for k, (i, j) in enumerate(edges):
        minus = mp.jacobi(states[j]-states[i], n)
        plus = mp.jacobi(states[j]+states[i], n)
        if not minus or not plus:
            return None
        word |= (int(minus < 0)+2*int(plus < 0)) << (2*k)
    return word


def laws(bits, positions):
    equations = []
    for i, j in combinations(range(len(bits)), 2):
        if bits[i] == bits[j]:
            mask = (3 << positions[i, j]) | (1 << positions[i+1, j+1])
            equations.append((mask, bits[i]))
    return equations


def insert(pivots, x):
    while x:
        bit = x.bit_length()-1
        if bit not in pivots:
            pivots[bit] = x
            return
        x ^= pivots[bit]


def cycle_rows(n, positions):
    pivots = {}
    for indices in combinations(range(n+1), 4):
        for signs in SIGNINGS:
            a, b, c, d, e, f = [1 << (positions[indices[i], indices[j]]+(signs[i]^signs[j]))
                                for i, j in EDGES]
            insert(pivots, b ^ e ^ c ^ d)
            insert(pivots, a ^ f ^ c ^ d)
    assert len(pivots) == n*(n+1)-n-2
    return pivots


def check_rank():
    p = 65537
    panels = rows = 0
    for n in range(1, 7):
        edges = list(combinations(range(n+1), 2))
        positions = {edge: 2*i for i, edge in enumerate(edges)}
        cycles = cycle_rows(n, positions) if n >= 3 else {}
        for bits in product((0, 1), repeat=n):
            equations = laws(bits, positions)
            rank = n*(n+1)-sum(comb(bits.count(b), 2) for b in (0, 1))
            if n >= 3:
                joint = cycles.copy()
                for mask, _ in equations:
                    insert(joint, mask)
                kernel = len(set(bits))+1+int(max(bits.count(0), bits.count(1)) <= 2)
                assert len(joint)-len(equations) == rank-kernel
            for parity in (0, 1):
                pivots = {}
                for e in range(2-parity, 258-parity, 2):
                    states = [pow(3, e, p)]
                    for b in bits:
                        states.append(states[-1]**2*(1+2*b) % p)
                    row = edge_signs(states, p, edges)
                    assert row is not None
                    assert all((row & mask).bit_count() % 2 == b for mask, b in equations)
                    insert(pivots, 1 | (row << 1))
                    rows += 1
                assert len(pivots) == 1+rank, (bits, parity, len(pivots), rank)
                panels += 1
    print("Rank panels and rows", panels, rows)


def project(row):
    word = 0
    for t, signs in enumerate(SIGNINGS):
        a, b, c, d, e, f = [(row >> (POSITIONS[i, j]+(signs[i]^signs[j]))) & 1
                             for i, j in EDGES]
        # Opposite pairs in lexicographic edge order are (a,f), (b,e), (c,d).
        word |= (b ^ e ^ c ^ d) << (2*t)
        word |= (a ^ f ^ c ^ d) << (2*t+1)
    return word


def literal(states, p):
    result = 0
    for t, signs in enumerate(SIGNINGS):
        a, b, c, d = [(-x if bit else x) for x, bit in zip(states, signs, strict=True)]
        ratio = (a-c)*(b-d)*mp.invert((a-d)*(b-c), p) % p
        for offset, x in enumerate((ratio, 1-ratio)):
            value = mp.powmod(x, (p-1)//2, p)
            assert value in (1, p-1)
            result |= int(value == p-1) << (2*t+offset)
    return result


def possible():
    table = [project(row) for row in range(4096)]
    patterns = {}
    rules = {}
    for code in range(8):
        bits = ((code >> 2) & 1, (code >> 1) & 1, code & 1)
        equations = laws(bits, POSITIONS)
        allowed = [row for row in range(4096)
                   if all((row & mask).bit_count() % 2 == bit for mask, bit in equations)]
        assert len(allowed) == 1 << (12-len(equations))
        rules[code] = set(allowed)
        patterns[code] = set(table[row] for row in allowed)
    print("Cross-ratio support by appended bits", [len(p) for p in patterns.values()])
    return table, patterns, rules


def panel(level, lo, hi, table, patterns, rules):
    pending = [set(patterns[i % 8]) for i in range(16)]
    expected = sum(map(len, pending))
    sieve = prod(q for q in primes_through(4095) if q % (2*level) == 1)
    prime_count = composite_count = windows = control_windows = 0
    zeros = [0, 0]
    evidence = sha256()
    for d in range(lo, hi, 2):
        if not d % 3 or mp.is_power(d):
            continue
        n = mp.mpz(16*d)**level+1
        prime = bool(mp.is_probab_prime(n))
        if not prime and composite_count == 16:
            continue
        if gcd(int(n), sieve) != 1:
            assert not prime
            continue
        if prime:
            assert fmpz(int(n)).is_prime()
            prime_count += 1
        else:
            assert mp.powmod(3, (n-1)//2, n) != n-1
            composite_count += 1
        radical = prod(int(p) for p, _ in fmpz(d).factor())
        h = d**level//radical
        length = h.bit_length()
        states = [mp.mpz(3)]
        for bit in bin(h)[3:]:
            states.append((states[-1]**2*(3 if bit == "1" else 1)) % n)
        for i in range(length-3):
            if 10*min(i+1, length-1-i) > 3*length:
                continue
            prefix = h >> (length-4-i)
            cell = prefix & 15
            if prime and prime_count > 1 and not pending[cell]:
                continue
            block = states[i:i+4]
            row = edge_signs(block, n, EDGES)
            if row is None:
                zeros[int(prime)] += 1
                continue
            assert row in rules[cell & 7]
            if not prime:
                control_windows += 1
                continue
            windows += 1
            value = table[row]
            if prime_count == 1:
                assert literal(block, n) == value
                assert all(x == mp.powmod(3, prefix >> (3-j), n) for j, x in enumerate(block))
            if value in pending[cell]:
                evidence.update(f"{level} {d} {i} {cell} {value}\n".encode("ascii"))
                pending[cell].remove(value)
        if not any(pending) and composite_count == 16:
            break
    missing = sum(map(len, pending))
    print("L, last d, prime and composite inputs, inspected windows, control windows, zeros [C,P]",
          level, d, prime_count, composite_count, windows, control_windows, zeros)
    print("Required, missing, evidence SHA256", expected, missing, evidence.hexdigest())
    assert composite_count == 16 and not missing, [len(bucket) for bucket in pending]


def run():
    if not __debug__:
        raise RuntimeError("enable all character and support checks")
    check_rank()
    data = possible()
    panel(4, 36001, 110001, *data)
    panel(8, 110001, 210001, *data)


if __name__ == "__main__":
    run()
