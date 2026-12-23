"""Two endpoint powers for a grid of 1 + 4^j 3^p, with a paired sieve replay."""
from hashlib import sha256
from math import ceil, expm1, gcd, isqrt, log, log1p, log2, log10, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

P = 209_590_369
LAST = 209_667_649
WIDTH = 16_384
LIMIT = 4096
DIGEST = "3e6151ac2dc1b13b0f8c2b9892695870d6c7645d3417dcb80ddde62fa737142b"


def endpoints(first, last, width, modulus):
    """Common powers for any subset of a qualifying grid."""
    assert 4**width * 3**(last-first) < 3**first
    x = pow(5, 4**width * 3**(first-1), modulus)
    y = pow(x, 3**(last-first+1), modulus)
    return x, y


def detect(rows, width):
    """Evaluate the two powers modulo the entire product on small grids."""
    first = rows[0]
    entries = [(p, j, 1 + 4**j * 3**p) for p in rows for j in range(1, width+1)]
    modulus = prod(n for p, j, n in entries)
    x, y = endpoints(first, rows[-1], width, modulus)
    d = gcd(x-1, modulus)
    b = gcd(y-1, modulus)
    assert b % d == 0
    detected = b//d
    expected, code, hits = 1, 0, 0
    for p, j, n in entries:
        prime = bool(fmpz(n).is_prime())
        if p <= 13 and j <= 3:
            assert all(n % r for r in range(3, isqrt(n)+1, 2)) == prime
        if prime:
            expected *= n
            code += 3**(p-first) * 4**j
            hits += 1
            t = 2**j * 3**((p-1)//2)
            sign = 1 if t % 5 in (1, 3) else -1
            assert (2*pow(5, (n-1)//3, n)+1 - sign*3*t) % n == 0
        assert (detected % n == 0) == prime
    assert detected == expected
    assert (detected-1)//3**first % 3**first == code % 3**first
    return len(entries), hits, d != 1


def controls():
    results = [detect(range(p, p+6, 2), 3) for p in range(9, 22, 2)]
    results += [detect(range(p, p+16, 2), 8) for p in (27, 29, 37, 55)]
    print("Grids, labels, primes, nontrivial denominator", len(results),
          *(sum(x) for x in zip(*results)))


def prime_range(low, high):
    """Independent segmented sieve for the inclusive exponent interval."""
    live = np.ones(high-low+1, dtype=bool)
    for r in range(2, isqrt(high)+1):
        start = max(r*r, ((low+r-1)//r)*r)
        live[start-low::r] = False
    return (low + np.flatnonzero(live)).tolist()


def transferred(rows):
    """One discrete strike position at p=1 supplies every exponent row."""
    patterns = []
    for q in range(7, LIMIT+1, 6):
        if not fmpz(q).is_prime():
            continue
        value, strike = 1, None
        for h in range(1, q):
            value = 4*value % q
            if (1+3*value) % q == 0:
                strike = h
            if value == 1:
                break
        if strike is not None:
            periods = (WIDTH+h-1)//h
            repeated = ((1 << (h*periods))-1)//((1 << h)-1)
            patterns.append((h, strike, repeated))
    print("Transferred strike classes", len(patterns))
    result = bytearray()
    for p in rows:
        excluded = 0
        for h, strike, repeated in patterns:
            excluded |= repeated << ((strike*p-1) % h)
        keep = (~excluded) & ((1 << WIDTH)-1)
        result.extend(keep.to_bytes(WIDTH//8, "little"))
    return result


def check_direct(rows, packed):
    """Solve 4^j = -3^(-p) separately, including primes 2 mod 3."""
    tables = []
    divisors = prime_range(2, LIMIT)
    for q in divisors:
        if q <= 3:
            continue
        index = {}
        value = 4 % q
        while value not in index:
            index[value] = len(index)
            value = 4*value % q
        tables.append((q, index))
    counts = []
    for start in range(0, len(rows), 128):
        group = rows[start:start+128]
        valid = np.ones((len(group), WIDTH), dtype=bool)
        for q, index in tables:
            for i, p in enumerate(group):
                column = index.get((-pow(3, -p, q)) % q)
                if column is not None:
                    valid[i, column::len(index)] = False
        pos = start*WIDTH//8
        encoded = np.packbits(valid, bitorder="little").tobytes()
        assert encoded == packed[pos:pos+len(encoded)]
        counts.extend(valid.sum(axis=1).tolist())
    return divisors, counts


def check_uniqueness():
    """Bound the mixed sums using valuations, then test the remaining boxes."""
    a_max = WIDTH-1
    b_max = (LAST-P)//2
    assert a_max < 3**9 and b_max < 2**16

    # 4^a + 9^b = 4^c + 9^d, a>c, b<d. LTE forces b<=4, c<=9.
    modulus = 1_000_000_007 * 1_000_000_009
    four = [pow(4, i, modulus) for i in range(a_max+1)]
    nine = [pow(9, i, modulus) for i in range(b_max+1)]
    left = {(four[a]+nine[b]) % modulus: (a, b)
            for a in range(1, a_max+1) for b in range(1, 5)}
    assert len(left) == 4*a_max
    for c in range(1, 10):
        for d in range(1, b_max+1):
            hit = left.get((four[c]+nine[d]) % modulus)
            assert hit is None or hit == (c, d)

    # 4^a + 9^b = 1 + 4^c 9^d. Exclude 2^32 and 3^20 in the difference.
    residues = {pow(9, b, 2**32) for b in range(1, b_max+1)}
    assert all((1-4**a) % 2**32 not in residues for a in range(1, 10))
    residues = {pow(4, a, 3**20) for a in range(1, a_max+1)}
    assert all((1-9**b) % 3**20 not in residues for b in range(1, 5))
    aligned = {1+4**c*9**d: (c, d) for c in range(1, 16) for d in range(1, 10)}
    assert max(aligned) < min(4**30, 9**19)
    clashes = [(a, b, aligned[4**a+9**b])
               for a in range(1, 30) for b in range(1, 19) if 4**a+9**b in aligned]
    assert clashes == [(3, 2, (2, 1))]


def log_nine(n):
    low, high = 0, (LAST-P)//2 + 1
    while high-low > 1:
        middle = (low+high)//2
        if 9**middle <= n:
            low = middle
        else:
            high = middle
    return low


def decode(code, rows):
    """Under the promise of at most two hits, return the exact positions."""
    if not code:
        return []
    j = ((code & -code).bit_length()-1)//2
    low, high = 0, (LAST-P)//2 + 1
    while high-low > 1:
        middle = (low+high)//2
        if code % 9**middle == 0:
            low = middle
        else:
            high = middle
    p = P+2*low
    normalized = code//(4**j * 9**low)
    if normalized == 1:
        assert 1 <= j <= WIDTH and p in rows
        return [(p, j)]
    solutions = set()
    term = normalized-1
    a = ((term & -term).bit_length()-1)//2
    b = log_nine(term//4**a)
    if term == 4**a * 9**b and a+b and j+a <= WIDTH and p+2*b in rows:
        solutions.add(((p, j), (p+2*b, j+a)))
    # The larger of two summands is at least half the sum. Try each base.
    four = 4**((normalized.bit_length()-1)//2)
    nine = 9**log_nine(normalized)
    for u, v in ((four, normalized-four), (normalized-nine, nine)):
        if u <= 1 or v <= 1:
            continue
        a = (u.bit_length()-1)//2
        b = log_nine(v)
        if u == 4**a and v == 9**b and j+a <= WIDTH and p+2*b in rows:
            solutions.add(((p, j+a), (p+2*b, j)))
    assert j >= 1 and p in rows and len(solutions) == 1
    return list(solutions.pop())


def decoder_checks(rows):
    check_uniqueness()
    points = [(p, j) for p in rows[:5] for j in (1, 2, 4, 7)]
    cases = [[]] + [[x] for x in points]
    cases += [[x, y] for x in points for y in points if x < y]
    cases.append([(LAST, WIDTH)])
    cases += [[(P, 1), (LAST, WIDTH)], [(P, WIDTH), (LAST, 1)]]
    for hits in cases:
        code = sum(3**(p-P)*4**j for p, j in hits)
        assert decode(code, rows) == hits
    print("Decoder checks", len(cases))


def estimate(rows, counts, divisors):
    # Generic rough-integer model at the two endpoints brackets the whole grid.
    total = sum(counts)
    low = P*log2(3) + 2
    high = LAST*log2(3) + 2*WIDTH + 1
    survival = prod(1-1/q for q in divisors)
    for size in (low, high):
        probability = 1/(size*log(2)*survival)
        half = ceil(-log(2)/log1p(-probability))
        print("Endpoint odds, tests to half, seconds each",
              -expm1(total*log1p(-probability)), half, 31_536_000/half)
    storage = sum(int(p*log2(3))*count for p, count in zip(rows, counts))//8
    passes = int((P-1)*log2(3)) + 2*WIDTH
    print("Bytes and dense traffic model T4-years", storage,
          2*storage*passes/320e9/31_536_000)


def main():
    ctx.threads = 1
    start = process_time()
    controls()
    rows = prime_range(P, LAST)
    assert len(rows) == 4096 and rows[0] == P and rows[-1] == LAST
    assert all(fmpz(p).is_prime() for p in rows)
    assert LAST-P + 2*WIDTH + 24 < P
    assert 3**(LAST-P) * 4**WIDTH * len(rows)*WIDTH < 3**100_000
    print("Digits", int(P*log10(3)+log10(4))+1, int(LAST*log10(3)+WIDTH*log10(4))+1)
    packed = transferred(rows)
    print("Initial CPU seconds", process_time()-start)
    assert sha256(packed).hexdigest() == DIGEST
    divisors, counts = check_direct(rows, packed)
    assert sum(counts) == 15_240_251
    print("Remaining, first and last row counts, digest", sum(counts), counts[0], counts[-1], DIGEST)
    decoder_checks(rows)
    estimate(rows, counts, divisors)
    print("Total CPU seconds", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    main()
