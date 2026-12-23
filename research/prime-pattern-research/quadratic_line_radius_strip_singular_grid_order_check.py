"""Independent integer checks for paired trace rows.

Before replay predict 8,536 and 8,538 forced pairs, with 2 and 1
overlapping classes at depths 29 and 30. Compare powers after a
common permutation, avoiding the inverse normalization. Use a
square-removal test on the two seeds, with exact trial primality.
Independently sum the reduced-form bound by least prime factors,
expecting 332,066,199 at 53 bits. Check every small trace class
through depth eight using the integer trace polynomial. Check the
sharp extra-bit obstruction at all odd seed heights through 31.
Reject on any discrepancy. No project imports or large powers.
"""

from math import comb, gcd, isqrt, prod


LIMIT = isqrt((1 << 33) - 1)
L = 332_192_807


def sieve(limit):
    table = bytearray([1])*(limit+1)
    table[:2] = b"\0\0"
    for p in range(2, isqrt(limit)+1):
        if table[p]:
            table[p*p::p] = bytes((limit-p*p)//p+1)
    return table


PRIME = sieve(LIMIT)
PRIMES = [p for p, flag in enumerate(PRIME) if flag]
# Every odd divisor prime of a seed value sees two as a quadratic residue.
SPLIT = [p for p in PRIMES if p % 8 in (1, 7)]
SMALL = prod(p for p in SPLIT if p <= 2048)
BLOCKS = [prod(p for p in SPLIT if a < p <= b)
          for a, b in ((2048, 8192), (8192, 32768), (32768, LIMIT))]


def marked_prime(n):
    """Return the exceptional prime or zero for n=2^(odd)-w²."""
    assert n % 24 == 7 and n < 2048**3
    square = 1
    while True:
        small = gcd(n, SMALL)
        shared = gcd(n//small, small)
        if shared == 1:
            break
        square *= shared
        n //= shared*shared
    if small > 1:
        # No small repeated prime remains. Any leftover square
        # must use primes >2048, leaving a single small prime.
        if small > 2048 or not PRIME[small] or isqrt(n//small)**2 != n//small:
            return 0
        parity = 0
        while square % small == 0:
            square //= small
            parity ^= 1
        return 0 if parity else small
    # At most two prime factors remain and the removed part is coprime.
    if n <= LIMIT:
        return n if PRIME[n] else 0
    return n if all(gcd(n, block) == 1 for block in BLOCKS) else 0


def seed(d):
    center = 1 << (d+2)
    marks = {}
    for w in range(1, isqrt(center)+1, 2):
        if w % 3:
            n = center-w*w
            p = marked_prime(n)
            if p:
                assert p not in marks
                marks[p] = w
    print("Height, marked seeds, actual primes", d, len(marks),
          sum(p == center-w*w for p, w in marks.items()))
    return marks


def trace_polynomial(d, k):
    # The coefficient for W^(k-2j) in the kth power sum.
    return [(k-2*j, (-1)**j * (k*comb(k-j, j)//(k-j)) << (d*j))
            for j in range(k//2+1)]


def trace_checks():
    entries = lifts = 0
    for d in range(1, 32, 2):
        for k in range(3, 18, 2):
            poly = trace_polynomial(d, k)
            for s in range(4, 9):
                residues = {}
                modulus = 1 << s
                for w in range(1, modulus, 2):
                    result = sum(a*w**e for e, a in poly)**2 % modulus
                    key = w*w % modulus
                    assert residues.setdefault(key, result) == result
                    entries += 1
                assert set(residues.values()) == set(residues)
            if d >= 3:
                # Squaring the trace kills every term beyond j=1 at this modulus.
                modulus = 1 << (d+2)
                for w in range(1, isqrt(modulus)+1, 2):
                    if w % 3:
                        square = pow(w, 2*k, modulus)
                        assert (square - (1 << (d+1))) % modulus != 1
                        lifts += 1
    print("Odd-residue transports and deepest proper-lift exclusions", entries, lifts)


def pair_checks():
    first, second = seed(29), seed(31)
    assert set(first) & set(second) == {7}
    for s, multiple, overlap, count in ((29, 1, 2, 8536), (30, 2, 1, 8538)):
        modulus = 1 << s
        # Raise both normalized sets by 29·31, then omit the common q power.
        left = {pow(w, 62, modulus): w for w in first.values()}
        right = {pow(w, 58, modulus): w for w in second.values()}
        assert len(left) == len(first) and len(right) == len(second)
        common = [(left[v], right[v]) for v in sorted(left.keys() & right.keys())]
        forced = left.keys() ^ right.keys()
        assert len(common) == overlap and len(forced) == count and 1 in forced
        print("Depth, overlapping trace pairs, forced", s, common, len(forced))
        qs = []
        q = (multiple*L+4096)//29
        while len(qs) < 3:
            q += 1
            if q % 24 != 7 and all(q % p for p in PRIMES if p*p <= q):
                qs.append(q)
        print("Eligible primes", qs)
        for m in (29, 31):
            smallest, largest = m*qs[0], m*qs[-1]
            assert 2*smallest-largest+2 > multiple*L
            a = (largest+8)//3
            assert a > qs[-1]+2 and 3*a-3 > largest+2
            for depth, height in ((s, smallest), (s-4, qs[0])):
                h = 1 << (depth-4)
                loss = (2*(2*h-1)+3).bit_length()-3
                degree = 2*h-1
                cost = 3*degree + sum(degree >> i for i in range(1, depth)) + loss
                assert 3*(height-1) > 2*cost + 3*(depth-4)


def order_cap(bound):
    """Count products by first prime and exact multiplicity, with no factor 3."""
    root = isqrt(bound)
    quotients = [bound//i for i in range(1, root+1)]
    quotients.extend(range(quotients[-1]-1, 0, -1))
    pi = {v: v-1 for v in quotients}
    for p in PRIMES:
        if p > root:
            break
        for v in quotients:
            if v < p*p:
                break
            pi[v] -= pi[v//p]-pi[p-1]
    for v in quotients:
        pi[v] -= int(v >= 3)
    primes = [p for p in PRIMES if p <= root and p != 3]

    def nonunits(x, start):
        # Primes alone contribute two apiece. For a least prime p,
        # count p^(j+1) and p^j times every nontrivial larger-prime tail.
        total = 2*(pi[x]-start)
        for i in range(start, len(primes)):
            p = primes[i]
            if p*p > x:
                break
            rest = x//p
            while rest >= p:
                total += 2*(1+nonunits(rest, i+1))
                rest //= p
        return total

    return 1+nonunits(bound, 0)


def counts():
    total = 0
    for n in range(1, 301):
        if n % 3:
            total += sum(n % d == 0 and gcd(d, n//d) == 1 for d in range(1, n+1))
        assert total == order_cap(n)
    cap = isqrt((1 << 53)//3)
    count = order_cap(cap)
    assert count == 332_066_199 < 332_197_813
    print("Leading-coefficient cutoff, order cap, margin", cap, count, 332_197_813-count)


def companion():
    """Certify the 31-bit minus-one pair by prime witnesses and Lucas-Lehmer."""
    mersenne = 2**61-1
    state = 4
    for _ in range(59):
        state = (state*state-2) % mersenne
    assert state == 0
    controls = {(59, 2**30+1): 535_103, (61, 1): 73,
                (61, 2**30+1): 17, (61, 2**31-1): 36_583}
    for (d, w), p in controls.items():
        value = 2**(d+2)-w*w
        assert all(p % q for q in PRIMES if q*q <= p)
        assert value % p == 0 and value % (p*p) != 0
        if p % 24 == 7:
            assert p != 7 and value % 7 == 0 and value % 49 != 0
    for d in (59, 61):
        seeds = {2**30*j+sign for j in range(4) for sign in (-1, 1)
                 if 0 < 2**30*j+sign < isqrt(2**(d+2)) and (2**30*j+sign) % 3}
        expected = {w for h, w in controls if h == d}
        if d == 59:
            expected.add(1)
        assert seeds == expected
    for q in (11_260_861, 11_260_877, 11_260_889):
        assert q % 24 != 7 and all(q % p for p in PRIMES if p*p <= q)
        for d in (59, 61):
            assert d*q > 2**29 and 2*d*q-d*11_260_889+2 > 2*L
    print("M61, four simple valuations, two complete seed lists and three primes passed")


if __name__ == "__main__":
    trace_checks()
    pair_checks()
    counts()
    companion()
