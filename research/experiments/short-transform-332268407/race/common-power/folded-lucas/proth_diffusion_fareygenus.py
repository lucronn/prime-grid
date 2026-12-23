"""What polynomial Jacobi symbols can determine about low norm layers."""

from hashlib import sha256
from itertools import product
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareyphase import row
from proth_diffusion_fareypool import FIRST, LIMIT, SIZE, U, forms, labels, prime_table
from proth_diffusion_fareywhole import pairs


INDEX = 56_781_186
SMALL_U = 179
SMALL_FACTOR = 154_579
POOL_FACTOR = 145_829


def odd_part(n):
    return n//(n & -n)


def symbol(a, b, u, s):
    """Jacobi (a+bS | 1+58S²) via reciprocity in small moduli only."""
    content = gcd(a, b)
    if not content:
        return 0
    a, b = a//content, b//content
    odd = odd_part(content)
    result = fmpz(1+58*s*s*pow(4, u, odd)).jacobi(odd)
    norm = b*b+58*a*a
    d = odd_part(norm)
    m = (a+b*s*pow(2, u, 8*d)) % (8*d)
    if norm % 2 == 0 and m % 8 in (3, 5):
        result = -result
    if d % 4 == 3 and m % 4 == 3:
        result = -result
    return result*fmpz(m).jacobi(d)


def reduce_polynomial(coeff):
    """Return a+bS equivalent to 58^floor(degree/2) F(S) modulo n."""
    a = b = 0
    for i, term in enumerate(coeff):
        scale = (-1)**(i//2)*58**((len(coeff)-1)//2-i//2)
        if i % 2 == 0:
            a += scale*term
        else:
            b += scale*term
    return a, b


def check_symbols():
    checked = zeros = 0
    for u, s in ((3, 1), (7, 13), (19, FIRST), (63, 17)):
        S = s << u
        n = 1+58*S*S
        for coeff in product(range(-2, 3), repeat=5):
            actual = fmpz(sum(x*S**i for i, x in enumerate(coeff))).jacobi(n)
            assert symbol(*reduce_polynomial(coeff), u, s) == actual
            checked += 1
            zeros += not actual
        assert symbol(-S, 1, u, s) == 0
    print("Direct polynomial symbols and zeros", checked, zeros)


def check_layers():
    checked = raw_hits = unitary_hits = 0
    for u in (8, 12, 16):
        for t in range(64):
            S = (FIRST+6*t) << u
            n = 1+58*S*S
            factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
            tau = prod(e+1 for p, e in factors)
            chi_sum = prod(e+1 if p % 4 == 1 else int(e % 2 == 0) for p, e in factors)
            raw = unitary = 0
            for d in pairs(S):
                if d == 1 or d*d >= n:
                    continue
                _, _, c, _ = row(S, d)
                assert (c % 2 == 1) == (d % 4 == 3)
                if c % 2:
                    raw += 1
                    unitary += gcd(d, n//d) == 1
            assert 4*raw == tau-chi_sum
            assert unitary % 2 == (len(factors) == 2 and
                                   all(p**e % 4 == 3 for p, e in factors))
            checked += 1
            raw_hits += raw % 2
            unitary_hits += unitary % 2
    print("Small labels and odd raw, unitary first layers", checked, raw_hits, unitary_hits)


def collision():
    s = FIRST+6*INDEX
    n = 1+58*(s << SMALL_U)**2
    q, remainder = divmod(n, SMALL_FACTOR)
    assert not remainder and q > SMALL_FACTOR > LIMIT
    assert SMALL_FACTOR % 4 == q % 4 == 3
    assert fmpz(SMALL_FACTOR).is_prime() and fmpz(q).is_prime()
    assert row(s << SMALL_U, SMALL_FACTOR)[2] % 2 == 1
    assert fmpz(POOL_FACTOR).is_prime() and POOL_FACTOR % 4 == 1
    square = POOL_FACTOR**2
    residue = (1+58*s*s*pow(4, U, square)) % square
    assert residue == 130_962*POOL_FACTOR
    assert pow(POOL_FACTOR*(1+58*s*s*pow(4, U, 5)), 2, 5) == 4
    for a, b in product(range(-3, 4), repeat=2):
        direct = fmpz(a+b*(s << SMALL_U)).jacobi(n)
        assert direct == symbol(a, b, U, s)
        # A second check uses the periodicity with a larger representative of S.
        if a or b:
            m = 8*(b*b+58*a*a)
            small_S = s*pow(2, U, m) % m
            assert direct == fmpz(a+b*small_S).jacobi(1+58*small_S*small_S)
    print("Collision label, s, comparator bits, prime cofactor", INDEX, s, n.bit_length(), q)
    print("Shared low bits of n, exponent difference", 2*SMALL_U+1, U-SMALL_U)


def progression():
    """Restrict the original trial sieve to the two progressions for POOL_FACTOR."""
    p = POOL_FACTOR
    root = int(fmpz(-pow(58*pow(4, U, p), -1, p)).sqrtmod(p))
    starts = sorted((sign*root-FIRST)*pow(6, -1, p) % p for sign in (1, -1))
    table = prime_table(LIMIT)
    primes = [q for q in range(3, LIMIT, 2) if table[q] == q]
    rows = [(q, labels(q, b, c, U, FIRST), pow(p, -1, q))
            for q, b, c in forms(LIMIT) if table[q] == q]
    all_hits = []
    sizes = []
    for start in starts:
        size = 1+(SIZE-1-start)//p
        live = bytearray([1])*size
        for q, roots, inv in rows:
            for r in roots:
                j = (r-start)*inv % q
                live[j::q] = bytes((size-1-j)//q+1)
        sizes.append((start, size, sum(live)))
        all_hits.extend(start+j*p for j, survivor in enumerate(live) if survivor)
    assert INDEX in all_hits
    # Independent checks with the original polynomial at every trial prime.
    powers = [(q, 29*pow(2, 2*U+1, q) % q) for q in primes]
    largest = 0
    for t in all_hits:
        s = FIRST+6*t
        assert all((1+a*s*s) % q for q, a in powers)
        remainder = (1+29*s*s*pow(2, 2*U+1, p*p)) % (p*p)
        assert remainder and remainder % p == 0
        witness = next(q for q, a in powers if pow(p*(1+a*s*s), (q-1)//2, q) == q-1)
        largest = max(largest, witness)
    digest = sha256(b"".join(t.to_bytes(4, "little") for t in sorted(all_hits)))
    print("Start, raw count, retained after existing sieve", sizes)
    print("Certified factors, largest cofactor witness, SHA-256", len(all_hits), largest, digest.hexdigest())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_symbols()
    check_layers()
    collision()
    progression()
    print("CPU seconds", round(process_time()-start, 4))
