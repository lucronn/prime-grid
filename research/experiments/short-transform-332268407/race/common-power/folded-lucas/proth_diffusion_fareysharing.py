"""Common factors and shared Proth witnesses for the quadratic label pool."""

from collections import Counter
from hashlib import sha256
from math import gcd
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareycapacity import N as PRIOR, snapshot
from proth_diffusion_fareypool import FIRST, SIZE, U
from proth_diffusion_fareysample import new_roots
from proth_diffusion_fareyshell import inert
from proth_diffusion_fareyshift import M, direct

LAST = FIRST+6*(SIZE-1)
BAND = 1 << 20
N = 15_875_415
MASK_HASH = "b285047c19ef415339c18598cb31fb9e37ace1880a64360162f972b092a7f596"


def small_gcd(u, s, modulus):
    if not modulus:
        raise ValueError("zero modulus")
    return gcd(modulus, 1+58*s*s*pow(4, u, modulus))


def common(u, first, i, j):
    s = first+6*i
    return small_gcd(u, s, abs(i-j)), small_gcd(u, s, first+3*(i+j))


def band(live, report):
    """Classify all progressions against the original mask, then strike by prime."""
    start = process_time()
    entries = direct(BAND, 2*BAND, U, FIRST)
    stats = Counter()
    raw = old = 0
    for p, (a, b) in entries.items():
        coeff = 29*pow(2, M, p) % p
        assert a < b and (FIRST+3*(a+b)) % p == 0
        assert (1+coeff*(FIRST+6*a)**2) % p == (1+coeff*(FIRST+6*b)**2) % p == 0
        raw += len(range(a, SIZE, p))+len(range(b, SIZE, p))
        left = live[a::p].count(1)
        right = live[b::p].count(1)
        old += left+right
        stats["initial", min(2, left+right)] += 1
        stats["two sides"] += left*right > 0
        stats["pairs"] += (left+right)*(left+right-1)//2
        stats["opposite pairs"] += left*right
    before = live.count(1)
    fresh = 0
    for p, (a, b) in entries.items():
        left, right = live[a::p], live[b::p]
        take = left.count(1)+right.count(1)
        stats["sequential", min(2, take)] += 1
        fresh += take
        live[a::p] = bytes(len(left))
        live[b::p] = bytes(len(right))
    assert fresh == before-live.count(1)
    if report:
        print("Band CPU", process_time()-start)
        print("Split primes, raw, initially live, distinct", len(entries), raw, old, fresh)
        print("Band counts", dict(stats))
        print("Post-band count and SHA-256", before-fresh, sha256(live).hexdigest())


def edge(live, report):
    """Stop at the largest prime common to two post-band survivors."""
    start = process_time()
    tested = hits = raw_pairs = 0
    witnesses = {}
    for p in range(LAST-6, LAST//2, -6):
        if not fmpz(p).is_prime() or inert(p):
            continue
        tested += 1
        labels = [i for i in new_roots(p) if i < SIZE]
        hits += len(labels)
        raw_pairs += len(labels) == 2
        if len(labels) == 2:
            assert FIRST+3*sum(labels) == p
        current = [i for i in labels if live[i]]
        for i in labels:
            assert (1+58*(FIRST+6*i)**2*pow(4, U, p)) % p == 0
        for i in current:
            witnesses.setdefault(i, p)
        if len(current) == 2:
            digest = sha256()
            for index, factor in witnesses.items():
                live[index] = 0
                digest.update(index.to_bytes(4, "little")+factor.to_bytes(4, "little"))
            if report:
                print("Descending scan CPU", process_time()-start)
                print("Split primes, raw, pairs, new", tested, hits, raw_pairs, len(witnesses))
                print("Maximum recorded prime, pair, GCD branches", p, labels, common(U, FIRST, *labels))
                print("Edge witness SHA-256", digest.hexdigest())
            return p
    raise ArithmeticError("no sharing pair in upper half")


def mask(report=False):
    live = snapshot()
    band(live, report)
    edge(live, report)
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    return live


def fanout(live):
    """Maximum number of surviving j with s_i dividing s_j for a surviving i."""
    best = best_i = 0
    for i in range(SIZE):
        step = FIRST+6*i
        if len(range(i, SIZE, step)) < best:
            break
        if live[i]:
            count = live[i::step].count(1)
            if count > best:
                best_i, best = i, count
    print("Largest fanout incl. anchor, label, step, stop", best, best_i, FIRST+6*best_i, i)


def controls():
    count = positives = guaranteed = 0
    for u in (9, 10, 11, 15, 16):
        for i in range(21):
            s = 1+6*i
            n = 1+58*(s << u)**2
            odd = 29*s*s
            assert odd < 2 << (2*u)
            prime = fmpz(n).is_prime()
            if prime:
                for q, _ in fmpz(odd).factor():
                    q = int(q)
                    while odd % q == 0 and pow(3, (odd//q) << (2*u), n) == n-1:
                        odd //= q
            for j in range(21):
                t = 1+6*j
                m = 1+58*(t << u)**2
                if i != j:
                    x, y = common(u, 1, i, j)
                    assert gcd(x, y) == 1 and x*y == gcd(n, m)
                assert small_gcd(u, s, t*t) == gcd(n, m-1)
                assert small_gcd(u, s, abs(2*s*s-t*t)) == gcd(n, m+1)
                witness = gcd(n, pow(3, (m-1)//2, n)+1)
                predicted = prime and (29*gcd(s, t)**2) % odd == 0
                assert witness == (n if predicted else 1)
                count += 1
                positives += predicted
                guaranteed += bool(prime and t % s == 0)
    assert positives > guaranteed
    print("Pairs, witness hits, divisibility subset", count, positives, guaranteed)


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    controls()
    survivors = mask(report=True)
    fanout(survivors)
    remaining = survivors.count(1)
    print("Total new, excluded, unresolved, mask SHA-256", PRIOR-remaining, SIZE-remaining,
          remaining, MASK_HASH)
    print("Internal CPU", process_time()-begin)
