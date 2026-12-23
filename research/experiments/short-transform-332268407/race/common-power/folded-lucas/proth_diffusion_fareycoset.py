"""Exact full-modulus slope groups and their common-factor progressions."""

from collections import Counter
from hashlib import sha256
from math import isqrt
from random import Random
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareybreak import kernel, stationary, triangle, weighted_triangle
from proth_diffusion_fareyfirst import CASES
from proth_diffusion_fareyphase import row
from proth_diffusion_fareypool import FIRST, SIZE, U, independent, labels
from proth_diffusion_fareysample import POOL_FACTOR, SIEVE_HASH, new_roots, thin_primes
from proth_diffusion_fareywhole import pairs, points


def slope_numerator(e, width, a_len, b_len, depth, r, *, literal=False):
    """Sum all odd harmonics with slope r. The divisor for J is 2 sqrt(q)."""
    q = 1 << e
    p = 2*q
    phase, _ = stationary(e, width, 1, r)
    rho = pow(29, -1, p)
    total = 0
    for j_sign in (1, -1):
        for flip in (0, rho):
            for shift in (0, q//2):
                base = 2*phase+flip-shift
                if literal:
                    for j in range(1, b_len):
                        if j % (1 << depth):
                            offset = base-4*r*j*j_sign
                            total += (b_len-j)*(triangle(a_len, p, offset)
                                                -triangle(a_len, p, offset+q))
                    continue
                for step, sign in ((1, 1), (1 << depth, -1)):
                    n = (b_len-1)//step
                    stride = -4*r*step*j_sign
                    for add, direction in ((0, 1), (q, -1)):
                        total += sign*direction*weighted_triangle(
                            n, p, a_len, stride, base+add+stride, -step, b_len-step)
    return total


def physical(e, width, a_len, b_len, depth):
    """Independent enumeration in physical coordinates, including negative signs."""
    q = 1 << e
    bucket = 1 << (e//2-1)
    out = Counter()
    for a in range(1-a_len, a_len):
        x = (1+58*a)*(-1 if a % 2 else 1)
        inv = pow(x, -1, bucket)
        for j in range(1-b_len, b_len):
            if j % (1 << depth):
                delta = (kernel(a)+j*j-width*width) % q
                if delta == 0 or delta == q//2:
                    sign = 1 if not delta else -1
                    out[j*inv % bucket] += sign*(a_len-abs(a))*(b_len-abs(j))
    return out


def groups():
    rng = Random(2026121715)
    tests = columns = easy = 0
    for e in (4, 6, 8, 10):
        q = 1 << e
        root = isqrt(q)
        for _ in range(4):
            width = rng.randrange(q)
            a_len, b_len = rng.randrange(4, 26), rng.randrange(4, 26)
            depth = rng.randrange(1, 5)
            expected = physical(e, width, a_len, b_len, depth)
            obtained = Counter()
            for r in range(q//2):
                val = slope_numerator(e, width, a_len, b_len, depth, r, literal=True)
                obtained[r % (root//2)] += val
                if r < 7:
                    assert val == slope_numerator(e, width, a_len, b_len, depth, r)
                    easy += 1
                tests += 1
            for c in range(root//2):
                assert obtained[c] == root*expected[c]
                columns += 1
    print("Individual slopes, floor sums, complete group comparisons", tests, easy, columns)


def transport():
    """Width changes require just a low-bit phase coefficient at all terminal levels."""
    rng = Random(2026121720)
    count = 0
    for u in (33, 64, 129, 512, 1024):
        for e in (2*u-2, 2*u+1, 2*u+27, 2*u+60):
            q = 1 << e
            for _ in range(12):
                r = rng.randrange(q//2)
                base, D = stationary(e, 0, 1, r)
                root = D*(1+232*r*r)
                assert (root*root-1-232*r*r) % (8*q) == 0
                s = FIRST+6*rng.randrange(SIZE)
                width = s << (u-1)
                phase, _ = stationary(e, width, 1, r)
                assert (base+root*width**2-phase) % q == 0
                count += 1
    print("Terminal phase changes", count)


def recover(u, c, bits):
    """One residue modulo R/2 for all labels, with R=2^(u+bits+1)."""
    period = 1 << (u+bits)
    _, D = stationary(u+bits+1, 0, 1, c)
    j = c*D % period
    if j >= period//2:
        j -= period
    if abs(j) >= period//2 or not j:
        return None
    # x² = 1-232j² mod 2^(2u+1). The root 1 mod 4 specifies x up to sign.
    mod = 1 << (2*u)
    x = 1
    k = 3
    value = 1-232*j*j
    while k < 2*u+1:
        k = min(2*k-2, 2*u+1)
        power = 1 << (k-1)
        x = (x+((value-x*x)//2)*pow(x, -1, power)) % power
    x = min(x, mod-x)
    if x >= 8*period:
        return None
    z, rem = divmod(x*x+232*j*j-1, 58 << (2*u))
    s = isqrt(z)
    if rem or s*s != z or not s % 2 or s >= (1 << bits):
        return None
    return s, x, j


def decoder():
    checks = hits = 0
    u, bits = 10, 4
    period = 1 << (u+bits)
    expected = {}
    for s in range(1, 1 << bits, 2):
        for x, y in points(s << u):
            oriented = x if x % 4 == 1 else -x
            for j in (y//2, -y//2):
                c = j*pow(oriented, -1, period) % period
                assert c not in expected
                expected[c] = (s, x, j)
    for c in range(period):
        actual = recover(u, c, bits)
        assert actual == expected.get(c)
        checks += 1
        hits += actual is not None
    print("All-label buckets, nonempty", checks, hits)


def divisor_classes():
    """Check the coarse slope map by matching signed points on small inputs."""
    mapped = 0
    collisions = 0
    for u in (8, 11, 14):
        modulus = 1 << (u-1)
        classes = {}
        for s in range(1, 132, 6):
            S = s << u
            n = 1+58*S*S
            for d in pairs(S):
                if d == 1 or d*d > n:
                    continue
                g, b, c, sign = row(S, d)
                H = g*b*b-(58//g)*c*c
                V = -2*sign*b*c
                x, xr = divmod(H+58*V*S, d)
                y, yr = divmod(H*S-V, d)
                assert not (xr or yr) and x % 4 == 1 and y % 2 == 0
                assert x*x+58*y*y == n
                r = (y//2)*pow(x, -1, modulus) % modulus
                beta = sign*c*pow(g*b, -1, modulus) % modulus
                assert r == beta*pow(1-58*beta**2, -1, modulus) % modulus
                for direction in (1, -1):
                    key = direction*r % modulus
                    vector = (g, b, direction*sign*c)
                    for previous, size in classes.get(key, {}).items():
                        if vector != previous:
                            assert d*size >= 2*modulus**2
                            collisions += 1
                    classes.setdefault(key, {})[vector] = d
                    mapped += 1
    print("Coarse slope checks, distinct-row collisions", mapped, collisions)


def target():
    mask = independent(SIEVE_HASH)
    old = {i for start in new_roots(POOL_FACTOR)
           for i in range(start, SIZE, POOL_FACTOR) if mask[i]}
    for d, k, c in thin_primes():
        for start in labels(d, k, c, U, FIRST):
            old.update(i for i in range(start, SIZE, d) if mask[i])
    assert len(old) == 5799
    p = CASES[0][1]
    assert p == 154579 and fmpz(p).is_prime()
    starts = new_roots(p)
    assert starts == sorted(labels(p, 61, 51, U, FIRST))
    fresh = []
    for start in starts:
        S = (FIRST+6*start)*pow(2, U, p) % p
        g, b, c, sign = row(S, p)
        H = g*b*b-(58//g)*c*c
        V = -2*sign*b*c
        assert (g, b, c, H, abs(V)) == (1, 61, 51, -147137, 6222)
        assert H*H+58*V*V == p*p
        assert (H+58*S*V) % p == (H*S-V) % p == 0
        all_hits = range(start, SIZE, p)
        live = [i for i in all_hits if mask[i]]
        rest = [i for i in live if i not in old]
        for i in rest:
            s = FIRST+6*i
            assert (1+29*s*s*pow(2, 2*U+1, p)) % p == 0
        print("Start, signed V, raw, original survivors, new", start, V,
              len(all_hits), len(live), len(rest))
        fresh.extend(rest)
    assert len(fresh) == len(set(fresh))
    digest = sha256(b"".join(t.to_bytes(4, "little") for t in sorted(fresh)))
    print("New labels SHA-256", digest.hexdigest())
    pending = mask.count(1)-len(old)-len(fresh)
    print("Newly excluded, total excluded, unclassified", len(fresh), SIZE-pending, pending)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    groups()
    transport()
    decoder()
    divisor_classes()
    target_start = process_time()
    target()
    print("Internal CPU controls, target, total", target_start-start,
          process_time()-target_start, process_time()-start)
