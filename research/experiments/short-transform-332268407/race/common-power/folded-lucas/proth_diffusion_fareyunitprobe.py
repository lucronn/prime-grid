"""Exact GCDs of dyadic approximations to sqrt(58 n) by Catalan truncation."""

from hashlib import sha256
from math import comb, gcd, isqrt, lcm
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareybelt import direct, previous, strike
from proth_diffusion_fareypool import FIRST, LIMIT, SIZE, U
from proth_diffusion_fareyshell import inert
from proth_diffusion_fareyshift import M, OTHER, basis

OLD_MASK = "5d23d50a61738e278a0eed60b27fd069deb569d83e723734742f8660238bc042"


def roots(p):
    a = 58*pow(4, U, p) % p
    z = int(fmpz(-pow(a, -1, p) % p).sqrtmod(p))
    return sorted((x-FIRST)*pow(6, -1, p) % p for x in (z, -z))


def progressions():
    seen = set()
    for t in range(1, 65):
        for factor, _ in fmpz(2**t+1).factor():
            p = int(factor)
            if p <= 8*LIMIT or p in seen or inert(p):
                continue
            seen.add(p)
            starts = roots(p)
            if starts[0] < SIZE:
                assert factor.is_prime() and pow(2, t, p) == p-1
                yield t, p, starts


def prior_mask():
    mask = previous()
    strike(mask, direct(LIMIT, 8*LIMIT, U, FIRST))
    for i in OTHER.values():
        mask[i] = 0
    strike(mask, {p: roots(p) for p in (1_635_031, 1_997_321)})
    assert sha256(mask).hexdigest() == OLD_MASK
    return mask


def order(s):
    d = lcm(*(int(q-1)*int(q)**(int(e)-1) for q, e in fmpz(s).factor()))
    for factor, _ in fmpz(d).factor():
        q = int(factor)
        while d % q == 0 and pow(2, d//q, s) == 1:
            d //= q
    assert pow(2, d, s) == 1
    return d


def exclusions():
    start = process_time()
    mask = prior_mask()
    print("Previous mask CPU", process_time()-start)
    start = process_time()
    pairs = sha256()
    checks = []
    total = new = 0
    for t, p, starts in progressions():
        raw = live = eligible = 0
        for first in starts:
            for i in range(first, SIZE, p):
                s = FIRST+6*i
                assert (1+29*s*s*pow(2, M, p)) % p == 0
                raw += 1
                if not mask[i]:
                    continue
                mask[i] = 0
                live += 1
                pairs.update(i.to_bytes(4, "little")+p.to_bytes(4, "little"))
                e = lcm(order(s), t)
                if e+1 < 2*U and (e//t) % 2:
                    assert pow(2, e, s) == 1 and pow(2, e, p) == p-1
                    checks.append((i, e+1, p))
                    eligible += 1
        print("t, p, starts, hits, new, probe hits", t, p, starts, raw, live, eligible)
        total += raw
        new += live
    print("Raw, new, pair digest", total, new, pairs.hexdigest())
    print("New hits and order filters CPU", process_time()-start)
    pending = mask.count(1)
    assert pending == 16_670_169-new
    print("Excluded, unresolved, mask digest", SIZE-pending, pending, sha256(mask).hexdigest())
    print("Eligible checks", checks)
    assert all(mask[i] for i in (1, 2, 7, 16))
    return checks


def coefficients(u, s, m, r):
    """Return R, b so D times the dyadic floor is R*2**r-b modulo n."""
    assert s % 2 and s > 0 and 1 <= m <= u and 0 <= r < 2*u
    D = (58**(m-1)*s**(2*m-1)) << (2*m-1)
    X = 58*s*s*pow(4, u, D) % D
    value = (2*X+1) % D
    catalan = 1
    for j in range(1, m):
        value = (4*X*value+(-1)**j*catalan) % D
        catalan = catalan*(4*j+2)//(j+2)
    w = value*pow(2, r, D) % D
    gap = 2*u-r
    if gap >= catalan.bit_length():
        z = -int(w == 0 and m % 2 == 1)
    else:
        B = (232*s*s) << gap
        z, rem = divmod(B*w+(-1)**m*catalan, B*D)
        if rem == 0 and m % 2 == 0:
            z -= 1
    b = w-D*z
    assert abs(b) < 2*D
    return (-1)**m*comb(2*m-1, m-1), b


def compressed(u, s, m, r):
    R, b = coefficients(u, s, m, r)
    A = 29*s*s
    power = 2*u+1
    height = A.bit_length()+max(abs(b).bit_length(), abs(R).bit_length())
    h, j, e = basis(power, r, 0, height)[0]
    if j == 0:
        h, j, e = 0, 1, -r
    assert gcd(h, j) == 1 and 0 <= h <= j
    L = abs((fmpz(R)**j << max(0, -e)) -
            ((-fmpz(A))**h*fmpz(b)**j << max(0, e)))
    if L == 0:
        if u == U and j == 1:
            raise ArithmeticError("probe divisible by the whole candidate")
        return gcd(1+(A << power), (R << r)-b)
    if L == 1:
        return 1
    d = L.gcd(1+A*pow(fmpz(2), power, L))
    if d == 1:
        return 1
    return d.gcd(R*pow(fmpz(2), r, d)-b)


def controls():
    convergents = floors = proper = 0
    for u in (1, 2, 5, 11, 24):
        for s in (1, 3, 29, FIRST):
            S = s << u
            n = 1+58*S*S
            p0, p1, q0, q1 = 0, 1, 1, 0
            for j in range(10):
                a = 58*S if j == 0 else (2*S if j % 2 else 116*S)
                p0, p1 = p1, a*p1+p0
                q0, q1 = q1, a*q1+q0
                k = j//2
                x, y = (-1, 2*(k+1)*S) if j % 2 else (58*S, 2*k+1)
                assert (p1-(-1)**k*x) % n == (q1-(-1)**k*y) % n == 0
                convergents += 1
            for m in range(1, u+1):
                for r in sorted({0, u-1, u, 2*u-2, 2*u-1}):
                    k = (2*m-1)*u+r
                    word = isqrt((58*n) << (2*k))
                    R, b = coefficients(u, s, m, r)
                    D = (58**(m-1)*s**(2*m-1)) << (2*m-1)
                    assert (D*word-R*2**r+b) % n == 0
                    actual = gcd(n, word)
                    assert actual == compressed(u, s, m, r)
                    proper += 1 < actual < n
                    floors += 1
    print("Convergents, dyadic floors, proper factors", convergents, floors, proper)


def trial(checks):
    start = process_time()
    for i, r, p in checks:
        answer = compressed(U, FIRST+6*i, 1, r)
        print("i, r, p, gcd", i, r, p, answer)
        assert answer == p
    for i, (_, r, _) in zip((1, 2, 7, 16), checks, strict=True):
        assert compressed(U, FIRST+6*i, 1, r) == 1
    print("Eight prize-scale probes CPU", process_time()-start)
    assert gcd(M, 3*5*7*11) == 1 and FIRST+6*(SIZE-1) < 29**6
    for cutoff in (6_293_000, 10_460_000):
        max_m = (((cutoff-1)**2-1)//(2*M)-28)//66
        for m in (1, max_m, max_m+1):
            print("m, bit cutoff", m, 2+isqrt(2*M*(66*m+28)))


if __name__ == "__main__":
    ctx.threads = 1
    controls()
    trial(exclusions())
