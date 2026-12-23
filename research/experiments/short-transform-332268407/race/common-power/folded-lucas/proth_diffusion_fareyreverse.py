"""Reverse the nonsingleton directions of the grouped determinant-58 test."""

from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareyaggregate import factors, lifts, pell, seed_bits
from proth_diffusion_fareyfirst import CASES
from proth_diffusion_fareypool import FIRST, SIZE, U, labels
from proth_diffusion_fareysample import new_roots, thin_primes
from proth_diffusion_fareyshell import odds
from proth_diffusion_fareywhole import lift, pairs
from proth_eta_strips import simple_root


LAST = FIRST + 6 * (SIZE - 1)


def old_length(u, last, x, j):
    period = 1 << seed_bits(u, last)
    scale = 1 << (u - 1)
    found = []
    for z0, j0, du, dv, length in lifts(u, last, j % period):
        t, rem = divmod(j - j0, scale * dv)
        if not rem and 0 <= t < length and 1 + 4 * (z0 + scale*du*t) == x:
            found.append(length)
    assert len(found) == 1
    return found[0]


def directions(last):
    for ell in range(1, last, 2):
        for h in range(1, 4 * last):
            if gcd(h, ell) == 1:
                maximum = min((4 * last - 1) // h, (last - 1) // ell)
                g = 1 << (maximum.bit_length() - 1)
                yield h, ell, g
                yield -h, ell, g


def offset(scale, h, ell, g):
    """E=ell+4z where 29 E²=Q modulo 8R²."""
    radius = scale // (2 * g)
    period = 4 * radius**2
    z = simple_root(58, 29 * ell, -h*h, h % 2, 2 * (radius.bit_length() - 1))
    return (ell + 4*z + period//2) % period - period//2


def candidates(scale, first, last, h, ell, g, e):
    q = 8*h*h + 29*ell*ell
    radius = scale // (2*g)
    delta, rem = divmod(q - 29*e*e, 8*radius**2)
    assert rem == 0
    alpha = g*g*q
    if delta > 0 or -delta > 116*alpha*last**2:
        return
    if delta == 0:
        assert h % 29 == 0
        d = abs(e)
        sign = e // d
        root = sign * (h // 29) * pow(ell*scale, -1, d) % d
        start = (root - first) * pow(6, -1, d) % d
        for s in range(first + 6*start, last + 1, 6*d):
            yield s, 58*g*d*s, delta
        return
    fact = factors(116 * alpha)
    multiplier = prod(p**(a // 2) for p, a in fact)
    squarefree = prod(p for p, a in fact if a % 2)
    for x, y in pell(squarefree, -delta, multiplier*last):
        s, rem = divmod(y, multiplier)
        if rem or s < first or (s - first) % 6:
            continue
        yield s, x, delta
        if x:
            yield s, -x, delta


def recover(scale, first, last, h, ell, g, e):
    q = 8*h*h + 29*ell*ell
    radius = scale // (2*g)
    for s, k, delta in candidates(scale, first, last, h, ell, g, e):
        dot = radius*k
        x, rx = divmod(8*h*dot + 29*ell*e, q)
        j, rj = divmod(ell*dot - h*e, q)
        if rx or rj or j <= 0 or x % 4 != 1 or j % scale == 0:
            continue
        n = 1 + 232*(scale*s)**2
        assert x*x + 232*j*j == n and h*x + 29*ell*j == dot
        assert e == ell*x - 8*h*j
        positive = gcd(n, 2*scale*s*x + 2*j)
        negative = gcd(n, 2*scale*s*x - 2*j)
        assert positive * negative == n
        plus, rem = divmod(k + 58*s*g*e, positive)
        assert rem == 0
        minus, rem = divmod(k - 58*s*g*e, negative)
        assert rem == 0 and plus * minus == delta
        if delta == 0:
            assert min(positive, negative) == abs(e)
        stride = scale // gcd(scale, 2*dot)
        z = (x - 1) // 4
        for step in (scale * stride, -scale * stride):
            if (-4*scale*last <= z + 2*h*step < 4*scale*last
                    and 0 <= j + ell*step < scale*last):
                yield s, x, j
                break


def controls():
    tested = multiple = single = 0
    for u, last in ((34, 13), (43, 49), (47, 67), (53, 97)):
        scale = 1 << (u - 1)
        period = 1 << seed_bits(u, last)
        assert scale // period >= 2*last and scale > 96*last**4
        expected = set()
        for s in range(1, last + 1, 6):
            for d in pairs(2 * scale * s):
                if d == 1 or d*d >= 1 + 232*(scale*s)**2:
                    continue
                x, y = lift(2 * scale * s, d)
                if x % 4 != 1:
                    x = -x
                j = y // 2
                assert j % scale
                if old_length(u, last, x, j) > 1:
                    expected.add((s, x, j))
                else:
                    single += 1
        observed = []
        for h, ell, g in directions(last):
            tested += 1
            e = offset(scale, h, ell, g)
            if abs(e) < 48*scale*last**2:
                observed.extend(recover(scale, 1, last, h, ell, g, e))
        assert len(observed) == len(expected) and set(observed) == expected
        multiple += len(observed)
    print("Primitive directions, nonsingletons, singletons", tested, multiple, single)

    # Small central collision from fareycentral. The offset needs an extra
    # lift at this tiny scale, so the test supplies its actual value.
    first = (127, -554191, 518918)
    second = (97, -5338319, 187142)
    h, ell = 146, 81
    e = ell * first[1] - 8*h*first[2]
    found = sorted(recover(4096, 1, 127, h, ell, 1, e))
    assert found == [second, first]
    print("Curved recovery", h, ell, e, len(found))

    x, y = lift(1 << 34, 31)
    if x % 4 != 1:
        x = -x
    before = old_length(34, 13, x, y // 2)
    after = old_length(31, 104, x, y // 2)
    assert before == 1 and after > 1
    print("Rebased progression lengths", before, after)


def target_counts():
    # Both signs of h with positive odd ell. Remove shared factors 3 and 5.
    last = LAST
    def multiples(d):
        return 2 * ((4*last - 1) // d) * (((last - 1) // d + 1) // 2)

    upper = multiples(1) - multiples(3) - multiples(5) + multiples(15)
    lower = (4*last - 1) * (3*last - 88) // 4
    assert (1 << 58) < lower < upper < (1 << 59)
    print("Direction count bounds", lower, upper)
    limit = isqrt((157*last*last - 1) // 29)
    assert limit < 1 << 30 and 9*last < 1 << 32
    shift = U - 1 - seed_bits(U, last)
    print("Largest rational divisor bound, largest shift", limit, shift)
    print("Guaranteed cutoff bits at largest shift", shift - 1 + last.bit_length() - 1)


def witnesses():
    primes = [2*i + 1 for i, flag in enumerate(odds(1 << 20)) if flag]
    thin = [p for p, _, _ in thin_primes()]
    assert len(primes) == 82024 and len(thin) == len(set(thin)) == 26574
    assert all(p < 1 << 20 for _, p in CASES)
    previous = primes + thin
    factors_by_label = {}
    for b in (32845, 33049):
        p = b*b + 58
        assert p > 1 << 30 and fmpz(p).is_prime()
        assert all(p % q for q in range(3, isqrt(p)+1, 2))
        starts = new_roots(p)
        assert starts == sorted(labels(p, b, 1, U, FIRST))
        hits = [i for start in starts for i in range(start, SIZE, p)]
        assert len(hits) == 1
        for i in hits:
            s = FIRST + 6*i
            assert all((1 + 29*s*s*pow(2, 2*U+1, q)) % q for q in previous)
            assert (b*s*pow(2, U, p) + 1) % p == 0
            quotient, rem = divmod((1 + 29*s*s*pow(2, 2*U+1, p*p)) % (p*p), p)
            assert rem == 0 and quotient
            assert i not in factors_by_label
            factors_by_label[i] = p
            print("p, starts, unmarked label, s, n mod p² over p", p, starts, i, s, quotient)
    assert len(factors_by_label) == 2
    print("Additional labels, excluded, unresolved", sorted(factors_by_label),
          SIZE - 16_670_209 + len(factors_by_label), 16_670_209 - len(factors_by_label))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    target_counts()
    witnesses()
    print("CPU seconds", round(process_time() - start, 4))
