"""Solve the two no-reset runs on either side of exactly one third branch."""

from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_runs import literal_suffix, odd_leads, witness
from proth_diffusion_ordered import seeds
from proth_diffusion_slope import known_point
from proth_diffusion_walk import EXPONENT


def first_address(p, q, m):
    """The M odd w's start here, with signed final middle 2M(q-wp)."""
    if m == 1 or q > (m+1)*p:
        return 1
    return 2*((q-(m+1)*p)//(2*p)+1)+1


def address_check():
    paths = 0
    for k in range(1, 9):
        scale = 1 << k
        for z in range(0, scale//2+1, 2):
            p, q = 1+z*z, scale*z
            for length in range(8):
                m = 1 << length
                lo = first_address(p, q, m)
                expected = literal_suffix((p, q, scale*scale), length)
                recovered = []
                for w in range(lo, lo+2*m, 2):
                    t = q-w*p
                    assert abs(w) < 2*m
                    recovered.append((w*w+(scale-w*z)**2, 2*m*abs(t), 4*m*m*p))
                assert sorted(recovered) == sorted(expected)
                paths += len(expected)
    print("Two-run paths checked", paths)


def decode(d, scale, m, a, z, key):
    """Recover the unique address and middle from K=Aw-2MB."""
    p, q = 1+z*z, scale*z
    lo = first_address(p, q, m)
    w = lo + (key*pow(a, -1, 2*m)-lo) % (2*m)
    b, rem = divmod(a*w-key, 2*m)
    assert not rem and w % 2 and abs(w) < 2*m
    if b*b >= d or (d-b*b) % a:
        return None
    c = (d-b*b)//a
    assert a*(w*w+(scale-w*z)**2)+4*m*(q-w*p)*b-4*m*m*p*c == 1
    return z, w, a, b, c


def solve(d, r, k, leads):
    scale, m = 1 << k, 1 << (r-k-1)
    norm, offset = d << (2*r), 4*d*m*m
    low_tests = high_tests = 0
    hits = set()
    for a in leads:
        if a % 4 != 1:
            continue
        # A small first coordinate gives a quadratic in K. Balancing
        # the two searches at sqrt(scale) keeps the exponent small.
        cutoff = min(isqrt(scale), scale//2)
        if m < cutoff:
            cutoff = -1
        start, step = 0, 2
        if scale >= 4:
            start, step = (a % 8-1)//2, 4
        for z in range(start, cutoff+1, step):
            p = 1+z*z
            disc = offset*p*p+a*p-a*a*scale*scale
            low_tests += 1
            if disc < 0:
                continue
            root = isqrt(disc)
            if root*root != disc:
                continue
            for signed in {root, -root}:
                key, rem = divmod(signed+a*scale*z, p)
                if not rem:
                    hit = decode(d, scale, m, a, z, key)
                    if hit:
                        hits.add(hit)

        if cutoff == scale//2:
            continue
        # A large z pins |K| near sqrt(offset). For m small, scan its
        # entire allowed interval instead. Only K^2=offset mod A is viable.
        lower, upper = 1, 2*m*(abs(a)+isqrt(d))
        if cutoff > 0:
            center = isqrt(offset)
            radius = abs(a)*scale//cutoff+isqrt(d)+2
            lower, upper = max(lower, center-radius), min(upper, center+radius)
        stride = 2*abs(a)
        for residue in range(1, stride, 2):
            if (residue*residue-offset) % a:
                continue
            first = lower+(residue-lower) % stride
            for key in range(first, upper+1, stride):
                e = (key*key-offset)//a
                disc = norm-e*(e-1)
                high_tests += 1
                if disc < 0 or disc % 16 not in (0, 1, 4, 9):
                    continue
                root = isqrt(disc)
                if root*root != disc:
                    continue
                for signed in {root, -root}:
                    z, rem = divmod(signed+scale*key, e)
                    if rem or z % 2 or not cutoff < abs(z) <= scale//2:
                        continue
                    # (z,K) and (-z,-K) satisfy the same equation.
                    keys = (key, -key) if z == 0 else (key,)
                    for signed_key in keys:
                        if z < 0:
                            signed_key = -signed_key
                        hit = decode(d, scale, m, a, abs(z), signed_key)
                        if hit:
                            hits.add(hit)
    return hits, low_tests, high_tests


def literal_hits(base, r, k):
    """Literal branch expansion and seed equation, preserving multiplicity."""
    scale = 1 << k
    hits = []
    for z in range(0, scale//2+1, 2):
        state = (1+z*z, scale*z, scale*scale)
        for p, q, s in literal_suffix(state, r-k-1):
            for a, b, c in base:
                if p*a+2*q*b-s*c == 1:
                    hits.append((z, p, q, s, a, b, c))
    return sorted(hits)


def normalized(hits, r, k):
    result = []
    for z, w, a, b, c in hits:
        scale, m = 1 << k, 1 << (r-k-1)
        p, q = 1+z*z, scale*z
        middle = 2*m*(q-w*p)
        result.append((z, w*w+(scale-w*z)**2, abs(middle), 4*m*m*p,
                       a, b if middle >= 0 else -b, c))
    return sorted(result)


def checks():
    count = matches = 0
    for d in (2, 6, 10, 14, 58, 70, 94):
        base = seeds(d)
        for r in range(2, 10):
            for k in range(1, r):
                hits, _, _ = solve(d, r, k, odd_leads(base))
                assert normalized(hits, r, k) == literal_hits(base, r, k), (d, r, k)
                count += 1
                matches += len(hits)
    print("Splits compared and individual seed hits", count, matches)


def reverse_prime(r):
    """Use the unique circle representation to bound every possible seed."""
    x, y = known_point(2*r+3, 29)
    assert witness(58, r, (x, y)).count(2) > 1
    e = (x+1)//2
    assert e % 2 and abs(e) > 58
    leads = []
    for k in range(1, r):
        scale = 1 << k
        m = 1 << (r-k-1)
        for t in (y//2, -y//2):
            z = (t*pow(e, -1, scale)) % scale
            if z > scale//2:
                continue
            key = (e*z-t)//scale
            a, rem = divmod(key*key-232*m*m, e)
            assert not rem
            leads.append(abs(a))
    assert min(leads) > 58
    print("Reverse prime r, possible addresses, minimum absolute A", r, len(leads), min(leads))


def target_cost():
    r = (EXPONENT-3)//2
    power, rem = divmod(r-1, 3)
    assert not rem and power >= 2
    # k=2*power makes sqrt(scale)=m. The suffix bound squared
    # exceeds the largest possible root remainder (<16*2^r).
    assert 4*(r-2*power) > r+4
    print("Single target split k, base-two exponent of A=1 loop minus endpoint",
          2*power, power-2)


def growth():
    d = 58
    leads = odd_leads(seeds(d))
    for r in (5, 7, 11, 12, 20, 30, 40, 45):
        before = process_time()
        norm = d << (2*r)
        gap = norm-isqrt(norm)**2
        short = low = high = count = 0
        for k in range(1, r):
            bound = d << (2*(r-k))
            if bound*(bound+1) < gap:
                short += 1
                continue
            hits, left, right = solve(d, r, k, leads)
            low += left
            high += right
            count += len(hits)
        print("r, skipped splits, low/high tests, hits, CPU time",
              r, short, low, high, count, round(process_time()-before, 5))
        if r in (12, 45):
            assert not count and gap > d*(d+1)
            reverse_prime(r)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    address_check()
    checks()
    growth()
    target_cost()
    print("CPU seconds", round(process_time()-start_time, 4))
