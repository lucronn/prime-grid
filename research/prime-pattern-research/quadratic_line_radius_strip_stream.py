"""Time complete small 23-reply searches from a shared signed section."""

from collections import Counter
from math import gcd, isqrt
from random import Random
from time import process_time

from flint import ctx, fmpz

from quadratic_line_radius_bilateral import positive_parity
from quadratic_line_radius_rotation import reference
from quadratic_line_radius_strip_cube import vertices
from quadratic_line_radius_strip_kernel import HALF, MOVING, WINDOWS
from quadratic_line_radius_strip_norms import streamed


WIDTH = 4
LENGTH = 453*WIDTH


def half_sweep(X):
    """Split the Gaussian congruence into small base residues and short lines."""
    W = isqrt(X//32)
    assert X == 32*W*W and W % 2 == 0
    period = 2*W
    inverse = [0]*W
    for t in range(W):
        inverse[(t+2*t*t) % W] = t
    for d in range(W):
        start = 5+25*d+32*d*d-X*5//128
        t = inverse[-start % W]
        c = (start+t+2*t*t)//W
        left, right = 25+64*d, 1+4*t
        inv = pow(right, -1, period)
        step = -left*inv % period
        jump = (left+step*right)//period
        D = -W//2
        T = -(c+left*D)*inv % period
        h = (c+left*D+right*T)//period+16*D*D+T*T
        # The two possible advances in T correspond to a wrap or no wrap.
        increment = jump+32*D+16+2*T*step+step*step
        acceleration = 32+2*step*step
        correction = 2*step*period
        z = right+4*W*T
        advance = 4*W*step
        for _ in range(W):
            yield h, h+X//8-z
            T += step
            z += advance
            h += increment
            increment += acceleration
            if T >= period:
                h -= right+period*(2*T-period)
                T -= period
                z -= X//4
                increment -= correction


def sample(X, L, p, H, rng, steps=None):
    A = X-1
    forbidden = {j for j in range(p) if (A*A-X*(L*(1+2*j))**2) % p == 0}
    assert len(forbidden) == 1+(A % p != 0)
    groups = []
    for j in range(6):
        while True:
            a, b, c = (rng.randrange(p) for _ in range(3))
            low = vertices(a, [b, c], p)
            if forbidden.isdisjoint(low):
                break
        start = rng.randrange(H)
        step = rng.randrange(H) if steps is None else steps[j]
        groups.append((start, step, low))
    return groups


def labels(X, L, p, H, groups):
    """Materialize the forward input for the direct and section controls."""
    Q = p*H
    inv = pow(p, -1, H)
    output = []
    for a, b, low in groups:
        for i in range(LENGTH):
            r = low[i % WIDTH]
            j = r+p*((a+b*i-r)*inv % H)
            y = (1+2*j+Q) % (2*Q)-Q
            output.append((X-1)**2-X*(L*y)**2)
    return output


def cache(values, flag):
    known = {v: flag(v) for v in set(values) if v > 0}
    return bytearray(known.get(v, 0) for v in values)


def from_table(X, values):
    table = reference(X, 8)
    return bytearray(table[(v-1-5*X)//(8*X)] if v > 0 else 0 for v in values)


def inverse_search(X, L, p, H, groups, source):
    """Route only surviving square addresses back to slots, including both signs."""
    indices = []
    for group, (a, step, low) in enumerate(groups):
        factor = gcd(step, H)
        order = H//factor
        inv = pow(step//factor, -1, order)
        indices.append((a, factor, order, inv, low, group*LENGTH))
    flags = bytearray(len(groups)*LENGTH)
    counts = Counter()
    for pair in source(X):
        for h in pair:
            delta = X-7-8*h
            if delta <= 0 or delta % (L*L):
                continue
            square = delta//(L*L)
            y = isqrt(square)
            if y*y != square:
                continue
            counts["square visits"] += 1
            for j in ((y-1)//2, (-y-1)//2):
                for a, factor, order, inv, low, base in indices:
                    difference = j-a
                    if difference % factor:
                        continue
                    first = (difference//factor*inv) % order
                    for i in range(first, LENGTH, order):
                        if low[i % WIDTH] == j % p:
                            flags[base+i] ^= 1
                            counts["toggles"] += 1
                            counts["negative"] += j < 0
    return flags, counts


def selected(row):
    return [base+b*WIDTH+i for base in range(0, 6*LENGTH, LENGTH)
            for b in row for i in range(WIDTH)]


def recover(flags):
    # One window is the XOR of its two edges and the previous window.
    for row_number, row in enumerate(MOVING, 1):
        sites = selected(row)
        if sum(flags[i] for i in sites) % 2:
            break
    else:
        return None, 7
    depth = row_number
    while len(sites) > 1:
        split = len(sites)//2
        if sum(flags[i] for i in sites[:split]) % 2:
            sites = sites[:split]
        else:
            sites = sites[split:]
        depth += 1
    assert depth <= 23 and flags[sites[0]]
    return sites[0], depth


def verify_rows(flags):
    prior = 0
    for row, window in zip(MOVING, WINDOWS):
        answer = sum(flags[i] for i in selected(window)) % 2
        assert answer ^ prior == sum(flags[i] for i in selected(row)) % 2
        prior = answer


def synthetic():
    empty = bytearray(6*LENGTH)
    assert recover(empty) == (None, 7)
    empty[0] = empty[1] = 1
    assert recover(empty) == (None, 7)
    for edge in HALF:
        flags = bytearray(6*LENGTH)
        position = (287+edge)*WIDTH
        flags[position] = 1
        assert recover(flags)[0] == position
        verify_rows(flags)


def prove(v):
    return int(pow(2, (v-1)//4, v) == v-1)


def run_case(a, L, p, H, rng, steps, totals):
    X = 2**a
    start = process_time()
    groups = sample(X, L, p, H, rng, steps)
    setup = process_time()-start
    start = process_time()
    values = labels(X, L, p, H, groups)
    forward = process_time()-start
    timings = {}
    baseline = None
    variants = ["quarter"]
    if a <= 17:
        variants += ["direct", "table"]
    variants += ["orbit", "split"]
    for method in variants:
        start = process_time()
        if method == "quarter":
            flags = cache(values, prove)
        elif method == "direct":
            flags = cache(values, positive_parity)
        elif method == "table":
            flags = from_table(X, values)
        else:
            source = streamed if method == "orbit" else half_sweep
            flags, counts = inverse_search(X, L, p, H, groups, source)
            if method == "split":
                totals.update(counts)
        hit, depth = recover(flags)
        if hit is not None:
            if method in ("orbit", "split"):
                group, i = divmod(hit, LENGTH)
                a0, b, low = groups[group]
                r = low[i % WIDTH]
                j = r+p*((a0+b*i-r)*pow(p, -1, H) % H)
                y = (1+2*j+p*H) % (2*p*H)-p*H
                v = (X-1)**2-X*(L*y)**2
            else:
                v = values[hit]
            accepted = prove(v) and bool(fmpz(v).is_prime())
        else:
            accepted = False
        elapsed = process_time()-start
        if hit is not None:
            assert v == values[hit]
        timings[method] = round(1000*(setup+elapsed+(forward if method in (
            "direct", "table", "quarter") else 0)), 3)
        if method == "quarter":
            primes = flags
            assert all(bool(fmpz(v).is_prime()) == bool(prove(v))
                       for v in set(values) if v > 0)
        elif baseline is None:
            baseline = flags
            assert not any(f and not b for f, b in zip(primes, flags))
            verify_rows(flags)
            totals["found"] += hit is not None
            totals["proved"] += accepted
            totals["slots"] += len(values)
            totals["positive slots"] += sum(v > 0 for v in values)
            totals["composite flags"] += sum(flags)-sum(primes)
            totals["depth"] = max(depth, totals["depth"])
        else:
            assert baseline == flags
    print("Height, wheel, periods, distinct positive, sample/forward ms, search ms",
          a, L, (p, H), len({v for v in values if v > 0}),
          round(1000*setup, 3), round(1000*forward, 3), timings)


def check_source():
    pairs = 0
    for a in range(7, 20, 2):
        X = 2**a
        table = bytearray(X//8)
        for first, second in half_sweep(X):
            pairs += 1
            for h in (first, second):
                assert h >= 0
                if h < len(table):
                    table[h] ^= 1
        assert table == reference(X, 16)
    print("Full Gaussian address pairs", pairs)


if __name__ == "__main__":
    ctx.threads = 1
    check_source()
    synthetic()
    totals = Counter()
    rng = Random(231655)
    prime = next(t for t in range(LENGTH+1, 2*LENGTH) if fmpz(t).is_prime())
    for a in range(9, 22, 2):
        run_case(a, 1, 7, prime, rng, None, totals)
    run_case(15, 1, 7, 55, rng, (0, 1, 5, 11, 10, 44), totals)
    run_case(17, 7, 17, 35, rng, (0, 5, 7, 15, 21, 29), totals)
    assert totals["negative"] and totals["found"]
    print("Checks", dict(totals))
