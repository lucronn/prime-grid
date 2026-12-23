"""Fixed-start dyadic seeds, two linear lifts and exact shell recovery."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt
from time import process_time

from quadratic_gaussian import bilinear
from quadratic_reverse import norm
from quadratic_section import signed_index
from quadratic_single_bounds import LIVE, M, N, U_BITS, V_BITS
from quadratic_theta_block import theta
from root_scale_lattice import exact, reduce_basis


def seeds(h):
    """Lift only the two free digits at each level."""
    if h == 8:
        for b, c in product((3, 7), (2, 6)):
            yield (1, b, c, 10-b)
        return
    half = h//2
    for previous in seeds(half):
        a, b, c, d = previous
        q_bit = (norm(previous)+1)//h % 2
        z_bit = bilinear(previous)//half % 2
        for s, t in product((0, 1), repeat=2):
            # The two parity rows are (1,1,0,1) and (0,1,0,1).
            bits = q_bit ^ z_bit, t ^ z_bit, s, t
            point = tuple(x+half*y for x, y in zip((a, b, c, d), bits))
            assert (norm(point)+1) % (2*h) == bilinear(point) % h == 0
            yield point


def gradient(r):
    a, b, c, d = r
    return (b-d, a+c, b+d, c-a)


def prepare(r, h, counts):
    a, b, c, d = r
    u, v, w, x = gradient(r)
    scale = pow(a*v-b*u, -1, h)

    def solve(first, second):
        return ((v*first-b*second)*scale % (h//2), (a*second-u*first)*scale % h)

    rows = [(h//2, 0, 0, 0), (0, h, 0, 0),
            (*solve(-c, -w), 1, 0), (*solve(-d, -x), 0, 1)]
    basis, det, coeff = reduce_basis(rows, counts)
    assert det[-1] == (h*h//2)**2
    counts["basis reductions"] += 1
    return solve, basis, det, coeff


def affine_ball(r, h, target, z, prepared, counts):
    """Enumerate λ=r+ht in the closed ball. Reuse the basis across slopes."""
    solve, basis, det, coeff = prepared
    first, second = solve(exact(target-norm(r), 2*h), exact(z-bilinear(r), h))
    start = (r[0]+h*first, r[1]+h*second, r[2], r[3])
    offsets = []
    for i, row in enumerate(basis):
        dot = sum(a*b for a, b in zip(row, start))
        for j in range(i):
            dot = exact(det[j+1]*dot-coeff[i][j]*offsets[j], det[j])
        offsets.append(dot)

    coordinates = [0]*4

    def visit(i, slack):
        counts["nodes"] += 1
        if i < 0:
            yield tuple(x+h*sum(row[j]*k for row, k in zip(basis, coordinates))
                        for j, x in enumerate(start))
            return
        offset = offsets[i]+h*sum(coeff[j][i]*coordinates[j] for j in range(i+1, 4))
        radius = isqrt(slack*det[i])
        step = h*det[i+1]
        low = -((radius+offset)//step)
        high = (radius-offset)//step
        for k in range(low, high+1):
            coordinates[i] = k
            used = step*k+offset
            remaining = exact(slack*det[i]-used*used, det[i+1])
            yield from visit(i-1, remaining)

    yield from visit(3, target*det[-1])


def square_pair(point):
    a, b, c, d = point
    return abs(2*(a*a+c*c)-norm(point)), abs((a*(b+d)-c*(b-d))//2)


def direct_ball(r, h, size, target, counts):
    allowed = defaultdict(list)
    circles = Counter()
    for t in product(range(-size, size), repeat=4):
        counts["box trials"] += 1
        point = tuple(a+h*b for a, b in zip(r, t))
        q = norm(point)
        if q == target:
            circles[point[1], point[3]] += 1
        if q <= target and (q-target) % (h*h) == 0:
            allowed[bilinear(point) % (h*h)].append(point)
    assert max(circles.values(), default=0) <= 2
    counts["populated circles"] += len(circles)
    return allowed


def block(size):
    h = 8*size**2
    target = h*h*max(1, 3*size*size//4)-1
    step = h*max(1, (isqrt(target*target//288)+h//2)//h)
    zs = [step*(1+4*signed_index(m)) for m in range(1, isqrt((target*target-1)//2)//step+1, 2)
          if gcd(target, step*m) == 1]
    if size == 2:
        zs.append(800)  # Two canonical points at the same seed.
    return h, target, zs


def replay(size):
    h, target, zs = block(size)
    counts = Counter()
    recovered = defaultdict(list)
    start = process_time()
    for r in seeds(h):
        prepared = prepare(r, h, counts)
        reference = direct_ball(r, h, size, target, counts) if size <= 2 else None
        for z in zs:
            values = list(affine_ball(r, h, target, z, prepared, counts))
            counts["translations"] += 1
            counts["empty"] += not values
            counts["ball points"] += len(values)
            if reference is not None:
                assert sorted(values) == sorted(reference[z % (h*h)])
            hits = []
            for point in values:
                q, d = norm(point), bilinear(point)
                assert q <= target and (q-target) % (h*h) == (d-z) % (h*h) == 0
                if q == target and d == z:
                    hits.append(square_pair(point))
            assert len(hits) <= 2
            counts["representations"] += len(hits)
            counts["double seeds"] += len(hits) == 2
            recovered[z].extend(hits)
    elapsed = process_time()-start
    assert counts["basis reductions"] == h*h//16
    start = process_time()
    for z in zs:
        assert sorted(recovered[z]) == sorted(theta(target*target-2*z*z))
    direct = process_time()-start
    if size == 2:
        assert sorted(recovered[800]) == [(1653, 823), (2421, 535)]
        assert counts["double seeds"] > 0
    print("T, A, signed values, counts, CPU with checks, oracle", size, target, zs,
          dict(counts), elapsed, direct)


def finite_bounds():
    log_h = M//2
    log_t = N//2-log_h
    assert log_h == 2*log_t+3 and N == 2*(log_h+log_t)
    # R²=4A/h² ≤ (3+2^-28) T², and T exceeds 2^100.
    j_bound = log_t+1
    upper = Q(4, 3)*(3+Q(1, 2**28))**2+Q(16*8, 2**100)
    upper += Q((24*(j_bound+1)+64+22)*4, 2**200)
    skew = 1+Q(22**2, 8*7**2)*upper
    assert skew < 16
    ratio = 5*Q(1)
    for alpha in (1, Q(14143, 10000), 2, Q(28285, 10000)):
        ratio *= 1+4*alpha
    assert ratio < 18_450
    # Counting dyadic bands for the same-seed collision bound.
    assert 8*32*5**4*Q(64, 10)**4 < 2**29 and 2*N < 2**29
    assert U_BITS+V_BITS-5 == 141_096_327
    partial = 47_774_176
    exponents = [58+2*N-4*k-(U_BITS+V_BITS-5) for k in (partial, log_h)]
    assert max(exponents) < -100
    assert Q(100004, 100000)*LIVE/2**25+Q(1, 2**100) < Q(398, 1000)
    # The signed determinant intervals are disjoint across distinct slopes.
    assert 2*LIVE*16*LIVE < 3*2**55
    assert 24_659_582+100 < log_t
    seed_bits = 4+2*log_t+8-1_031_727
    assert seed_bits == 54_333_757 and V_BITS-seed_bits-1 == 31_397_133
    print("log h/T, uniform-seed mean ball and node caps, collision exponents",
          log_h, log_t, float(skew), float(skew*ratio), exponents)


def wheel_controls():
    checks = 0
    for p in (7, 17, 23, 31, 41, 47):
        by_pair = defaultdict(set)
        for b, d in product(range(p), repeat=2):
            if (b+d) % p:
                slope = -(b-d)*pow(b+d, -1, p) % p
                rows = ((a, a*slope % p) for a in range(p))
            elif b:
                rows = ((0, c) for c in range(p))
            else:
                rows = product(range(p), repeat=2)
            by_pair[b, d] = {(a*a+b*b+c*c+d*d) % p for a, c in rows}
        squares = {x*x % p for x in range(p)}
        chi = 1 if p % 4 == 1 else -1
        for target in range(1, p):
            possible = 0
            for b, d in product(range(p), repeat=2):
                q = (b*b+d*d) % p
                match = (target*pow(q, -1, p)-1) % p in squares if q else b == d == 0
                assert match == (target in by_pair[b, d])
                possible += match
                checks += 1
            assert possible == 1+(p-chi)**2//2
    print("Projected wheel comparisons", checks)


if __name__ == "__main__":
    finite_bounds()
    wheel_controls()
    for size in (1, 2, 4):
        replay(size)
