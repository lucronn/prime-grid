"""One angular sweep for the integer square multipliers of the Prime Grid."""
from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz, fmpz_mat

from grid_parallel_squarelift import M, START, smooth_constant
from rational_roots import convergents


def plane_at(i, H, B, J, scaled_root):
    """Return a primitive normal with ax+by=cj for all points in one bin."""
    h1, h2, q = H*H-i*i, 2*H*i, H*H+i*i
    scale = 32*B*J*q
    transverse = 16*B*B*J
    lattice = fmpz_mat([[4*h1, -transverse*h2, scaled_root*h1],
                        [4*h2, transverse*h1, scaled_root*h2],
                        [0, 0, scale*J]])
    basis, transform = lattice.lll(transform=True, gram="exact")
    assert sum(abs(basis[0, k]) for k in range(3)) < scale
    a, b, z = (int(transform[0, k]) for k in range(3))
    assert gcd(a, b, z) == 1 and (a or b)
    return (a, b, -z) if (a, b) > (0, 0) else (-a, -b, z)


def on_plane(D, J, plane):
    """Find all ordered positive points in the band, including imprimitive ones."""
    a, b, c = plane
    g = gcd(a, b)
    T = J//g
    if not T:
        return set()
    p, q = a//g, b//g
    if q:
        r = c*pow(p, -1, abs(q)) % abs(q)
        s = (c-p*r)//q
    else:
        r, s = c//p, 0
    d, e, f = p*p+q*q, r*q-s*p, r*r+s*s-D*g*g
    delta = e*e-d*f
    if not delta:
        return set()

    Q = 4*T*T
    offset = isqrt(Q*Q*max(delta, 0))+1
    points = set()
    for sign in (-1, 1):
        for v, t in convergents(-Q*e+sign*offset, Q*d):
            if t > T:
                break
            j = g*t
            if 2*j <= J or d*v*v+2*e*v*t+f*t*t != 1:
                continue
            x, y = r*t+q*v, s*t-p*v
            if x > y > 0:
                assert a*x+b*y == c*j and x*x+y*y == 1+D*j*j
                points.add((j, x, y))
    return points


def sweep(D, J):
    """Cache repeated planes for the reduced runs. Use one set for all directions."""
    B = int(fmpz(D-1).root(6))+1
    assert B >= 5 and isqrt(D)**2 != D and J > 0
    H = 2*B*B*J
    scaled_root = isqrt((32*B*J*J)**2*D)
    planes, points = set(), set()
    for i in range(H//2+1):
        plane = plane_at(i, H, B, J, scaled_root)
        if plane not in planes:
            planes.add(plane)
            points.update(on_plane(D, J, plane))
    return H//2+1, len(planes), points


def enumerate_points(D, J):
    """Independent exhaustive check on the full band before label restrictions."""
    out = set()
    for j in range(J//2+1, J+1):
        n = 1+D*j*j
        for y in range(1, isqrt((n-1)//2)+1):
            x = isqrt(n-y*y)
            if x*x+y*y == n:
                out.add((j, x, y))
    return out


def check_solver():
    # Construct planes through known solutions without relying on LLL.
    cases = Counter()
    for D in (2, 3, 5, 7, 8, 11, 12, 15, 17, 23, 24, 26, 31, 32, 41):
        truth = enumerate_points(D, 20)
        planes = set()
        for j, x, y in truth:
            for a in range(-18, 19):
                for b in range(-18, 19):
                    c, rem = divmod(a*x+b*y, j)
                    if not rem and gcd(a, b, c) == 1:
                        planes.add((a, b, c))
        for a, b, c in planes:
            expected = {(j,x,y) for j,x,y in truth if a*x+b*y == c*j}
            assert on_plane(D, 20, (a,b,c)) == expected
            delta = D*(a*a+b*b)-c*c
            cases["positive" if delta > 0 else "negative"] += 1
            cases["axial"] += int(a*b == 0)
            cases["multiple"] += int(len(expected) > 1)
    assert cases["positive"] and cases["negative"] and cases["axial"]
    # Delta=0 has no points when D is nonsquare.
    assert on_plane(2, 20, (1, 1, 2)) == set()
    print("Independent plane controls", dict(cases))


def check_band(h, m, J):
    D = h << m
    indices = [j for j in range(J//2+1, J+1) if gcd(j,6) == 1]
    assert all((1+D*j*j)%24 == 17 for j in indices)
    start = process_time()
    cells, planes, points = sweep(D, J)
    counts = Counter(j for j, x, y in points)
    singletons = {j for j, x, y in points if counts[j] == 1 and gcd(x,y) == 1}
    flags = singletons.intersection(indices)
    elapsed = process_time()-start

    assert points == enumerate_points(D, J)
    primitive = Counter(j for j, x, y in points if gcd(x,y) == 1)
    assert flags == {j for j in indices if primitive[j]%2}
    assert flags == {j for j in indices if fmpz(1+D*j*j).is_prime()}

    def trial_prime(n):
        return all(n % t for t in range(3, isqrt(n)+1, 2))

    assert flags == {j for j in indices if trial_prime(1+D*j*j)}
    proth = {j for j in indices if h*j*j < 1 << m}
    repeats = 1000
    start = process_time()
    for _ in range(repeats):
        euler = {j for j in indices if pow(3, D*j*j//2, 1+D*j*j) == D*j*j}
    power_time = (process_time()-start)/repeats
    assert flags <= euler and (euler-flags).isdisjoint(proth)
    print("D J directions distinct_planes points labels primes Proth sweep_s power_s",
          D, J, cells, planes, len(points), len(indices), len(flags), len(proth),
          round(elapsed, 6), round(power_time, 8))


def target_check():
    q = 2_000_039
    assert fmpz(q).is_prime()
    L = fmpz.primorial_ui(START)//6*smooth_constant()
    u = pow(2, M, q)*int(L%q)**2 % q
    residue = u*(1+144*u) % q
    assert residue == 99042 and pow(residue, (q-1)//2, q) == q-1
    # D exceeds 2^low. Compare full-band directions with separate Farey sweeps.
    low, band_bits = 332_192_811, 33
    top_count = 662_388_488-386_203_538
    top_limit = 694_031_743-386_203_538
    assert low%3 == 0
    exponent = low//3+band_bits
    cover_floor = (low+2*(band_bits-1))//3-7
    assert exponent == 110_730_970 and cover_floor == 110_730_951
    # Rational outward bounds for the separate Farey vs shared direction counts.
    assert 1588**3 > 4*1000**3
    assert top_count*999**2 > 20_000*4*1003*1588*2048
    assert top_limit*376*1001**2 < 57_000*1000**3*2048
    print("Non-square witness q, D mod q", q, residue)
    print("Top labels at least, log2 directions above, cover floor above",
          top_count, exponent, cover_floor)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    target_check()
    check_solver()
    for case in [(7,10,32), (13,10,64), (7,14,32), (7,14,128), (7,16,64),
                 (7,18,128)]:
        check_band(*case)
