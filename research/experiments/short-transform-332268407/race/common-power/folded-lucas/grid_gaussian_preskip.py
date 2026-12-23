"""A shorter exact per-label Gaussian elliptic test with sparse point recovery."""

from math import gcd, lcm
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_gaussian_bitmap import BETA, BITS, NORMS, orientation, rotation_norm
from grid_gaussian_shared import double, plus, recurrence, start


def full_start(index, modulus):
    """Recover [index]P including its ordinate from two adjacent abscissas."""
    p, q = (fmpz(1), fmpz(0)), (fmpz(4), fmpz(1))
    for bit in bin(index)[2:]:
        mid = plus(p, q, modulus)
        if bit == "0":
            p, q = double(p, modulus), mid
        else:
            p, q = mid, double(q, modulus)
    x, z = p
    d, e = q
    zz = z * z % modulus
    multiplier = 4 * zz * e % modulus
    high = (x * ((x*x - zz) % modulus) + 60 * z * zz) % modulus
    slope = ((x - 4*z)**2 % modulus) * ((d*z + (x + 4*z)*e) % modulus)
    return x*multiplier % modulus, (high*e - slope) % modulus, z*multiplier % modulus


def shifted(point, count, modulus):
    """Compute [2^count] using two squares and one product per half-step."""
    x, y, z = point
    xx, zz = x*x % modulus, z*z % modulus
    initial = (xx - zz) % modulus
    u, v = initial, (xx + zz) % modulus
    product = fmpz(1)
    for _ in range(2 * count - 2):
        product = product * v % modulus
        vv = v*v % modulus
        u, v = vv, (2 * (u*u % modulus) - vv) % modulus
    scale = ((x * initial % modulus) * product << count) % modulus
    x2 = v * v % modulus
    z2 = (((z * scale % modulus) * product) << count) % modulus
    y2 = (y * v % modulus) * ((2 * u*u - x2) % modulus) % modulus
    return x2*scale % modulus, y2, z2*scale % modulus


def add(p, q, modulus):
    """Add points with distinct abscissas on y²=15(x³−x), in ordinary projective form."""
    x, y, z = p
    a, b, c = q
    left, right = x*c % modulus, a*z % modulus
    dx = (right - left) % modulus
    dy = (b*z - y*c) % modulus
    squares = 15 * dx*dx % modulus
    scale = squares * c % modulus
    out = ((dy*dy % modulus) * (z*c % modulus) - (left + right) * squares) % modulus
    high = (dy * ((x * scale - out) % modulus) - dx * (y * scale % modulus)) % modulus
    return out*dx % modulus, high, (z * scale % modulus)*dx % modulus


def times15(point, modulus):
    x, y, z = point
    return add(shifted(point, 4, modulus), (x, -y, z), modulus)


def rotate(point, root, modulus):
    x, y, z = point
    return -x % modulus, root*y % modulus, z


def gaussian_point(r, h, t, w, root, modulus, omit=None):
    """Build [W alpha]P from the eight possible seeds and the sign bits."""
    point = full_start(w, modulus)
    rotated = rotate(point, root, modulus)
    point = add(point, rotated, modulus)
    point = shifted(times15(point, modulus), h + 1, modulus)
    point = add(point, rotated, modulus)
    for j in range(r):
        if j == omit:
            continue
        sign = 1 if t & (1 << j) else -1
        value = shifted(times15(point, modulus), BITS << j, modulus)
        point = add(point, rotate(value, sign * root, modulus), modulus)
    return point


def valid(point, modulus):
    x, y, z = point
    return gcd(z, modulus) == 1 and (y*y*z - 15*x*(x*x - z*z)) % modulus == 0


def oriented_test(r, s, h, t, w, modulus, a, b):
    scale = w << s
    if gcd(scale * b, modulus) != 1:
        return False
    root = -(1 + scale * a) * pow(scale * b, -1, modulus) % modulus
    point = gaussian_point(r, h, t, w, root, modulus)
    x, _, z = point
    return valid(point, modulus) and recurrence(x, z, s, modulus) == 0


def factored_test(r, s, h, w, modulus):
    """Use the same recovery technique with the ordinary integer norm factors."""
    point = full_start(w * NORMS[h], modulus)
    for j in range(r):
        value = times15(times15(point, modulus), modulus)
        point = add(point, shifted(value, 2 * BITS << j, modulus), modulus)
    x, _, z = point
    return valid(point, modulus) and recurrence(x, z, s, modulus) == 0


def omission_checks(r, s, h, t, w, n, a, b):
    """Confirm both coordinates at a prime and try deleting scalar factors."""
    scale = w << s
    root = -(1 + scale * a) * pow(scale * b, -1, n) % n
    assert (root * root + 1) % n == 0
    x, y, z = gaussian_point(r, h, t, w, root, n)
    # Independently form [W a]P + [i][W b]P using two ordinary ladders.
    left = full_start(w * abs(a), n)
    right = full_start(w * abs(b), n)
    if a < 0:
        left = left[0], -left[1], left[2]
    check = add(left, rotate(right, root if b > 0 else -root, n), n)
    assert valid(check, n) and valid((x, y, z), n)
    assert (x * check[2] - z * check[0]) % n == 0
    assert (y * check[2] - z * check[1]) % n == 0

    def hit(point):
        assert valid(point, n)
        return recurrence(point[0], point[2], s, n) == 0

    no_wheel = hit(gaussian_point(r, h, t, 1, root, n))
    no_rotations = hit(gaussian_point(0, h, t, w, root, n))
    rotations = [j for j in range(r)
                 if hit(gaussian_point(r, h, t, w, root, n, omit=j))]
    factors = [q for q in (7, 11, 13, 17, 19)
               if hit(gaussian_point(r, h, t, w // q, root, n))]
    print("Prime (r,s,h,t), no W, no rotations, removable primes, removable rotations",
          (r, s, h, t), no_wheel, no_rotations, factors, rotations)


def controls():
    small = 323323
    tests = [(1, (71, 73, 79), small, range(8), range(2)),
             (2, (141, 143, 149), small, range(8), range(4)),
             (4, (551,), small, (0, 2, 4, 6), (0, 11)),
             (4, (1240,), int(fmpz.primorial_ui(521) // 30), (0, 7), (11,))]
    for r, shifts, w, seeds, positions in tests:
        c = rotation_norm(r)
        common = w * c * lcm(*NORMS)
        labels = []
        for s in shifts:
            scale = w << s
            assert scale**2 % 15 == 1 and s > BITS << (r - 1)
            for h in seeds:
                for t in positions:
                    a, b = orientation(r, h, t)
                    n = fmpz((1 + scale*a)**2 + (scale*b)**2)
                    assert n < ((1 << (s-1)) - 1)**4
                    if r <= 2:
                        prime = bool(n.is_prime())
                    else:
                        prime = recurrence(*start(common, n), s, n) == 0
                        assert prime == bool(n.is_probable_prime())
                    if prime and w == small:
                        omission_checks(r, s, h, t, w, n, a, b)
                    labels.append((s, h, t, n, a, b, prime))
        times = {}
        for method in ("common", "integer", "factored", "oriented"):
            samples = []
            for _ in range(2):
                begin = process_time()
                for s, h, t, n, a, b, prime in labels:
                    if method == "oriented":
                        decision = oriented_test(r, s, h, t, w, n, a, b)
                    elif method == "factored":
                        decision = factored_test(r, s, h, w, n)
                    else:
                        index = common if method == "common" else w * NORMS[h] * c
                        decision = recurrence(*start(index, n), s, n) == 0
                    assert decision == prime
                samples.append(process_time() - begin)
            times[method] = round(1000 * median(samples), 2)
        print("r, W bits, tests, primes and CPU milliseconds", r, w.bit_length(), len(labels),
              sum(v[-1] for v in labels), times)


def counts():
    wheel_bits, common_bits = 48_402_915, 117_609_164
    shift, tail = BITS * ((1 << 20) - 1), 4 * 83_090_433 - 6
    for name, bits, rotations in (("common", common_bits, 0),
                                   ("factored", wheel_bits, 2 * shift),
                                   ("oriented", wheel_bits, shift)):
        squares = 5 * bits + 4 * rotations + tail
        products = 6 * bits + 2 * rotations
        print(name, "leading square, product, and combined counts",
              squares, products, squares + products)


if __name__ == "__main__":
    ctx.threads = 1
    counts()
    controls()
