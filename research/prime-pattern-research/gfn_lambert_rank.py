"""Exact denominator and finite binary rank checks for the screened Lambert parity."""

from collections import Counter
from math import gcd, isqrt, prod

from flint import nmod_poly

from gfn_survival_product import totient
from quadratic_line_radius_strip_kernel import binary_rank
from structure import primes_through, progression_primes


Z = nmod_poly([0, 1], 2)


def pole_degree(terms):
    parity = Counter(d for b in terms for d in range(1, b+1) if b % d == 0)
    return sum(totient(d) for d, count in parity.items() if count % 2)


def polynomial_checks():
    checked = cancellations = 0
    for step in (4, 8, 16):
        for stop in range(1+step, 70, step):
            for wheel in (1, 3, 5, 15):
                terms = [b for b in range(1, stop+1, step) if gcd(b, wheel) == 1]
                predicted = pole_degree(terms)
                for shift in (0, 1, 6, 13):
                    stride = step << shift
                    # Keep 1+stride*(r+wheel*j) in a fixed unit class.
                    r = (step**4*pow(stride, -1, wheel)) % wheel
                    assert gcd(1+stride*r, wheel) == 1
                    top = nmod_poly([], 2)
                    bottom = nmod_poly([1], 2)
                    for b in terms:
                        first = -(1+stride*r)*pow(stride*wheel, -1, b) % b
                        term = Z**b+1
                        top = top*term+bottom*Z**first
                        bottom *= term
                    actual = bottom.degree()-top.gcd(bottom).degree()
                    assert actual == predicted
                    checked += 1
                    cancellations += actual < sum(terms)
    assert 0 < cancellations < checked
    print("Rational sums, reduced vs product degree", checked, cancellations)


def target_checks():
    targets = sections = passed = 0
    for power in (2, 4, 8, 16):
        step = 2*power
        for base in range(2, 44, 2):
            x = base**(power//2)
            if x > 4096:
                break
            n = x*x+1
            divisors = [a for a in range(1, x+1) if n % a == 0]
            assert all(a % step == 1 for a in divisors)
            count = len(divisors)
            passed += count % 2
            targets += 1
            stride = step
            while (n-1) % stride == 0:
                t = (n-1)//stride
                terms = range(1, x+1, step)
                assert sum(t % a == -pow(stride, -1, a) % a for a in terms) == count
                sections += 1
                stride *= 2
    print("Small GFN targets, sections, binary passes", targets, sections, passed)


def direct(n, step, x):
    # Enumerate pairs through sqrt(n), counting each eligible divisor at most once.
    root = isqrt(n)
    count = 0
    for d in range(1, root+1, step):
        q, rem = divmod(n, d)
        if not rem:
            count += (d <= x)+(d != q and q <= x)
    return count % 2, int(root*root == n and root % step == 1)


def block(step, stop, x, stride, wheel, width=None):
    assert step % 4 == 0 and stride % step == 0 and x*x % stride == 0
    assert gcd(x*x+1, wheel) == 1 and stop % step == 1
    terms = [b for b in range(1, stop+1, step) if gcd(b, wheel) == 1]
    degree = pole_degree(terms)
    if width is None:
        width = 1 << (degree*wheel-1).bit_length()
    assert degree*wheel <= width and stop+step <= x
    start = (stop*x-1)//stride+1
    end = ((stop+step)*x-1)//stride
    offset = -(-start//(width*width))*width*width
    assert offset+2*width*width-1 <= end
    matrices = []
    for at in (offset, offset+width*width):
        r = (x*x//stride-at) % wheel
        matrix, corrected = [], []
        spikes = 0
        for j in range(degree):
            true_row = periodic_row = 0
            for i in range(degree):
                t = at+r+wheel*i+width*wheel*j
                assert (t % width, t//width) == (r+wheel*i, at//width+wheel*j)
                n = 1+stride*t
                assert stop*x < n <= (stop+step)*x and (n-x*x-1) % wheel == 0
                bit, square = direct(n, step, x)
                periodic = sum(n % b == 0 for b in terms) % 2
                assert bit ^ square == periodic
                true_row |= bit << i
                periodic_row |= periodic << i
                spikes += square
            matrix.append(true_row)
            corrected.append(periodic_row)
        rank = binary_rank(matrix)
        assert binary_rank(corrected) == degree
        assert spikes or rank == degree
        matrices.append((spikes, rank))
    if 2*width*width <= isqrt(stop*x):
        assert sum(spikes for spikes, _ in matrices) <= 1
    return degree, matrices


def finite_checks():
    cases = cells = removed = extra = spaced = contaminated = 0
    for step in (4, 8):
        for stop in (1+step, 1+2*step, 1+3*step):
            for wheel in (1, 3, 5, 15):
                for h in (0, 1, 3):
                    stride = step << h
                    # The deepest stride divides x² but not x, and x is 1 modulo 5.
                    x = (1 << 16)+10*step
                    terms = [b for b in range(1, stop+1, step) if gcd(b, wheel) == 1]
                    width = 1 << (wheel*pole_degree(terms)-1).bit_length()
                    if 3*width*width > step*x//stride:
                        continue
                    degree, ranks = block(step, stop, x, stride, wheel)
                    spaced += 2*width*width <= isqrt(stop*x)
                    contaminated += all(spikes > 0 for spikes, _ in ranks)
                    cases += 1
                    cells += 2*degree*degree
                    removed += len(terms) < (stop-1)//step+1
                    extra += x % stride != 0
    assert 0 < removed < cases and 0 < extra < cases
    assert spaced and contaminated
    degree, ranks = block(4, 5, 3232, 64, 1, 4)
    assert degree == 4 and ranks == [(1, 3), (0, 4)]
    print("Blocks, entries, wheel cuts, nondividing strides", 2*cases, cells, removed, extra)
    print("Paired blocks, guaranteed spacing, both contaminated", cases, spaced, contaminated)
    print("One-spike control, clean control", ranks)


def physical():
    wheel = [*primes_through(5000)[1:], 12289, *progression_primes(1 << 24, 1 << 40)]
    bits = prod(wheel).bit_length()
    assert len(set(wheel)) == len(wheel) < 10000 and bits < 260300
    k, split = 20_400_000, 41_080_000
    x_floor = (332_192_807-1)//2
    stride_ceiling = 10*(1 << 23)
    # Log bounds only. Do not materialize the physical matrix or the candidate.
    assert 2*split+2 < 24+x_floor-stride_ceiling
    assert 2*(2*split+1) < x_floor
    assert k-25 > bits+1 and k+2 < 1 << 25
    assert 2*k+bits < split
    lower = (k-25-1-14)+(k-1-25)
    assert lower == 40_799_934
    print("Wheel primes, bits, log rank floor, split", len(wheel), bits, lower, split)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all rank checks")
    polynomial_checks()
    target_checks()
    finite_checks()
    physical()
