"""Complete singular strata and the exact 43-screen on the norm marker."""

from fractions import Fraction
from math import gcd, isqrt, lcm

from flint import fmpz

from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_hecke_nine import differences, hecke, reduce_row
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_primitive_orbits import tables
from structure import primes_through


def coefficients(b, limit):
    """XOR the complete square collapse with the sparse singular series."""
    H = 3**b
    size = (limit-2)//3
    base = euler_product(size, (1, 4, 8))
    bits = 0
    for u in range(H, isqrt(8*size+1)+1, 2*H):
        bits ^= base << ((u*u-1)//8)
    bits &= (1 << (size+1))-1
    unpack = [bytes((x >> i) & 1 for i in range(8)) for x in range(256)]
    packed = bits.to_bytes(size//8+1, "little")
    data = bytearray(limit+1)
    data[2::3] = b"".join(unpack[x] for x in packed)[:size+1]
    for z in range(1, isqrt(limit//2)+1, 2):
        if z % 3:
            data[2*z*z] ^= 1
    return data


def check_initial(data, b, bound):
    _, marks = tables(8*bound)
    H = 3**b
    checked = 0
    for n in range(2, bound+1, 3):
        total = 8*n
        odd = range(1, isqrt((total-1)//3)+1, 2)
        upper = sum(marks[total-3*u*u] for u in odd if u % H)
        assert data[n] == upper % 2
        checked += 1
    return checked


def recurrence(b, largest_index, largest_pivot):
    bound = 7*3**(2*b-1)
    limit = max(bound**2, 43*largest_index*largest_pivot)
    data = coefficients(b, limit)
    checked = check_initial(data, b, bound)
    outputs = range(2, bound+1, 3)
    indices = []
    pivots = {}
    for n in range(1, bound+1, 3):
        row = int.from_bytes(bytes(hecke(data, n, r) for r in outputs), "little")
        remainder, mask = reduce_row(row, pivots)
        if remainder:
            pivots[remainder & -remainder] = (remainder, mask ^ (1 << len(indices)))
            indices.append(n)

    positions = sorted((bit.bit_length()-1)//8 for bit in pivots)
    assert indices[-1] == largest_index and outputs[positions[-1]] == largest_pivot
    selected = sum(pivots)
    projected = {bit: (row & selected, mask) for bit, (row, mask) in pivots.items()}

    def element(n):
        vector = sum(hecke(data, n, outputs[i]) << (8*i) for i in positions)
        remainder, mask = reduce_row(vector & selected, projected)
        assert not remainder
        return mask

    assert all(element(n) == 1 << j for j, n in enumerate(indices))
    matrix = [element(43*n) ^ (element(n//43) if n % 43 == 0 else 0)
              for n in indices]
    first = 3**(b-1)
    values = dict(differences(matrix, 2*first+1))
    assert [j for j, v in values.items() if not v][:2] == [first, 2*first]
    assert values[2*first+1] == matrix[0]
    print("b, bound, rank, direct checks, first zero", b, bound, len(indices), checked, first)
    # Check exact-target counterexamples in every noncancelling valuation class.
    modulus = 9**b
    period = lcm(2*first, modulus//3)
    assert pow(43, period, modulus) == 1
    failures = []
    for k in range(1, period+1):
        if k % first == 0:
            continue
        operator = values[k % (2*first)]
        residue = pow(8*pow(43, k, modulus), -1, modulus)
        for m in range(residue, limit//largest_index+1, modulus):
            if m % 43 == 0:
                continue
            bit = sum(hecke(data, n, m) for i, n in enumerate(indices) if operator >> i & 1)
            if bit % 2:
                failures.append(m)
                break
        else:
            raise AssertionError((b, k, "no actual target witness in table"))
    print("period, nonzero target classes, largest witness m",
          period, len(failures), max(failures, default=0))


def divisor_mark(n):
    return int(fmpz(n).divisor_sigma(0))//2 % 2


def smaller_target(b, k):
    """Use the actual N=1 mod 9^b, at the previous depth's screen."""
    modulus = 9**b
    H = 3**b
    for i in range(8):
        m = pow(8*43**k, -1, modulus) + i*modulus
        if m % 43 == 0:
            continue
        A = 8*m*43**k
        labels = [A-3*u*u for u in range(H, isqrt((A-1)//3)+1, 2*H) if u % 43]
        assert all(n % modulus == 1 for n in labels)
        count = sum(map(divisor_mark, labels))
        print("target b, k, m, positions, marks", b, k, m, len(labels), count)
        if count % 2:
            break
    else:
        raise AssertionError("no target counterexample")


def next_row(m):
    """At b=4, classify odd t=u/81 by the first small divisor or a rough test."""
    A = 8*m*43**9
    step = 3**9
    assert A % 24 == 16 and m % 43
    length = (isqrt((A-1)//step)+1)//2
    assigned = bytearray(length)
    bound = int(A**(1/3))+1
    assert bound**3 > A
    marked = bytearray(length)
    for q in primes_through(bound)[2:]:
        if q == 43:
            continue
        residue = A*pow(step, -1, q) % q
        if pow(residue, (q-1)//2, q) == q-1:
            continue
        root = int(fmpz(residue).sqrtmod(q))
        for sign in {root, -root}:
            start = (sign-1)*((q+1)//2) % q
            for i in range(start, length, q):
                if assigned[i]:
                    continue
                assigned[i] = 1
                t = 2*i+1
                if t % 43:
                    n = A-step*t*t
                    other = n//q
                    assert q*other == n
                    marked[i] = (int(isqrt(other)**2 == other) if other % q
                                 else divisor_mark(n))
    for i in range(length):
        t = 2*i+1
        if not assigned[i] and t % 43:
            marked[i] = int(fmpz(A-step*t*t).is_prime())
    for i in range(0, length, max(1, length//256)):
        t = 2*i+1
        assert marked[i] == (divisor_mark(A-step*t*t) if t % 43 else 0)
    positions = length - (length+21)//43
    print("b=4, k=9, m, positions, marks, A mod 6561", m, positions, sum(marked), A % 6561)
    return sum(marked) % 2


def large_witness():
    b = 34_931_722
    shift = pow(3, 2*b+1, 43**10)
    candidate = (-shift) % 43**9
    candidate += (13-candidate)*pow(43**9, -1, 24) % 24 * 43**9
    while (shift+candidate) % 43**10 == 0 or not fmpz(candidate).is_prime():
        candidate += 24*43**9
    assert candidate % 24 == 13 and (shift+candidate) % 43**9 == 0
    assert candidate.bit_length() < 100 and gcd(43, candidate) == 1
    print("singleton b, prime N", b, candidate)
    # At the actual target A=1+h*9^b and h=7 mod8.
    h = -pow(pow(9, b, 43**9), -1, 43**9) % 43**9
    h += ((7-h)*pow(43**9, -1, 8) % 8) * 43**9
    if (1+h*pow(9, b, 43**10)) % 43**10 == 0:
        h += 8*43**9
    assert h % 8 == 7 and (1+h*pow(9, b, 43**9)) % 43**9 == 0
    odd = (isqrt(h//3)+1)//2
    print("minimum actual h, positions", h, odd-(odd+21)//43)


def singleton_bounds():
    l2, u2 = log_bounds(Fraction(2))
    l3, u3 = log_bounds(Fraction(3))
    l43, u43 = log_bounds(Fraction(43, 32))
    b = 34_931_722
    lower = ((b-2)*l3-u2)/(5*u2+u43)
    upper = ((b-2)*u3-l2)/(5*l2+l43)
    assert int(lower) == int(upper)
    print("last 43 valuation excluded by 13 z^2 construction", int(lower))
    assert 3**34 > 18*43**9
    for k in (1, 3, 9):
        H = 3**34
        root = 2*H*pow(13, -1, 43) % 43
        for j in range(1, k):
            digit = -(13*root**2+3*H**2)//43**j * pow(26*root, -1, 43) % 43
            root += digit*43**j
        z = root + ((1-root)*pow(43**k, -1, 6) % 6)*43**k
        choices = range(z, z+18*43**k, 6*43**k)
        assert all(0 < t < H and (3*H*H+13*t*t) % 43**k == 0 for t in choices)
        assert any(t % 13 and (3*H*H+13*t*t) % 43**(k+1) for t in choices)

    p = 51_200_101
    assert fmpz(p).is_prime() and p > 2**24
    assert p % 49 == p % 43 == p % 3 == 1 and p % 16 == 5
    assert p*10**2 % 49 == 2 and (p*13**2+3) % 43 == 0
    assert 104_795_164*l3/u2 > 166_096_405
    assert 69_863_444*u3/l2 < 110_730_939
    # The wheel upper bound is the existing first-moment bound.
    modulus_bits = 3+110_730_939+p.bit_length()+2*24_286_631+(43**8).bit_length()
    assert modulus_bits == 159_304_274
    assert Fraction(79, 100)**2 < Fraction(63, 100)
    assert Fraction(73, 100)**2 > Fraction(52, 100)
    assert Fraction(6, 100)**2 * 2**36 > p
    print("strict lower exponent for in-band choices", 166_096_405-18-modulus_bits-1)


if __name__ == "__main__":
    recurrence(1, 4, 5)
    recurrence(2, 28, 44)
    recurrence(3, 244, 395)
    smaller_target(2, 1)
    smaller_target(3, 3)
    smaller_target(4, 3)
    large_witness()
    singleton_bounds()
    for m in (2, 5, 8):
        if next_row(m):
            break
    else:
        raise AssertionError("no depth-four counterexample")
