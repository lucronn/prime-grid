"""Projective Euler checkpoints on the two-list grid and exact lift bounds."""
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz, fmpz_mat

from grid_parallel_sqjointclosed import norm_positions
from grid_parallel_sqjointtorus import BOUND, GENERATORS

# (degree, coefficient height bits, maximum shift, covering (m,d) pairs)
WINDOWS = (
    (1, 12_000_000, 332_192_818, ((0, 1), (1, 2), (1, 1), (3, 2), (2, 1))),
    (1, 17_800_000, 166_096_409, ((0, 1), (1, 2), (1, 1))),
    (2, 1_700_000, 166_096_409,
     ((0, 1), (1, 4), (1, 3), (1, 2), (3, 5), (2, 3), (3, 4), (1, 1))),
)


def target():
    length = prod(x*x+2*y*y for x, y in GENERATORS)
    wheel = fmpz.primorial_ui(BOUND)//6
    scale_bits = length.bit_length()+wheel.bit_length()
    a = 166_096_409-scale_bits
    assert length % 7 and wheel % 7 == 0 and wheel % 49
    assert (scale_bits, a) == (11_537_412, 154_558_997)
    assert 2*(a+scale_bits-2)-2 == 332_192_812
    for degree, height, cap, pairs in WINDOWS:
        next_shift = 0
        ranges = []
        for m, d in pairs:
            assert gcd(m, d) == 1
            maximum = (332_192_812-2*d-4*d*height)//(4*degree)
            assert m*scale_bits <= maximum
            low = (m*(a+scale_bits)-maximum+d-1)//d
            high = (m*a+maximum)//d
            assert low <= next_shift <= high
            for b in (low, high):
                bound = max(m*scale_bits + max(m*a-d*b, 0), d*b-m*a)
                assert 2*d+4*d*height+4*degree*bound <= 332_192_812
            next_shift = high+1
            ranges.append((low, high))
        assert next_shift > cap
        print("Degree, coefficient bits, last requested shift, ranges", degree, height, cap, ranges)


def euler(data):
    return [pow(fmpz(3), (n-1)//2, n) == n-1 for n, x, y in data]


def quarter(data):
    out = []
    for n, x, y in data:
        sign = 1 if y % 3 == 1 else -1
        out.append((y*pow(fmpz(3), (n-1)//4, n)-sign*x) % n == 0)
    return out


def multiply(first, second):
    x, y = first
    u, v = second
    return x*u-y*v, x*v+y*u


def gaussian_gcd(first, second):
    while second != (0, 0):
        x, y = first
        u, v = second
        norm = u*u + v*v
        a = (x*u+y*v+norm//2)//norm
        b = (y*u-x*v+norm//2)//norm
        first, second = second, (x-a*u+b*v, y-a*v-b*u)
    return first


def aggregate(batch, scale, length, norm_first):
    """Oriented product computed over one shared integer modulus."""
    gamma = (1, 0)
    for n, x, y, j, v in batch:
        gamma = multiply(gamma, (x, -y))
    modulus = gamma[0]**2+gamma[1]**2
    r = pow(fmpz(3), scale//2, modulus)
    s = pow(r, scale//2, modulus)
    total = (1, 0)
    for n, x, y, j, v in batch:
        sign = 1 if y % 3 == 1 else -1
        high = pow(s, length**2-j**2, modulus)
        low = pow(r, abs(j), modulus)
        factor = (high, -sign*low) if j >= 0 else (high*low % modulus, -sign)
        u, w = multiply(total, factor)
        total = u % modulus, w % modulus
    if norm_first:
        rational = modulus.gcd(total[0]**2+total[1]**2)
        if rational == 1:
            return 1, 0
        total = rational, 0
    divisor = gaussian_gcd(gamma, total)
    for unit in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        u, w = multiply(divisor, unit)
        if u % scale == 1 and w % scale == 0:
            return u, w
    raise ArithmeticError("No primary normalization")


def check_batches(groups):
    batches = shared = mixed = doubles = 0
    start = process_time()
    elapsed = [0, 0]
    individual = 0
    labels = 0
    for scale, length, records in groups:
        # Process every other address first.
        ordered = records[::2]+records[1::2]
        samples = [ordered[i:i+7] for i in range(0, len(ordered), 7)]
        positives = [row for row in records if row[0].is_prime()]
        if len(positives) >= 2:
            samples.append(positives[:2]+[row for row in records if not row[0].is_prime()][:3])
        for batch in samples:
            labels += len(batch)
            began = process_time()
            direct = quarter([(n, x, y) for n, x, y, j, v in batch])
            individual += process_time()-began
            outputs = []
            for norm_first in (False, True) if batches % 2 else (True, False):
                began = process_time()
                outputs.append(aggregate(batch, scale, length, norm_first))
                elapsed[norm_first] += process_time()-began
            result = outputs[0]
            expected = (1, 0)
            prefix = fmpz(1)
            overlap = False
            prime_rows = []
            for n, x, y, j, v in batch:
                overlap |= prefix.gcd(n) > 1
                prefix *= n
                if n.is_prime():
                    expected = multiply(expected, (x, -y))
                    prime_rows.append((j, v))
            assert result == outputs[1] == expected and sum(direct) == len(prime_rows)
            a = (1-result[0])//scale % scale
            a = int((a+scale//2) % scale-scale//2)
            b = int(-result[1]//scale % scale)
            assert a == sum(j for j, v in prime_rows) and b == sum(v for j, v in prime_rows)
            if len(prime_rows) == 2:
                norm = 2*a*a+b*b
                gap = isqrt(b*b*(4*length**2-norm)//(2*norm))
                assert [(a-gap)//2, (a+gap)//2] == sorted(j for j, v in prime_rows)
                doubles += 1
            batches += 1
            shared += overlap
            mixed += overlap and bool(prime_rows)
    assert (batches, shared, mixed, doubles) == (295, 155, 20, 17)
    print("Batches, shared, mixed, two-prime decodes, visits",
          batches, shared, mixed, doubles, labels)
    print("Individual, Gaussian gcd, norm first, total CPU",
          individual, *elapsed, process_time()-start)


def projective_norm(n, root, i, sign):
    """Reconstruct U/V at a supplied eighth-root checkpoint."""
    basis = fmpz_mat([[n, 0, 0, 0], [-i, 1, 0, 0], [root, 0, 1, 0],
                      [root*i % n, 0, 0, 1]])
    rows = basis.lll().tolist()
    u, v, r, s = map(int, min(rows, key=lambda row: sum(x*x for x in row)))
    assert (r+i*s) % n and (u+i*v-root*(r+i*s)) % n == 0
    real = u*u-v*v + sign*2*r*s
    imag = 2*u*v - sign*(r*r-s*s)
    norm = real*real + imag*imag
    size = u*u+v*v+r*r+s*s
    assert norm and norm % n == 0 and norm <= size**2
    return size**2/n, norm//n


def resultant_norm(first, second):
    """Gaussian Sylvester matrix as a real integer block matrix."""
    size = len(first)+len(second)-2
    rows = []
    for coefficients in (first, second):
        for start in range(size-len(coefficients)+1):
            row = [(0, 0)]*size
            row[start:start+len(coefficients)] = coefficients
            rows.append(row)
    real = [[x for x, y in row] for row in rows]
    imag = [[y for x, y in row] for row in rows]
    block = [a+[-y for y in b] for a, b in zip(real, imag, strict=True)]
    block.extend(b+a for a, b in zip(real, imag, strict=True))
    return int(fmpz_mat(block).det())


def gaussian_power(x, y, exponent):
    real, imag = 1, 0
    for _ in range(exponent):
        real, imag = real*x-imag*y, real*y+imag*x
    return real, imag


def check_lift(n, z, sign, j, v, wheel, a, m, d, b):
    """Build an actual affine representation and test the determinant inequality."""
    w = 1 << b
    basis = fmpz_mat([[n, 0, 0, 0], [-w % n, 1, 0, 0], [z, 0, 1, 0],
                      [z*w % n, 0, 0, 1]])
    rows = [tuple(map(int, row)) for row in basis.lll().tolist()]
    u, t, r, s = next(row for row in rows if (row[2]+row[3]*w) % n)
    assert (u+t*w-z*(r+s*w)) % n == 0
    height = max(abs(u)+abs(t), abs(r)+abs(s))
    c, e = gaussian_power(wheel*j, wheel*v, m)
    c <<= max(m*a-d*b, 0)
    e <<= max(m*a-d*b, 0)
    right = 1 << max(d*b-m*a, 0)
    first = [(-right, 0)] + [(0, 0)]*(d-1) + [(c, e)]
    second = [(u*u, -sign*r*r), (2*u*t, -sign*2*r*s), (t*t, -sign*s*s)]
    norm = resultant_norm(first, second)
    assert norm and norm % n == 0
    assert norm <= (2*height**2)**(2*d)*max(c*c+e*e, right*right)**2


def reduced():
    data = []
    cases = []
    groups = []
    for size in (2, 3, 4, 5):
        length, positions = norm_positions(GENERATORS[:size])
        for wheel in (35, 5005):
            for a in (72, 96, 128):
                if (wheel*length+1)**2 >= 1 << a:
                    continue
                scale = fmpz(wheel) << a
                records = []
                for j, v in positions:
                    x, y = 1-scale*j, scale*v
                    n = x*x+y*y
                    assert n % 24 == 17 and (j*j+v*v) % 7
                    data.append((n, x, y))
                    cases.append((a, wheel, j, v))
                    records.append((n, x, y, j, v))
                groups.append((scale, length, records))
    reference = [bool(n.is_prime()) for n, x, y in data]
    assert (len(data), sum(reference), sum(x.gcd(y) > 1 for n, x, y in data)) == (1917, 52, 18)
    times = {euler: [], quarter: []}
    for order in ((euler, quarter), (quarter, euler))*2:
        for method in order:
            start = process_time()
            output = method(data)
            times[method].append(process_time()-start)
            assert output == reference
    print("Labels, primes, nonprimitive", len(data), sum(reference),
          sum(x.gcd(y) > 1 for n, x, y in data))
    print("Median Euler and signed quarter CPU", median(times[euler]), median(times[quarter]))

    ratios = []
    quotients = []
    signs = []
    determinants = 0
    start = process_time()
    for prime, (n, x, y), case in zip(reference, data, cases, strict=True):
        if not prime:
            continue
        n, x, y = int(n), int(x), int(y)
        i = x*pow(y, -1, n) % n
        z = pow(3, (n-1)//8, n)
        sign = 1 if y % 3 == 1 else -1
        assert z*z % n == sign*i % n and pow(z, 4, n) == n-1
        ratio, quotient = projective_norm(n, z, i, sign)
        ratios.append(ratio)
        quotients.append(quotient)
        signs.append(sign)
        a, wheel, j, v = case
        for m, d in sorted({pair for _, _, _, pairs in WINDOWS for pair in pairs}):
            for b in ((m*a-a//7)//d, (m*a+a//7)//d):
                if b >= 0:
                    check_lift(n, z, sign, j, v, wheel, a, m, d, b)
                    determinants += 1
    print("Positive signs, smallest and largest S²/N, norm quotients",
          signs.count(1), min(ratios), max(ratios), sorted(set(quotients)))
    assert signs.count(1) == 27 and set(quotients) == {1} and determinants == 988
    print("Determinants checked, checkpoint and reconstruction CPU",
          determinants, process_time()-start)
    check_batches(groups)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    target()
    reduced()
    print("CPU seconds", process_time()-started)
