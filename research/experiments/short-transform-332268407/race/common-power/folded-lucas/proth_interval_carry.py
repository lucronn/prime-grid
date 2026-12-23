"""A fixed rational binomial for the grid and the shared Proth interval."""
from math import gcd, lcm
from time import process_time

from flint import arb, ctx, fmpz

from grid_proth_diagonal import CENTER, STRIDE, diagonal
from proth_binary_interval import LIMIT, POWER, offset
from proth_interval_kummer import binomial, decode, weight


def log3_floor(x):
    k = 0
    while 3**(k+1) <= x:
        k += 1
    return k


def reduced(n, k, r, d, inverse):
    """Return the finite binomial arguments after removing the initial zero trits."""
    size = 3**(k+3*r-3)
    assert n < 3**k and size < d*n
    h = (1-2*n)*inverse*size % (d*n)
    t, rem = divmod(h+size, d)
    assert rem == 0 and 0 < t < 2*n
    top = -t*pow(n, -1, size) % size
    index = (3**(k+r-1)-1)*3**(r-1)
    return top, index


def valuation(n, j):
    """Kummer's rule by successive divisions, including carries across ties."""
    if j > n:
        return float("inf")
    other = n-j
    value = 0
    while n:
        n //= 3
        j //= 3
        other //= 3
        value += n-j-other
    return value


def raw(n, e, k, r, d):
    """Literal product of the rational binomial, cancelling powers of three."""
    index = 3**(e-r+1)-3**(e-k-2*r+2)
    modulus = 3**r
    exponent, num, den = 0, 1, 1
    for j in range(index):
        u = 2*n-1-j*d*n
        v = (j+1)*d*n
        while u % 3 == 0:
            u //= 3
            exponent += 1
        while v % 3 == 0:
            v //= 3
            exponent -= 1
        num = num*u % modulus
        den = den*v % modulus
    assert exponent >= 0
    return 3**exponent*num*pow(den, -1, modulus) % modulus


def direct_examples():
    # Small instances of the congruence, including both signs at each precision.
    examples = [(5, 5, 1, 26), (5, 6, 1, 16), (5, 8, 2, 728),
                (7, 9, 2, 2810), (5, 11, 3, 19682), (5, 14, 3, 106288)]
    for n, e, r, d in examples:
        k = log3_floor(n)+1
        assert gcd(d, 3*n) == 1 and (3**e+1-2*n) % d == 0
        assert 3**(e-k-3*r+3) > 2*n-1
        args = reduced(n, k, r, d, pow(3, -e, d*n))
        result = raw(n, e, k, r, d)
        assert result == binomial(*args, r) == int((3**e+1) % n == 0)
    print("Literal products", len(examples))


def grid_controls():
    pixels = diagonal()
    k = 19
    for start, stop in ((1, CENTER+1), (CENTER+1, STRIDE)):
        counts = [[0, 0] for _ in range(4)]
        for m in range(15, 30, 2):
            d = 1 << m
            scale = d//STRIDE
            values = [h for h in range(5, (stop-1)//scale+1, 6) if scale*h >= start]
            if not values:
                continue
            e = lcm(*values) << (m-1)
            assert e > k+12+32
            for h in values:
                n = d*h+1
                assert h < d and n < 3**k
                prime = bool(fmpz(n).is_prime())
                if start == 1:
                    assert prime == (scale*h in pixels)
                assert prime == (pow(3, (n-1)//2, n) == n-1)
                inverse = pow(3, -e, d*n)
                assert inverse % d == 1
                for r in range(1, 5):
                    if 3**(k+3*r-3) >= d*n:
                        continue
                    top, index = reduced(n, k, r, d, inverse)
                    assert binomial(top, index, r) == int(prime)
                    counts[r-1][0] += 1
                    counts[r-1][1] += prime
        assert counts[0] == ([3636, 558] if start == 1 else [3643, 525])
        print("First step, [eligible, prime] by precision 1 through 4", start, counts)


def aggregate():
    # Fixed demonstration interval chosen to have two independently checkable hits.
    labels = range(8)
    y = lcm(*(offset(i) for i in labels))**2 << 783
    k, d = log3_floor(y), 1 << 316
    e = y//2
    assert pow(3, e, d) == 1
    primes = []
    inputs = []
    for i in labels:
        n = y//offset(i)+1
        assert n % d == 1 and e > n.bit_length()+k+183
        prime = bool(fmpz(n).is_prime())
        assert prime == (pow(3, (n-1)//2, n) == n-1)
        if prime:
            primes.append(i)
        inputs.append((i, n, pow(3, -e, d*n)))
    assert primes == [0, 3]
    for r in (47, 62):
        total = 0
        for i, n, inverse in inputs:
            top, index = reduced(n, k, r, d, inverse)
            # Short-circuit vanishing terms using the binomial valuation.
            value = 0 if valuation(top, index) >= r else binomial(top, index, r)
            assert value == int(i in primes)
            total = (total + weight(i, r)*value) % 3**r
        assert decode(total, 1, r) == (2, primes)
        print("Scaled Y bits, k, precision, coefficient, decoded", y.bit_length(),
              k, r, total, decode(total, 1, r))
    # Check both sides of four expected spikes in the same fixed series.
    phase = 1 << (783-1-314)
    step = e//phase
    positions = set(range(1, 13))
    for j in range(1, 8):
        positions.update([j*phase-1, j*phase, j*phase+1])
    for t in sorted(positions):
        for i, n, _ in inputs:
            inverse = pow(3, -step*t, d*n)
            top, index = reduced(n, k, 1, d, inverse)
            assert index == 3**k-1
            # Lucas's theorem on a full string of twos.
            assert (top == index) == (i in primes and t % (2*phase) == phase)
    print("Additional time-position checks", len(positions)*len(inputs))


def full_bounds():
    # Use the established bit length of Y, then bound all labels together.
    k, d = 209_590_347, 1 << 316
    ratio = arb(2).log()/arb(3).log()
    assert k < 332_192_841*ratio < 332_192_842*ratio < k+1
    assert POWER > 316 and LIMIT*3**183 < d
    assert (1 << 30) > 332_192_843 + k+183 and POWER-1 > 30
    for r in (47, 62):
        print("Precision, result bits, trits of reduced top",
              r, (3**r).bit_length(), k+3*r-3)


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    start_time = process_time()
    full_bounds()
    direct_examples()
    grid_controls()
    aggregate()
    print("CPU s", process_time()-start_time)
