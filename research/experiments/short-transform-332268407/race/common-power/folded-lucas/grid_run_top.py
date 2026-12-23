"""High-end rows, sparse sums and rank checks for the common theta transfer."""

from hashlib import sha256
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_run_octets import direct_taps
from grid_strip_holdout import small_primes
from proth_binary_interval import LIMIT
from proth_cm58wraplogarchive import prime_index
from proth_eta import pentagonal
from proth_interval_nodes import interval


def high_row(m, size):
    """Entries b_m, b_(m-1), ... in GF(2), valid through entry b_0."""
    assert size > 0 and size & (size - 1) == 0
    euler = nmod_poly(pentagonal(1, size), 2)
    cube = euler.pow_trunc(3, size)
    numerator = nmod_poly(pentagonal(3, size), 2).pow_trunc(9, size)
    base = numerator.mul_low(cube.inverse_series_trunc(size), size)
    top = euler.mul_low(base.pow_trunc(int(m % size), size), size)
    inverse = base.inverse_series_trunc(size)

    def split(a, b, n):
        # Row d is [t^d] a(t) b(t)^d. Split d by its low bit.
        if n == 1:
            return [int(a[0])]
        even = nmod_poly(a.coeffs()[::2], 2)
        odd = nmod_poly(a.mul_low(b, n).coeffs()[1::2], 2)
        tail = b.truncate(n // 2)
        row = [0] * n
        row[::2] = split(even, tail, n // 2)
        row[1::2] = split(odd, tail, n // 2)
        return row

    return split(top, inverse, size)


def hankel(bits):
    """Test full rank by polynomial Euclid, using packed GF(2) coefficients."""
    assert len(bits) % 2 == 1
    size = (len(bits) + 1) // 2
    high = 1 << len(bits)
    low = int("".join(map(str, reversed(bits))), 2)
    while low.bit_length() > size:
        while high.bit_length() >= low.bit_length():
            high ^= low << (high.bit_length() - low.bit_length())
        high, low = low, high
    return low.bit_length() == size


def actual_row(m):
    size = 1 << 18
    assert m % size == 212_195
    row = high_row(m, size)
    assert sha256(bytes(row)).hexdigest() == (
        "eaf6de7650cff36d8c9b0acfd9e0620d6063f840ae05e83b04527524c15ab35b"
    )
    difference = [a ^ b for a, b in zip(row, row[1:])]
    for bits in (row[:-1], row[1:], difference):
        assert hankel(bits)
    longest = max(map(len, bytes(row).split(bytes([1]))))
    assert sum(row) == 129_184 and longest == 27
    print("Octets, active, longest zero run, full raw rank",
          size, sum(row), longest, 24 * (size // 2))


def four(row, step):
    return sum(row[i*step] for i in range(1, 5) if i*step < len(row)) % 2


def checks():
    roots = [x for x in range(1, 100) if gcd(x, 6) == 1]
    squares = [x*x for x in roots]
    projected = [73, 2377, 5449]
    observed = direct_taps(squares + projected)
    octets = sums = 0
    for h, taps in observed.items():
        m = h // 24
        row = high_row(m, 1 << m.bit_length())[:m+1][::-1]
        assert [24*j + 1 for j, b in enumerate(row) if b] == [
            k for k in taps if k % 24 == 1
        ]
        octets += m + 1
        for d, parity in ((6, 0), (3, 1)):
            counts = [0] * (m.bit_length() + 2)
            for z in range(1, isqrt(h//d)+1):
                x = isqrt(h - d*z*z)
                if x*x + d*z*z == h and x:
                    v = (z & -z).bit_length() - 1
                    i = 2*v - 2 - parity
                    assert i >= 0
                    counts[i] += 1
            for i in range(parity, m.bit_length(), 2):
                assert four(row, 1 << i) == counts[i] % 2
                sums += 1
            if h in squares:
                expected = 0
                for p, exponent in fmpz(isqrt(h)).factor():
                    if pow(-d, (int(p)-1)//2, int(p)) == 1:
                        expected ^= exponent % 2
                assert expected == sum(counts) % 2
    print("Direct octets including singleton, four-term checks", octets, sums)


def distant(m):
    """Certify both nonzero four-term sums at the actual 762-bit truncation."""
    residue = int(m % (1 << 762))
    assert residue >= 1 << 761
    h = fmpz(24*residue + 1)
    assert h.bit_length() == 766 and h.is_prime()
    for d, parity in ((6, 0), (3, 1)):
        # Cornacchia gives the positive representation of the truncated prime.
        root = fmpz(-d).sqrtmod(h)
        a, b = h, min(root, h - root)
        while b*b > h:
            a, b = b, a % b
        z = isqrt(int((h - b*b) // d))
        assert b*b + d*z*z == h and z % 16 == 8
        print("Truncated prime bits, form, nonzero exponent", h.bit_length(), d, 4-parity)


def full_sums(m):
    """Compute the two parities from the split prime valuations in L."""
    primes = prime_index(4, LIMIT+1, list(small_primes(isqrt(LIMIT)))[1:])
    odd = primes >= 5
    power = 2
    while 5**power <= LIMIT:
        end = int(fmpz(LIMIT).root(power))
        odd[:primes.searchsorted(end, "right")] ^= True
        power += 1
    for d, parity, expected, expected_terms in (
        (6, 0, 1_509_343, 145_228_637),
        (3, 1, 1_509_350, 145_228_635),
    ):
        split = primes % 24 < 12 if d == 6 else primes % 3 == 1
        count = int((odd & split).sum())
        terms = 1 + len(range(parity+1, m.bit_length(), 2))
        terms += len(range(parity, (m//3).bit_length(), 2))
        assert (count, terms) == (expected, expected_terms)
        print("Form, split primes with odd valuation, distinct octets, XOR",
              d, count, terms, count % 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    checks()
    m = interval()[0] // 24
    full_sums(m)
    distant(m)
    actual_row(m)
    print("CPU seconds", round(process_time() - start, 3))
