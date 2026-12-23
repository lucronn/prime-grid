"""Check projections of products built from the seed-four Lucas recurrence."""

from math import gcd, isqrt, lcm, prod

DECODER = 10881549608581772083833628856201380
FACTORS = (4, 5, 23, 31, 59, 73, 89, 127, 1103, 8191, 2298041, 754974721)
PERIOD = 13405140


def is_prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n)+1))


def trace(index, modulus):
    value = 4 % modulus
    for _ in range(index):
        value = (value*value-2) % modulus
    return value


def periods():
    assert prod(FACTORS) == DECODER
    assert all(is_prime(q) for q in FACTORS[1:])
    onset = 0
    period = 1
    for modulus in FACTORS:
        seen = {}
        value = 4 % modulus
        while value not in seen:
            seen[value] = len(seen)
            value = (value*value-2) % modulus
        start = seen[value]
        length = len(seen)-start
        print("modulus / onset / period", modulus, start, length)
        onset = max(onset, start)
        period = lcm(period, length)
    assert (onset, period) == (23, PERIOD)


def field_trace(index, q):
    """Compute the trace via 2+sqrt(3) in the quadratic algebra over F_q."""
    def multiply(x, y):
        return ((x[0]*y[0]+3*x[1]*y[1]) % q, (x[0]*y[1]+x[1]*y[0]) % q)

    assert q > 3 and is_prime(q)
    exponent = pow(2, index, q*q-1)
    power = (2, 1)
    result = (1, 0)
    while exponent:
        if exponent % 2:
            result = multiply(result, power)
        power = multiply(power, power)
        exponent //= 2
    return 2*result[0] % q


def shifted_control():
    factors = (233, 1103, 2089, 2147483647)
    indices = range(27, 30)
    candidate_product = (2**29-1)*(2**31-1)
    assert prod(factors) == candidate_product
    first = prod(trace(i, candidate_product) for i in indices)
    assert gcd(candidate_product, first) == 2**31-1
    for q in factors:
        assert all(trace(i, q) == field_trace(i, q) for i in indices)
        assert all(field_trace(i+PERIOD, q) != 0 for i in indices)
    for q in FACTORS[1:]:
        assert all(field_trace(i, q) == field_trace(i+PERIOD, q) for i in indices)
    print("shifted control / gcd before / gcd after", gcd(candidate_product, first), 1)


def bracket_control():
    a, t = 9, 16
    r, s = 10, 16
    labels = (11, 13)
    modulus = 4*5*31*127
    assert all(trace(a-2, q) == trace(a-1, q) for q in (4, 5, 31, 127))
    candidates = [2**p-1 for p in labels]
    candidate_product = prod(candidates)
    expected = prod(n for n in candidates if is_prime(n))
    values = [4]
    for _ in range(t-2):
        values.append(values[-1]**2-2)

    def block(i, j):
        assert a <= i <= t and a <= j-1 <= t
        assert values[j-3]**2 == values[j-2]+2
        return values[i-2]*values[j-3]**2

    middle = prod(block(p, 15) for p in labels)
    other = prod(block(15, p) for p in labels)
    small = block(r, s)
    large = block(s, r)
    left = other*small**2
    original = middle*small*large
    right = other*large**2
    assert left < original < right
    assert gcd(candidate_product, original) == expected == 8191
    low = 2*r-1+3*(len(labels)+1)
    prefix = 2**(r-2)-4
    for alternative in (left, right):
        assert gcd(candidate_product, alternative) == 1
        assert original % modulus == alternative % modulus
        assert original.bit_length() == alternative.bit_length()
        shared = original.bit_length()-(original ^ alternative).bit_length()
        delta = abs(original-alternative)
        trailing = (delta & -delta).bit_length()-1
        assert trailing >= low and shared >= prefix
        print("bits / residue / shared high / shared low",
              original.bit_length(), original % modulus, shared, trailing)


def target_bounds():
    a, t = 335544235, 500000000
    r, s = a+1, a+1+PERIOD
    labels = 7736217
    assert t <= 2*a-2 and a-2 >= 23
    assert 12*PERIOD <= t-a < 13*PERIOD
    assert gcd(PERIOD, 11) == 1 and t-r >= 11*PERIOD
    assert r % 2 == s % 2 == 0 and (r-1) % 5 == (s-1) % 5 == 0
    assert r < s < t
    assert r-2 > 30 and 2**30 > 8*labels
    # Check every class mod 11 represented by successive translates.
    for j in range(11):
        first = r+1+j
        k = -first*pow(PERIOD, -1, 11) % 11
        assert (first+k*PERIOD) % 11 == 0
    print("shift / shared low bits / high bit count",
          13*PERIOD, 2*r-1+3*(labels+1), f"2^{r-2} - 4")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the checks")
    periods()
    shifted_control()
    bracket_control()
    target_bounds()
