"""One coefficient slot for Euler results on 33 shifted Proth families."""
from math import gcd, lcm
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from grid_companion_projection import SHIFTS
from proth_binary_interval import COUNT, LIMIT, offset
from proth_interval_nodes import interval
from twist_all import twist_weight

TOTAL = COUNT*len(SHIFTS)
FIELD = 276_824_071
RADIX = 5*FIELD
CONTROL = 2**255 - 19


def weight(index):
    tag = sum(RADIX**k * pow(index+1, k+1, FIELD) for k in range(5))
    return 1+(TOTAL+1)*tag


def decode(value):
    tag, count = divmod(value, TOTAL+1)
    if count > 5:
        return count, None
    sums = [0]
    for _ in range(count):
        tag, moment = divmod(tag, RADIX)
        sums.append(moment % FIELD)
    # Newton's identities for the monic polynomial of the nonzero labels.
    coefficients = [1]
    for k in range(1, count+1):
        total = sum(coefficients[k-j]*sums[j] for j in range(1, k+1))
        coefficients.append(-total*pow(k, -1, FIELD) % FIELD)
    roots = nmod_poly(coefficients[::-1], FIELD).roots()
    labels = sorted(int(root)-1 for root, _ in roots)
    if (len(labels) != count or any(not 0 <= i < TOTAL for i in labels) or
            sum(map(weight, labels)) != value):
        raise ValueError("Invalid power sums")
    return count, labels


def period(y, p):
    # Round up, then require a divisor of E=Y/2.
    bound = (y.bit_length()+p.bit_length()+7)*arb(2).log()/arb(p).log()
    k = int(bound.ceil().unique_fmpz())
    while gcd(k, 6) != 1:
        k += 1
    assert k < LIMIT and (y//2) % k == 0
    return k


def parameters(y, p, k, largest):
    denominator = fmpz(p)**k-1
    assert y//2 % k == 0 and denominator > 100*p*y
    z = p*int((4*denominator+3*p*y-1)//(3*p*y))
    assert 4*denominator <= 3*z*y < 5*denominator
    bound = largest*(3**16-1)//2
    c = ((bound+k-1)//k)*k
    return int(c), z, denominator


def high_digit(numerator, denominator, p, inverse):
    """Digit at e for a signed fraction with |numerator| < p^e."""
    h = -numerator*inverse % denominator
    assert h
    return -h*pow(denominator, -1, p) % p


def read(n, a, p, e, z, denominator, target, sign):
    if n % p == 0:
        return 0
    assert e >= target > denominator.bit_length()+n.bit_length()+10
    # The second denominator is a multiple of the first. Both digit
    # evaluations can reuse the same power and its positional shift.
    size = n*denominator
    marker = sign*int(pow(fmpz(p), e-target, fmpz(size)))
    inverse = int(pow(fmpz(p), -e, fmpz(size)))
    first = high_digit(marker, n, p, inverse)
    second = high_digit(marker*denominator-a*z*n, size, p, inverse)
    return (second-first) % p


def strong_targets(n, a):
    # Include the positive test at the odd part and all negative tests.
    target = a*(n-1)//2
    while True:
        yield target, -1
        if target % 2:
            break
        target //= 2
    yield target, 1


def strong(n, a, p):
    # Independent implementation, powering only once per modulus.
    if gcd(n, p) != 1:
        return False
    power = a*(n-1)
    odd = power//(power & -power)
    residue = pow(p, odd, n)
    if residue == 1:
        return True
    while odd < power:
        if residue == n-1:
            return True
        residue = residue*residue % n
        odd *= 2
    return False


def literal_checks():
    # Include the ordinary pseudoprime 41,041.
    p, a, y = 3, 5, 25 << 13
    k = 20
    _, z, den = parameters(y, p, k, a)
    # Restrict to |u| <= 243 for literal powers at e around 103,000.
    c = k*((a*(243-1)//2+k-1)//k)
    den = int(den)
    block = p**(y//2+c)
    results = []
    for u in SHIFTS[:11]:
        n = y//a+u
        marker = int(fmpz(p).jacobi(n))*p**(c-a*(u-1)//2)
        def direct(num, divisor):
            residue = num*pow(divisor, -1, p*block) % (p*block)
            return residue//block
        stated = read(n, a, p, y//2+c, z, den, a*(n-1)//2, int(fmpz(p).jacobi(n)))
        actual = (direct(marker*den-a*z*n, n*den)-direct(marker, n)) % p
        assert actual == stated == (pow(p, a*(n-1)//2, n) == int(fmpz(p).jacobi(n)) % n)
        if actual:
            results.append(n)
    assert 41_041 in results and not fmpz(41_041).is_prime()
    print("Literal digit inputs, passes", 11, results)
    for y, a, u, k in [(25 << 13, 5, 81, 20), (287**2 << 9, 287, 243, 28)]:
        n = y//a+u
        c, z, den = parameters(y, p, k, a)
        passed = sum(read(n, a, p, y//2+c, z, int(den), t, s)
                     for t, s in strong_targets(n, a))
        assert not fmpz(n).is_prime() and passed == strong(n, a, p) == (n == 147_187)
        print("Strong weighted test on composite", n, passed)


def scaled(m, p):
    labels = range(8)
    y = lcm(*(offset(i) for i in labels))**2 << m
    # k=5 works at every scaled width here.
    c, z, den = parameters(y, p, 5, offset(7))
    den = int(den)
    primes, matches, filtered = [], [], []
    for i in labels:
        a = offset(i)
        for slot, u in enumerate(SHIFTS):
            n = y//a+u
            j = len(SHIFTS)*i+slot
            if fmpz(n).is_prime():
                primes.append(j)
            check = int(fmpz(p).jacobi(n))
            assert check
            value = read(n, a, p, y//2+c, z, den, a*(n-1)//2, check)
            assert value == (check != 0 and pow(p, a*(n-1)//2, n) == check % n)
            if value:
                matches.append(j)
            targets = strong_targets(n, a) if u != 1 else [(y//2, -1)]
            retained = sum(read(n, a, p, y//2+c, z, den, t, s) for t, s in targets)
            expected = strong(n, a, p) if u != 1 else (j in primes and check == -1)
            assert retained == int(expected)
            if retained:
                filtered.append(j)
    assert primes == matches
    residue = sum(map(weight, matches)) % p
    assert decode(residue) == (len(matches), matches if len(matches) <= 5 else None)
    strong_value = sum(map(weight, filtered)) % p
    assert decode(strong_value) == (len(filtered), filtered if len(filtered) <= 5 else None)
    print("Scaled m, Euler and strong decodes", m, decode(residue), decode(strong_value))


def decoder_checks():
    assert TOTAL == 276_824_064 and fmpz(FIELD).is_prime() and FIELD > TOTAL
    assert TOTAL*(1+(TOTAL+1)*RADIX**5) < 2**208
    rng = Random(20617)
    for j in range(800):
        labels = sorted(rng.sample(range(TOTAL), j % 8))
        val = sum(map(weight, labels))
        assert decode(val) == (len(labels), labels if len(labels) <= 5 else None)
    assert decode(weight(0)+weight(TOTAL-1)) == (2, [0, TOTAL-1])
    print("Boundary and synthetic decodes", 801)


def full_parameters():
    _, y = interval()
    assert y.bit_length() == 332_192_842
    p = CONTROL
    assert fmpz(p).is_prime() and twist_weight(p, 256) > 0
    k = period(y, p)
    c, z, den = parameters(y, p, k, LIMIT)
    lower = z*(y-LIMIT*3**16)
    upper = z*(y+LIMIT*3**16)
    assert 13*den < 10*lower and 10*upper < 15*den
    assert 2*c < 1 << 52 and k < LIMIT
    assert y//64-LIMIT*3**16 > den.bit_length()+y.bit_length()+10
    print("Full K, C, z bits, D bits", k, c, z.bit_length(), den.bit_length())


if __name__ == "__main__":
    start = process_time()
    ctx.prec = 120
    ctx.threads = 1
    decoder_checks()
    literal_checks()
    for m in (337, 413, 783):
        scaled(m, CONTROL)
    full_parameters()
    print("CPU s", process_time()-start)
