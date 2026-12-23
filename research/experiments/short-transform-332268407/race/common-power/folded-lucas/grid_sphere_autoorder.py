"""Test automatic cyclotomic passes and the square family on the saved step."""
from functools import cache, lru_cache
from hashlib import file_digest
from math import factorial, gcd, isqrt, prod

from flint import arb, ctx, fmpz

from grid_circle_certified import discriminant_allows_prime
from grid_radial_order_tree import child_sizes, choose_bits, complements, power_budget
from grid_radial_step import FILE, SIZE, check
from grid_radial_walk import PROOF_DIGEST
from grid_reciprocal_flat import HEIGHT, N, SAVED_Y

K = 55_242_900
FACTORS = 240


@lru_cache(maxsize=20000)
def possible_primes(value):
    """If phi(m)=value, each prime dividing m has p−1 dividing value."""
    divisors = [1]
    for p, e in fmpz(value).factor():
        divisors = [d*int(p)**j for d in divisors for j in range(e+1)]
    return [d+1 for d in divisors if fmpz(d+1).is_prime()]


def inverse_phi(value, previous=1):
    """Choose each complete prime power in increasing prime order."""
    if value == 1:
        yield 1
    for p in possible_primes(value):
        if p <= previous:
            continue
        remaining = value//(p-1)
        power = p
        while True:
            for suffix in inverse_phi(remaining, p):
                yield power*suffix
            if remaining % p:
                break
            remaining //= p
            power *= p


def cyclotomic_residue(a, index, modulus):
    """Evaluate by the Möbius product, checking all denominators are units."""
    terms = [(index, 1)]
    for p, _ in fmpz(index).factor():
        terms += [(i//int(p), -sign) for i, sign in terms]
    top = bottom = fmpz(1)
    for i, sign in terms:
        term = pow(fmpz(a), i, modulus)-1
        if sign > 0:
            top = top*term % modulus
        else:
            bottom = bottom*term % modulus
    assert bottom != 0
    return top*pow(bottom, -1, modulus) % modulus


def saved_factor():
    with FILE.open("rb") as stream:
        assert file_digest(stream, "sha256").hexdigest() == PROOF_DIGEST
        stream.seek(0)
        record = stream.read(SIZE)
    seed = int.from_bytes(record[1:5], "big")
    assert fmpz(seed).is_prime()
    return check(record, {seed})


def cyclotomic_test():
    f = saved_factor()
    truth = [[] for _ in range(65)]
    for n in range(1, 2*64**2+1):
        degree = int(fmpz(n).euler_phi())
        if degree <= 64:
            truth[degree].append(n)
    for degree in range(1, 65):
        assert sorted(inverse_phi(degree)) == truth[degree]
    for a in range(2, 10):
        for n in range(1, 65):
            result = prod(cyclotomic_residue(a, d, f) for d in range(1, n+1) if n % d == 0)
            assert result % f == (a**n-1) % f
    counts = []
    for a in range(2, 257):
        scale = arb(2).log()/arb(a).log()
        low = int(((N-2)*scale).lower().floor().unique_fmpz())
        high = int(((HEIGHT+256+2)*scale).upper().floor().unique_fmpz())
        tested = 0
        for degree in range(low+(low % 2), high+1, 2):
            for index in inverse_phi(degree):
                assert fmpz(index).euler_phi() == degree
                residue = cyclotomic_residue(a, index, f)
                assert residue > 1 << 256
                tested += 1
        counts.append(tested)
    print("Base-two indices and total base-index pairs excluded", counts[0], sum(counts))


def verified(n, k, factors, witness):
    """Check y of exact order F at every prime divisor, for certified factors."""
    g = prod(factors)
    order = (g << k)**2
    h, remainder = divmod(n-1, order)
    if remainder or not order < n < order**3 or not discriminant_allows_prime(h, order):
        return False
    z = pow(witness, g << (2*k-1), n)
    leaves = list(complements(z, factors, n, 4, 6))
    return (pow(leaves[0], factors[0], n) == n-1
            and gcd(prod(x+1 for x in leaves) % n, n) == 1)


def square_control():
    primes = (101, 103, 107, 109, 113, 127, 131)
    assert all(fmpz(p).is_prime() for p in primes)
    factors = primes[:3]
    q, wheel, k = prod(primes), int(fmpz.primorial_ui(67)), 2
    order = (prod(factors) << k)**2
    assert 2*q*wheel < min(q**3, order**3)
    low = isqrt(wheel//(q << (2*k)))+1
    high = isqrt((2*wheel-1)//(q << (2*k)))
    labels = survivors = hits = forced = auto = direct = retries = 0
    for t in range(low+(1-low) % 6, high+1, 6):
        a = (q*t) << k
        n = 1+a*a
        assert q*wheel < n <= 2*q*wheel and (n-1) % q == 0
        labels += 1
        if gcd(n, wheel) != 1:
            continue
        survivors += 1
        assert n % 24 == 17 and fmpz(a).jacobi(n) == 1
        auto += pow(a, n//2, n) == 1
        direct += pow(2, n//2, n) == 1
        prime = bool(fmpz(n).is_prime())
        hits += prime
        forced += n % 73 == 0
        exponent = (n-1)//order
        passed = verified(n, k, factors, pow(3, exponent, n))
        if prime and not passed:
            retries += 1
            passed = any(verified(n, k, factors, pow(b, exponent, n)) for b in range(4, 128))
        assert passed == prime
    assert (labels, survivors, hits, forced, auto, direct) == (3204, 1115, 114, 32, 1115, 114)
    print("Labels, survivors, primes, forced composites, automatic Euler, fixed two, retries",
          labels, survivors, hits, forced, auto, direct, retries)


def budgets():
    @cache
    def tree(size):
        if size == 1:
            return 0
        children = child_sizes(size, 4)
        widths = [512*(size-c) for c in children]
        return sum(power_budget(widths, choose_bits(widths, 6)))+sum(tree(c) for c in children)

    def scalar(width):
        return sum(power_budget([width], choose_bits([width], 6)))

    # Saved bit lengths of q, W and qW from grid_reciprocal_flat.
    q_bits, w_bits, product_bits = 110_852_886, 221_339_945, 332_192_830
    assert w_bits-1-q_bits-2*K == 1258
    assert w_bits-(q_bits-1)-2*K+1 == 1261
    order_bits = 2*K+2*511*FACTORS
    assert order_bits == 110_731_080 and 3*order_bits > product_bits+1
    producer = scalar(product_bits+1-order_bits)
    verifier = 2*K-1+scalar(512*FACTORS)+tree(FACTORS)+scalar(512)+FACTORS-1
    print("Producer, verifier and combined modular products", producer, verifier, producer+verifier)


def survival():
    forced = 998_244_353
    assert SAVED_Y < forced < 1 << 30 and fmpz(forced).is_prime()
    assert pow(3, (forced-1)//2, forced) == forced-1
    # Width > 2^627 even before fixing t modulo 6 times the extra prime.
    assert 6*forced < 1 << 33
    mean = 2*(arb("33.575")/3).log()
    product = (-mean*5/3).exp()
    discarded = mean**20/factorial(20)
    rounding = arb(20)*(2*SAVED_Y)**19/arb(2)**593
    lower = product-discarded-rounding
    assert lower > arb(2)**-12
    print("Lower bound on wheel survival in a forced class", float(lower))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    cyclotomic_test()
    square_control()
    survival()
    budgets()
