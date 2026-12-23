"""Force a whole generalized Fermat family past a trial cutoff using quadratic signs."""
from hashlib import sha256
from math import factorial, isqrt, prod

from flint import arb, ctx, fmpz
from gmpy2 import gcd, mpz, powmod


N = 332_192_810
TRAIN = 1 << 29
HOLDOUT = 1 << 33
TWO = arb(2)


def split_primes(degree, limit):
    return [p for p in range(2*degree+1, limit, 2*degree) if fmpz(p).is_prime()]


def multiplier(degree, primes):
    """Solve the desired Legendre signs over F2, then try 64 cost reductions."""
    target = sum(1 << i for i, p in enumerate(primes) if (p-1)//(2*degree) % 2 == 0)
    basis = []
    pivots = {}
    relations = []
    for prime in range(5, 100_000, 2):
        if prime % (2*degree) == 1 or not fmpz(prime).is_prime():
            continue
        # Reciprocity: the trial primes are all 1 modulo four.
        negative = bytearray([1])*prime
        for u in range((prime+1)//2):
            negative[u*u % prime] = 0
        column = sum(negative[p % prime] << i for i, p in enumerate(primes))
        combination = 1 << len(basis)
        basis.append(prime)
        while column:
            row = column.bit_length()-1
            if row not in pivots:
                pivots[row] = column, combination
                break
            vector, mask = pivots[row]
            column ^= vector
            combination ^= mask
        if not column:
            relations.append(combination)
        if len(pivots) == len(primes) and len(relations) >= 64:
            break
    assert len(pivots) == len(primes)
    selected = 0
    while target:
        vector, mask = pivots[target.bit_length()-1]
        selected ^= mask
        target ^= vector

    def product(indices):
        return prod(p for i, p in enumerate(basis) if indices >> i & 1)

    value = product(selected)
    for mask in relations:
        alternative = product(selected ^ mask)
        if alternative < value:
            value = alternative
            selected ^= mask
    assert value % 2 and value % 3
    for p in primes:
        k = (p-1)//(2*degree)
        assert pow(value, (p-1)//2, p) == (1 if k % 2 else p-1)
    return value


def index_range(bits, degree, shift, coefficient, power):
    """Return j with 2^bits < (2^shift coefficient (6j+1)^power)^degree < 2^(bits+1)."""
    def last(t):
        exponent = (arb(t)/degree-shift-arb(coefficient).log()/TWO.log())/power
        end = (TWO**exponent-1)/6
        return int(end.floor().unique_fmpz())

    return last(bits)+1, last(bits+1)+1


def local_survival(primes, roots):
    return prod(1-arb(roots)/p for p in primes)


def error_bound(primes, roots, count_bits, order):
    """Absolute difference of actual and complete-period survival probabilities."""
    mean = sum(arb(roots)/p for p in primes)
    rounding = order*arb(roots*len(primes))**order*TWO**-count_bits
    return mean**order/factorial(order)+rounding


def verify_trial_list(degree, expected):
    """Independent mapped sieve on the split progression, striking from p^2."""
    period = 2*degree
    flags = bytearray([1])*(TRAIN//period)
    flags[0] = 0
    for p in range(3, isqrt(TRAIN)+1, 2):
        if not fmpz(p).is_prime():
            continue
        first = -pow(period, -1, p) % p
        lower = (p*p-1+period-1)//period
        first += max(0, (lower-first+p-1)//p)*p
        for i in range(first, len(flags), p):
            flags[i] = 0
    assert expected == [i*period+1 for i, flag in enumerate(flags) if flag]


def prize_cases():
    assert N*TWO.log() > 100_000_000*arb(10).log()
    assert (N+2)*TWO.log() < 100_000_001*arb(10).log()
    print("Degree, training primes, multiplier bits, floor log2 count, ordinary/square prefix,",
          "holdout primes, active, sparse survival, ordinary conditional survival")
    for exponent in range(14, 22):
        degree = 1 << exponent
        shift = N//(2*degree)+2
        training = split_primes(degree, TRAIN)
        coefficient = multiplier(degree, training)
        verify_trial_list(degree, training)
        lo, hi = index_range(N, degree, shift, coefficient, 2)
        assert lo < hi
        assert (6*(hi-1)+1)**2*coefficient < 1 << shift
        count_bits = (hi-lo).bit_length()-1
        # Independent direct modular checks at both ends and the middle.
        modulus = mpz(prod(training))
        for j in (lo, (lo+hi)//2, hi-1):
            base = mpz(coefficient*(6*j+1)**2) << shift
            assert gcd(powmod(base, degree, modulus)+1, modulus) == 1
        later = [p for p in split_primes(degree, HOLDOUT) if p > TRAIN]
        assert all(coefficient % p for p in later)
        active = [p for p in later if pow(coefficient, (p-1)//2, p)
                  == pow(-1, (p-1)//(2*degree), p)]
        before = local_survival(training, degree)
        plain_square = [p for p in training if (p-1) % (4*degree) == 0]
        square_rate = local_survival(plain_square, 2*degree)
        sparse = local_survival(active, 2*degree)
        ordinary = local_survival(later, degree)
        print(degree, len(training), coefficient.bit_length(), count_bits, before.str(10),
              square_rate.str(10), len(later), len(active), sparse.str(10), ordinary.str(10))
        if exponent in (15, 16):
            # Ordinary input x=2^shift (6j+1) has at least 2^2400 choices.
            assert N//(2*degree)-exponent-10 > 2400
            direct = error_bound(training+later, degree, 2400, 64)
            early = error_bound(training, degree, 2400, 64)
            assert error_bound(plain_square, 2*degree, count_bits, 10) < arb("1e-7")
            error = error_bound(active, 2*degree, count_bits, 8)
            assert direct+early < TWO**-100 and error < arb("2.3e-12")
            assert (before*ordinary-direct)/(before+early) > ordinary-TWO**-95
            assert (before*ordinary+direct)/(before-early) < ordinary+TWO**-95
            print("Finite-interval holdout difference bound", error.str(8))
        if exponent == 15:
            assert count_bits >= 299 and 1/(before+early) > arb("3.089")
            digest = sha256(str(coefficient).encode()).hexdigest()
            assert digest == "7f5bd98901073dbf4d154a117fb20b132a67e1545792201d00a48d1a3ac3ce7b"
            print("Coefficient SHA-256, decimal ASCII", digest)
            print("First and last j", lo, hi-1)


def small_proth_control(degree, bits, limit):
    """Exact primality decisions in matched reduced-size intervals."""
    shift = bits//(2*degree)+2
    prefix = split_primes(degree, limit)
    coefficient = multiplier(degree, prefix)
    lo, hi = index_range(bits, degree, shift, coefficient, 2)
    start, end = index_range(bits, degree, shift, 1, 1)
    assert start+hi-lo < end
    results = []
    for name, scale, power, first, last in (
            ("sparse", coefficient, 2, lo, hi), ("ordinary", 1, 1, start, end)):
        passed = primes = 0
        for j in range(first, last):
            odd = scale*(6*j+1)**power
            assert odd < 1 << shift
            n = ((mpz(odd) << shift)**degree)+1
            assert n.bit_length() == bits+1 and n % 12 == 5
            survives = all(n % p for p in prefix)
            if not survives:
                continue
            prime = powmod(3, (n-1)//2, n) == n-1
            assert prime == bool(fmpz(int(n)).is_probable_prime())
            passed += 1
            primes += prime
            if passed == hi-lo:
                break
        assert passed == hi-lo
        if name == "sparse":
            assert j-first+1 == passed
        results.append((j-first+1, primes))
    print("Degree, bits, multiplier, survivors per method, (labels, primes) sparse and ordinary",
          degree, bits+1, coefficient, hi-lo, *results)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 512
    ctx.threads = 1
    prize_cases()
    for order, cutoff, last in ((4, 128, 88), (8, 256, 80), (16, 512, 76)):
        for size in range(72, last+1, 4):
            small_proth_control(order, order*size, cutoff)
