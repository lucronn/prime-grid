"""Share every Euler square across offsets using a single column address word."""
from math import comb, gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import invert, mpz, powmod

from grid_order_new_theta36_rowjump import DOMAIN, N, ROWS, TWO, WIDTH, YEAR_BITS, mertens
from grid_order_new_theta36_screenyield import prove
from grid_strip_holdout import small_primes


def budget():
    """Charge dense squares once per distinct sampled address in each pooled chain."""
    tests = YEAR_BITS//(N*(N-2))
    assert tests == 731
    lower, upper = mertens(50)
    minimum = ROWS*WIDTH/upper-TWO**-700
    maximum = ROWS*WIDTH/lower+TWO**-700
    variance = maximum*(1+arb(ROWS-1)/DOMAIN)+18*ROWS**2/lower**2+TWO**-700
    expected = ROWS*WIDTH*(1+TWO**-52)/(N*TWO.log())
    # A group of five equal indices, two coincident columns, or a skipped column.
    extra = arb(comb(ROWS, 5))/DOMAIN**4+TWO**-700+2*WIDTH*TWO**-50
    remaining = minimum-4*(tests-1)
    root = (variance.sqrt()+(variance+4*remaining*tests*expected).sqrt())/(2*remaining)
    chance = root**2+extra+TWO**-41
    assert chance < arb("0.000207113")
    print("Dense annual tests, other exceptions, chance upper",
          tests, extra.str(12), chance.str(14))


def pack(numbers, offsets):
    """Use the same projection weights for each column of address exponents."""
    modulus = prod(numbers)
    words = [mpz(0) for _ in offsets]
    for i, n in enumerate(numbers):
        other = modulus//n
        weight = other*invert(other, n)
        for j, powers in enumerate(offsets):
            words[j] += weight*powmod(2, powers[i], n)
    return modulus, [word % modulus for word in words]


def joint(a, word, b, modulus):
    """Simultaneously form 2**a and word**b in one binary squaring chain."""
    assert a.bit_length() > b.bit_length()
    value = mpz(2)
    for j in reversed(range(a.bit_length()-1)):
        value = value*value
        if a.bit_test(j):
            value <<= 1
        if b.bit_test(j):
            value = value % modulus * word
        value %= modulus
    return value


def column(q, start, slope, entries):
    """Input is a nonempty group from one column, with distinct sampled rows."""
    g = gcd(slope, 2)
    residue = entries[0][0] % (2//g)
    a = (start+residue*slope)//2
    b = slope//g
    numbers = [n for _, n in entries]
    positions = [t//(2//g) for t, _ in entries]
    modulus, (word,) = pack(numbers, [positions])
    state = joint(a, word, b, modulus)
    result = powmod(state, q, modulus)
    return [result % n for n in numbers]


def mixed(q, base, slope, entries):
    """Two address words handle a batch of arbitrary pairwise coprime labels."""
    a, parity = divmod(base, 2)
    b, odd = divmod(slope, 2)
    numbers = [n for t, i, n in entries]
    rows = [t for t, i, n in entries]
    shifts = [(parity+odd*t+i)//2 for t, i, n in entries]
    modulus, (word, correction) = pack(numbers, [rows, shifts])
    state = joint(a, word, b, modulus)*correction % modulus
    result = powmod(state, q, modulus)
    return [result % n for n in numbers]


def singles(entries, binary):
    output = []
    for _, n in entries:
        exponent = (n-1)//2
        if binary:
            value = joint(exponent, mpz(1), mpz(0), n)
        else:
            value = powmod(2, exponent, n)
        output.append(value)
    return output


def tiny():
    """Exhaust small columns, including noninvertible address weights."""
    q = mpz(17)
    checked = skipped = 0
    for start in map(mpz, range(64, 128)):
        for slope in map(mpz, range(1, 17)):
            labels = [1+q*(start+t*slope) for t in range(7)]
            entries = [(t, n) for t, n in enumerate(labels) if gcd(n, 210) == 1]
            if not entries:
                continue
            if gcd(1+q*start, slope) != 1:
                assert not any(fmpz(int(n)).is_prime() for n in labels)
                skipped += 1
            else:
                assert column(q, start, slope, entries) == singles(entries, False)
                checked += 1
    print("Tiny nonempty columns evaluated, all-composite columns skipped", checked, skipped)
    assert skipped > 0


def reduced():
    rng = Random(433_000)
    factors = [1_099_511_628_029, 1_099_511_645_161]
    assert all(fmpz(p).is_prime() for p in factors)
    q = mpz(prod(factors)*factors[0])
    target = 1 << 356
    d = (target+q-1)//q
    assert 3*target < q**3
    wheel = prod(small_primes(3001))
    groups = []
    repeats = hits = verified = mixed_count = 0
    for parity in (0, 1):
        base = d+rng.randrange(int(d))
        slope = mpz(rng.randint(1, int(d >> 48)))
        if slope % 2 != parity:
            slope += 1
        assert slope <= d >> 48
        rows = [0, 0, 2047]+[rng.randrange(2048) for _ in range(765)]
        pool = []
        for i in range(4):
            start = base+i
            addresses = [t for t in rows if gcd(1+q*(start+t*slope), wheel) == 1]
            if not addresses:
                continue
            assert gcd(1+q*start, slope) == 1
            unique = list(dict.fromkeys(addresses))
            repeats += len(addresses)-len(unique)
            entries = [(t, 1+q*(start+t*slope)) for t in unique[:32]]
            assert len(entries) == 32
            expected = singles(entries, False)
            assert column(q, start, slope, entries) == expected
            for (t, n), value in zip(entries, expected, strict=True):
                assert target < n < 3*target
                assert value == pow(2, (int(n)-1)//2, int(n))
                prime = bool(fmpz(int(n)).is_prime())
                passed = value == (-1 if n % 8 in (3, 5) else 1) % n
                assert passed or not prime
                hits += passed
                if passed:
                    witness = rng.randrange(1, int(n))
                    ok = prove(int(n), factors, 1, witness)
                    assert ok == (prime and all(pow(witness, (int(n)-1)//p, int(n)) != 1
                                               for p in factors))
                    verified += ok
                pool.append((t, i, n))
            groups.append((start, slope, entries, expected))
        rng.shuffle(pool)
        for index in range(0, len(pool), 8):
            batch = pool[index:index+8]
            actual = mixed(q, base, slope, batch)
            assert actual == [powmod(2, (n-1)//2, n) for _, _, n in batch]
            mixed_count += 1
    print("Columns, duplicates screened, Euler passes, proofs, mixed batches",
          len(groups), repeats, hits, verified, mixed_count)
    return q, groups


def benchmark(q, groups):
    methods = ("GMP", "binary", 2, 4, 8, 16, 32)
    timings = {method: [] for method in methods}
    for turn in (0, 2, 5):
        for method in methods[turn:]+methods[:turn]:
            start_time = process_time()
            for start, slope, entries, expected in groups:
                if isinstance(method, int):
                    actual = []
                    for first in range(0, len(entries), method):
                        actual.extend(column(q, start, slope, entries[first:first+method]))
                else:
                    actual = singles(entries, method == "binary")
                assert actual == expected
            timings[method].append(1000*(process_time()-start_time))
    for method, values in timings.items():
        print("Method, median ms, ratio vs GMP",
              method, round(median(values), 4), round(median(values)/median(timings["GMP"]), 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start_time = process_time()
    budget()
    tiny()
    benchmark(*reduced())
    print("CPU seconds", round(process_time()-start_time, 4))
