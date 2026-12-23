"""A prime-power multiplier on the 23-Proth fourth-root certificate."""

from hashlib import sha256
from math import ceil, expm1, gcd, log, log1p, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_record_gfn import RECORDS, verify
from grid_strip_holdout import small_primes


BOUND = 1 << 30
CUTOFF = 16_381


def valuation(x):
    return (x & -x).bit_length()-1


def identity_checks():
    checked = 0
    for x in range(2, 66, 4):
        m = x*x
        length = m*m-2
        last, current = 0, 1
        previous_w, w = 1, length+1
        for j in range(2, 130):
            last, current = current, m*current-last
            low, high = current-last, current+last
            assert 1 < low < high and low*high == w and gcd(low, high) == 1
            assert max(valuation(low-1), valuation(high-1)) <= 2+valuation(j//2)
            previous_w, w = w, length*w-previous_w
            checked += 1
    print("Recurrence checks", checked)


def small_cases():
    fixed = [1 + (k << 10) for k in range(1, 100) if fmpz(1 + (k << 10)).is_prime()]
    checked = prime_count = retries = 0
    for p in fixed[:8]:
        for w in small_primes(89):
            if w == 2:
                continue
            for exponent in (1, 2, 3):
                power = w**exponent
                f = 2*p*power
                assert f.bit_length() < 1 << 7
                n = f**4+1
                prime = bool(fmpz(n).is_prime())
                for seed in range(2, 66 if prime else 4):
                    z = pow(seed, (n-1)//p, n)
                    y = pow(seed, (n-1)//power, n)
                    last = pow(y, power//w, n)
                    valid = verify(n, [p, w], [z, last])
                    if valid:
                        assert not verify(n, [p, w], [z, 1])
                        retries += seed > 2
                        break
                assert valid == prime
                prime_count += prime
                checked += 1
    print("Scaled labels, prime certificates, retries", checked, prime_count, retries)


def strikes(primes):
    """Four forbidden classes in the odd index i, w=2i+1."""
    result = []
    for q in primes:
        if q % 8 != 1:
            continue
        residue = 2
        for e, k in RECORDS:
            residue = residue*(1+k*pow(2, e, q)) % q
        inverse = pow(residue, -1, q)
        z = next(z for z in range(2, q) if pow(z, (q-1)//2, q) == q-1)
        root = pow(z, (q-1)//8, q)
        classes = {((pow(root, j, q)*inverse-1)*pow(2, -1, q)) % q
                   for j in (1, 3, 5, 7)}
        assert len(classes) == 4
        assert all((1+pow((2*i+1)*residue, 4, q)) % q == 0 for i in classes)
        if q <= 521:
            assert classes == {i for i in range(q) if ((2*i+1)*residue)**4 % q == q-1}
        result.extend((q, i) for i in classes)
    return result


def supply():
    trial_primes = list(small_primes(CUTOFF))
    classes = strikes(trial_primes)
    prime_starts = [(p, p*p//2) for p in small_primes(32768) if p > 2]
    # Independent direct checks at selected w using one product of trial primes.
    modulus = prod(q for q in trial_primes if q % 8 == 1)
    coefficient = 2
    for e, k in RECORDS:
        coefficient = coefficient*(1+k*pow(2, e, modulus)) % modulus
    digest = sha256()
    raw = surviving = 0
    lowest = highest = None
    block = 1 << 20
    for first in range(0, BOUND//2, block):
        mask = bytearray([1])*block
        if first == 0:
            mask[0] = 0
        for p, initial in prime_starts:
            if initial >= first+block:
                break
            start = max(initial-first, (initial-first) % p)
            mask[start::p] = bytes(len(range(start, block, p)))
        raw += mask.count(1)
        for q, offset in classes:
            start = (offset-first) % q
            mask[start::q] = bytes(len(range(start, block, q)))
        surviving += mask.count(1)
        left, right = mask.index(1), mask.rindex(1)
        for index in (left, block//2, right):
            w = 2*(first+index)+1
            expected = fmpz(w).is_prime() and gcd(1+(w*coefficient)**4, modulus) == 1
            assert bool(mask[index]) == bool(expected)
        if lowest is None:
            lowest = 2*(first+left)+1
        highest = 2*(first+right)+1
        digest.update(mask)
    assert raw == 54_400_027
    assert surviving == 16_389_920 and (lowest, highest) == (5, 1_073_741_789)
    assert digest.hexdigest() == "caeb4eb09b71de6b1c5d257a06b91f0a90848082ba6ea91d52c94fbe7b8d1ae2"
    print("Strike classes, odd primes, survivors", len(classes), raw, surviving)
    print("First, last, mask digest", lowest, highest, digest.hexdigest())
    logarithm = sum(e*arb(2).log()+arb(k).log() for e, k in RECORDS)
    for w, expected in ((lowest, 100_000_009), (highest, 100_000_043)):
        digits = 4*(logarithm+arb(2*w).log())/arb(10).log()
        assert expected-1 < digits < expected-arb(2)**-180
        print("Lower bound log10 N", digits)
    assert (logarithm+arb(2*BOUND).log())/arb(2).log() + arb(2)**-180 < 1 << 28
    rate = prod(q/(q-1) for q in trial_primes)/(332_192_900*log(2))
    print("Model rate, trials, chance", rate, ceil(log(0.5)/log1p(-rate)),
          -expm1(surviving*log1p(-rate)))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 140
    start = process_time()
    identity_checks()
    small_cases()
    supply()
    print("CPU seconds", round(process_time()-start, 3))
