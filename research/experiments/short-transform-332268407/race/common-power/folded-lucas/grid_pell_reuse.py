"""What do partial base-five tests expose on the sextic progression?"""
from math import factorial, gcd, prod, sqrt

import numpy as np
from flint import arb, ctx, fmpz, fmpz_poly

from grid_pell_six import S, SEXTIC, value
from grid_parallel_sqjointgoldsanity import primes_through


EXTRA = 7_700_000
LENGTH = EXTRA+25
STEPS = 3019
BIG = 600_000
ODD = 65_536


def fixed_base():
    log2 = arb(2).log()
    assert arb(5).log()*(1 << 27) < 332_000_000*log2
    period = 4_870_000
    assert arb(5).log()*(1 << 21) < period*log2
    remaining = LENGTH-period-1
    z = 1_340_000
    level = z+511*128
    assert 2*level+10*level.bit_length() < remaining-1000
    assert 10+511*131 < remaining-1000
    lost = (6*arb(period)/(128*(2**128-1))).exp()
    main = arb(97)*(arb(3)/(2**128)).exp()*lost
    cap = main*(1+arb(2)**-500)/(arb("0.31559")*z*log2-1)
    assert cap < arb("0.000331")
    print("Uniform cap for each fixed sign class", cap)
    assert -log2/(1-cap).log() > 2094


def moments():
    log2 = arb(2).log()
    assert abs(fmpz_poly(SEXTIC).discriminant()) == 2**26 * 11**17
    assert (S-EXTRA) % 4 == 0 and value(1) % 5 == 3
    assert 332_000_000*log2 < 100_000_000*arb(10).log()
    assert 100_000_001*arb(10).log() < 332_193_000*log2
    error = factorial(7)*729*21296/(2*arb.pi())**6/2**33
    lower = arb("0.31559")
    assert 6*(EXTRA+31)+10 < S-EXTRA
    assert LENGTH-7_000_000 > 1000
    for bits, length, threshold in ((BIG, 12, 330_000_000), (ODD, 64, 7_000_000)):
        mean = ((bits+22)*log2+1)*(lower+2*error)/((lower-2*error)*bits*log2)
        assert mean < arb("1.003")
        assert length*bits+512*131+10 < LENGTH-1000
        last = arb(threshold)/bits-length+1
        prob = 2*(mean/last)**length
        assert prob < arb(2)**-105
        print("Prime threshold bits, moment, upper probability", bits, length, prob)
    # One square divisor from an assumed large excess of multiplicities.
    assert (332_000_000-330_000_000)//2 > 300_000
    assert 300_000+BIG == 900_000
    assert 3**6 * 2**52 < 2**100
    assert 2*900_000+52 < LENGTH-1000
    # Mixed word and sign errors. An odd-multiplicity component handles
    # signs separately if the component used for words has even multiplicity.
    words, signs = STEPS+1, STEPS+2
    assert (arb(2)**28) > 2+332_193_000*log2
    assert (64+28)*words+signs+STEPS+6-BIG//2 < -16_000
    assert signs+STEPS+6-ODD//2 < -16_000
    for bits in (20, 128):
        zeros = 24*(2*bits+2)*arb(2)**-bits+arb(2)**-1000
        relative_error = arb(2)**-16000
        enrichment = (1+relative_error)/((1-relative_error)*(1-zeros-arb(2)**-102))
        assert enrichment < (arb("1.001") if bits == 20 else 1+arb(2)**-100)
        print("Screen bits, upper bound on relative gain", bits, enrichment-1)


def samples(s, count, wheel):
    labels, words, signs = [], [], []
    for i in range(count):
        n = value((100_001+10*i) << s)
        if gcd(n, wheel) != 1:
            continue
        row, characters = [], []
        modulus = fmpz(n)
        x = fmpz(5)
        for j in range(16):
            if j >= 8:
                row.append(int(x) % (1 << 64))
                characters.extend([(x-1).jacobi(modulus), (x+1).jacobi(modulus)])
            x = x*x % modulus
        words.append(row)
        signs.append(characters)
        labels.append(modulus)
    bits = np.unpackbits(np.array(words, dtype="<u8").view(np.uint8), axis=1)
    return labels, np.column_stack((bits, np.array(signs, dtype=np.int16)))


def holdout():
    wheel = prod(primes_through(1024))
    fitted = np.zeros(528)
    rng = np.random.default_rng(8421)
    for s in (16, 20, 24, 28):
        labels, features = samples(s, 8192, wheel)
        count = len(labels)
        picks = count//10
        order = np.lexsort((rng.random(count), -(features @ fitted)))
        prime = np.array([bool(n.is_prime()) for n in labels])
        for n in (labels[i] for i in np.flatnonzero(prime)):
            assert pow(fmpz(5), (n-1)//2, n) == n-1
        if s <= 20:
            fitted += (prime-prime.mean()) @ features
            continue
        expected = prime.mean()*picks
        sd = sqrt(expected*(1-prime.mean())*(count-picks)/(count-1))
        print("Held-out s, total, primes, picks, hits, expectation, reference SD",
              s, count, prime.sum(), picks, int(prime[order[:picks]].sum()), expected, sd)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec, ctx.threads = 140, 1
    fixed_base()
    moments()
    holdout()
