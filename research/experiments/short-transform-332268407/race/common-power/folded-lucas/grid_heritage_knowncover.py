"""Common exclusion product for the radix grid and bounds on its exponent cost."""
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import mpz, powmod

from grid_heritage_menu import D, H, setup
from grid_record_gfn import RECORDS
from grid_strip_holdout import small_primes


def public_base(modulus):
    """One shared square multiplier, evaluated without expanding the public primes."""
    base = mpz(3)
    for e, k in RECORDS:
        prime = (1+k*powmod(2, e, modulus)) % modulus
        base = base*prime**2 % modulus
    return base


def controls():
    total = prime_count = 0
    common_time = direct_time = 0.0
    distinct = {}
    for degree, maximum in [(2, 9), (4, 5), (8, 2)]:
        for h in range(2, maximum+1):
            labels = [1+(t << h)**degree for t in range(1, 1 << h, 2) if t % 3]
            modulus = prod(labels)
            limit = isqrt(labels[-1])
            stride = 2*degree
            bound = (limit-1)//stride
            start = process_time()
            prime_powers = []
            for p in small_primes(bound):
                power = p
                while power*p <= bound:
                    power *= p
                prime_powers.append(power)
            exponent = stride*prod(map(mpz, prime_powers))
            assert exponent % (1 << (h*degree)) and len(RECORDS) == 23
            base = public_base(modulus)
            common = base*(powmod(base, exponent, modulus)-1) % modulus
            passed = [gcd(common, n) == 1 for n in labels]
            common_time += process_time()-start
            start = process_time()
            direct = [powmod(3, (n-1)//2, n) == n-1 for n in labels]
            direct_time += process_time()-start
            assert passed == direct == [bool(fmpz(n).is_prime()) for n in labels]
            distinct.update(zip(labels, passed, strict=True))
            # Independently replace the interval LCM with the least multiple
            # covering q-1 at all eligible primes below the global square root.
            shorter = mpz(1)
            for q in small_primes(limit):
                if (q-1) % stride == 0:
                    assert exponent % (q-1) == 0
                    shorter *= (q-1)//gcd(shorter, q-1)
            assert exponent % shorter == 0
            common = base*(powmod(base, shorter, modulus)-1) % modulus
            assert passed == [gcd(common, n) == 1 for n in labels]
            if h == maximum:
                print("degree, h, labels, primes, exponent bits, restricted bits",
                      degree, h, len(labels), sum(passed), exponent.bit_length(), shorter.bit_length())
            total += len(labels)
            prime_count += sum(passed)
    assert (total, prime_count, len(distinct), sum(distinct.values())) == (361, 62, 351, 57)
    print("Total, prime positions, distinct labels, distinct primes",
          total, prime_count, len(distinct), sum(distinct.values()))
    print("Common and separate CPU s", common_time, direct_time)


def signed_check():
    """Compare a full signed product with a direct order check at small q."""
    stride = 16
    exponent = stride*3*5*7
    trials = covered = 0
    for q in small_primes(16_384):
        if (q-1) % stride:
            continue
        trials += 1
        records = [(1+k*pow(2, e, q)) % q for e, k in RECORDS[:4]]
        powers = [pow(p, 2*exponent, q) for p in records]
        test = 1
        direct = False
        for signs in product((-1, 0, 1), repeat=4):
            left = pow(3, exponent, q)
            right = 1
            base = 3
            for sign, p, power in zip(signs, records, powers, strict=True):
                if sign == 1:
                    left = left*power % q
                if sign == -1:
                    right = right*power % q
                base = base*pow(p, 2*sign, q) % q
            test = test*(left-right) % q
            direct |= powmod(base, gcd(q-1, exponent), q) == 1
        assert (test == 0) == direct
        covered += direct
    print("Eligible q through 16,384, covered by 81 signed words", trials, covered)


def bounds():
    rows, columns, _ = setup()
    assert (D, H) == (2**22, 40)
    two = arb(2)
    a = two.log()
    low = arb(int(rows[0]*columns[0]) << H)
    high = arb(int(rows[-1]*columns[-1]) << H)
    bits = 166_096_400
    assert D*low.log()/(2*a) > bits
    upper = D*high.log()/(2*a)
    assert 167_771_559 < upper < 167_771_560-0.01 < H*D
    print("Max square root log2, ignoring final +1", upper)

    # The only possible real exceptional characters at 2^23
    # come from conductors 4 or 8 and have positive L(s) on (0,1).
    r = arb("9.645908801")
    left = (bits-32)*a
    assert 500*arb(10).log() < left and 4*r*(23*a)**2 < left
    t = (left/r).sqrt()
    error = arb("1.4579")*D*t*(-t).exp()+arb("1.001")*D*(-left/2).exp()
    assert error < two**-4000
    print("BMOR maximum relative error log2", error.log()/a)
    assert 3**5000 < 2**7925 and 2*5000*136_279_841+2 < 2**41
    assert 3**23 < 2**37 and 2*sum(e+k.bit_length() for e, k in RECORDS)+2 < 2**28
    assert arb(4).log()+3*two.sqrt() < 6
    scale = (bits-23)*a
    charge = 1-error-(1+error)*two**-32
    exceptional = two**(7966+22)*(-bits*a/5000).exp()
    assert exceptional < two**-20000
    for c_text, budget, threshold in [("0.22115", 36_730_000, "0.4999"),
                                       ("0.39346", 65_350_000, "0.999999")]:
        c = arb(c_text)
        upper = 23*(1+error)/(bits-32) + 2*(-(1-c).log()+12/((1-c)*scale))
        upper += a*(budget*a-c*scale).exp()/2
        lower = (charge-exceptional)*arb(threshold)
        assert upper < lower
        print("Log2 bit budget, upper and necessary weighted mass", budget, upper, lower)

    # Bound local density credit even without a complete proof.
    for count, b, cutoff, ceiling in [(23, 126, 585, 3200), (5000, 8028, 8378, 192000)]:
        # Choose z^2 = t/2^b in the small-order exception bound.
        heights = 65 if count == 23 else 7966
        assert b >= heights+60
        u = (cutoff-23)*a
        initial = 2*(1/u+(u/(22*a)).log())
        m = 163*a
        v = b*a
        x, z = cutoff*a, 2**28*a
        tail = (z-x)*D/two**60
        tail += 4*(m+6)/(v-m)*((x-m)/(x-v)).log()
        tail += ((z-v)/(x-v)).log()/4096
        tail += D/two**60 + (4*(m+6)/(z-m)+1/arb(4096))/(z-v)
        growth = ((initial+tail+arb(count)*D/two**45)/(1-two**-22)).exp()
        probability = growth*arb.const_euler().exp()*45/(2*bits)
        assert growth < ceiling and 1-(1-probability)**14 < arb("0.5")
        print("Bases from records, credit bound, 14 independent trials", count,
              growth, 1-(1-probability)**14)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 160
    bounds()
    controls()
    signed_check()
