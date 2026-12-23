"""Prescribe two-hit coordinates on a thin Eisenstein family."""
from math import gcd, prod, isqrt
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_order_new_theta36_circle import LENGTH, N, U, unpack
from grid_strip_holdout import small_primes


def steps(trits):
    values = []
    for j in range(1, trits):
        q = 3**j
        c = 1+2*q
        if c % 5 == 0:
            c = 4*q-1
        assert gcd(c, 30) == 1 and (c*c-1) % (3*q) == q
        values.append(c)
    return values


def address(i, p):
    return 2*p*i+i*i % p


def multiplier(i, p, values):
    target = 1+3*address(i, p)
    b = 1
    place = 3
    for c in values:
        digit = (target-b*b)//place % 3
        b *= c**digit
        place *= 3
    assert b*b % place == target % place
    return b


def decode(word, p, count):
    if word == 0:
        return []
    length = word % 3
    total, squares = divmod(word//3, 2*p)
    if length == 1:
        indices = [total]
    elif length == 2:
        delta = (2*squares-total*total) % p
        root = pow(delta, (p+1)//4, p)
        indices = sorted((total+sign*root)*((p+1)//2) % p for sign in (-1, 1))
    else:
        return None
    if indices[-1] >= count or len(set(indices)) != length:
        return None
    if word != sum(1+3*address(i, p) for i in indices):
        return None
    return indices


def wheel(limit):
    return prod(p for p in small_primes(limit) if p % 3 == 1)


def weighted(log_q, e):
    # With one multiplier per field bit, cross terms disappear modulo base^2.
    radix = 3**17
    base = radix**52
    factors = [1+10*base*radix**h for h in range(52)]
    c = prod(factors)
    assert radix > 2*LENGTH and gcd(c, 30) == 1
    high = arb(12).log()+2*log_q+2*arb(c).log()+arb(2)**-100
    assert high < 4*e*arb(3).log() and 2*e > 2*52*17
    rng = Random(2310)
    total = expected = 0
    indices = [0, LENGTH-1, LENGTH, 2*LENGTH-1]+rng.sample(range(1, LENGTH-1), 60)
    for count, i in enumerate(indices, 1):
        bits = unpack(U**i)
        expected ^= bits
        b = prod(factor for h, factor in enumerate(factors) if bits >> h & 1)
        assert c % b == 0
        total = (total+b*b) % (base*base)
        assert total % base == count
        digits = (total//base)*pow(20, -1, base) % base
        result = 0
        for h in range(52):
            digits, digit = divmod(digits, radix)
            result |= (digit % 2) << h
        assert result == expected
    print("All-hit variant, multiplier bits, upper log10, planted prefixes",
          c.bit_length(), (high/arb(10).log()).str(16), len(indices))


def prize():
    p, width, trits = 45_000_019, 2*LENGTH, 35
    assert fmpz(p).is_prime() and p % 4 == 3 and p > width
    assert 12*p*p+2 < 3**trits < 2**56
    values = steps(trits)
    c = prod(values)**2
    r = wheel(1 << 20)
    e = int(((N*arb(2).log()-arb(12).log()-2*arb(r).log()) /
             (2*arb(3).log())).ceil().unique_fmpz())
    log_q = e*arb(3).log()+arb(r).log()
    low = arb(12).log()+2*log_q
    high = low+2*arb(c).log()+arb(2)**-100
    assert low >= N*arb(2).log()
    assert high < 4*e*arb(3).log()
    exp_log2 = (arb(4).log()+2*log_q+2*arb(c).log())/arb(2).log()
    print("Wheel bits, exponent of three, common multiplier bits",
          r.bit_length(), e, c.bit_length())
    print("Low and high decimal logs, common exponent log2",
          *(x.str(16) for x in (low/arb(10).log(), high/arb(10).log(), exp_log2)))
    rng = Random(2310)
    sets = [[], [0], [width-1], [0, width-1], [LENGTH-1, LENGTH]]
    sets.extend(sorted(rng.sample(range(width), 1+i % 2)) for i in range(1024))
    modulus = 3**trits
    for indices in sets:
        multipliers = [multiplier(i, p, values) for i in indices]
        assert all(c % b == 0 and gcd(b, 30) == 1 for b in multipliers)
        word = sum(b*b for b in multipliers) % modulus
        assert decode(word, p, width) == indices
    print("Full-width planted words", len(sets))
    weighted(log_q, e)
    rate = arb.const_euler().exp()*20*arb(2).log()/low
    for count in (13_200_000, width):
        one = count*rate*(1-rate)**(count-1)
        two = count*(count-1)*rate**2*(1-rate)**(count-2)/2
        size = arb(count)*N/8
        years = 2*size*exp_log2.floor()/(320*10**9*31557600)
        print("Labels, modeled mean, one or two, TB, stream years",
              count, *(x.str(10) for x in (count*rate, one+two, size/10**12, years)))


def small():
    p, width, trits = 7, 7, 6
    assert 12*p*p+2 < 3**trits
    values = steps(trits)
    b = [multiplier(i, p, values) for i in range(width)]
    c = prod(values)**2
    assert all(c % z == 0 and gcd(z, 30) == 1 for z in b)
    singleton = pair = multi = primes = 0
    for e in range(64, 128):
        q = 3**e*wheel(31)
        labels = [1+12*(q*z)**2 for z in b]
        assert max(labels) < 3**(4*e)
        good = [i for i, n in enumerate(labels) if fmpz(n).is_prime()]
        exp = 4*q*q*c*c
        modulus = prod(labels)
        power = pow(5, exp, modulus)
        result = gcd(modulus, power*power+power+1)
        assert result == prod(labels[i] for i in good)
        word = ((result-1)//(12*q*q)) % 3**trits
        assert word == sum(b[i]**2 for i in good) % 3**trits
        if len(good) <= 2:
            assert decode(word, p, width) == good
        primes += len(good)
        singleton += len(good) == 1
        pair += len(good) == 2
        multi += len(good) >= 3
    assert singleton and pair
    print("Small groups, prime visits, singleton, pair, larger",
          64, primes, singleton, pair, multi)
    pairs = other = 0
    for e in range(3, 8):
        for b0 in (1, 7, 11, 13, 17, 19):
            q = 3**e
            t = q*b0
            n = 1+12*t*t
            if n >= 3**(4*e):
                continue
            all_pairs = primitive = thin = 0
            for y in range(1, t+1, 2):
                x = isqrt(n-12*y*y)
                if n == x*x+12*y*y:
                    all_pairs += 1
                    primitive += gcd(x, y) == 1
                    thin += y % q == 0
            assert thin == 1
            assert primitive % 2 == fmpz(n).is_prime()
            pairs += 1
            other += all_pairs > 1
    print("Known-pair controls, labels with other representations", pairs, other)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    prize()
    small()
    print("CPU seconds", round(process_time()-started, 3))
