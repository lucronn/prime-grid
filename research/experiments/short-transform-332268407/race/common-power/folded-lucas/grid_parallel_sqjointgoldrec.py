"""Check an order certificate and a batch recurrence on the sparse progression."""

from math import prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_sqjointgoldhold import EXPONENT, OFFSET, POWER, screen, size_checks


def order_threshold(h, b, width):
    """Check the two base-three blocks used to exclude proper divisors."""
    k = 2*h//5
    assert 2*h-5*k == 3
    low_modulus = fmpz(3)**(h-2*k)
    c = low_modulus*(low_modulus//27)
    z = (fmpz(12) << b)+4
    high, low = divmod(z, low_modulus)
    middle = high % c
    assert z+8*(width-1) < fmpz(13) << b
    assert b*arb(2).log()+arb(104).log() < h*arb(3).log()
    assert 3*low > low_modulus and low+8*(width-1) < low_modulus
    assert c < 16*middle < 15*c
    print("h, r, floor(10000 times low and middle ratios)",
          h, h-k, int(10000*low//low_modulus), int(10000*middle//c))
    return h-k


def target():
    size_checks()
    width = 1 << 22
    r = order_threshold(POWER, OFFSET, width)
    assert r == 63_511_446 and POWER % 2 and OFFSET % 2 == 0
    # The next possible 3 times a square is beyond every u in this prefix.
    assert 2*width-1 < 3*(2*(1 << 24)+1) and OFFSET//2 > 24

    def first_multiple(v):
        modulus = 3**v
        return (-(3*pow(2, OFFSET, modulus)+1)*pow(2, -1, modulus)) % modulus

    max_v = 14
    assert first_multiple(max_v) == 487_141 < width
    assert first_multiple(max_v+1) == 10_053_079 >= width
    bits = 1024
    d = (EXPONENT-1)//bits
    log2 = arb(2).log()
    # Rosser and Schoenfeld bounds for the prime count at the two endpoints.
    assert 1/(bits*log2)-arb("1.25506")/(2*(bits-1)*log2) > arb(1)/(4*bits)
    subgroup_bits = EXPONENT-(POWER-r+1-max_v)*arb(3).log()/log2
    log_miss = arb(d).log()/log2+subgroup_bits/d-(bits-2-arb(bits).log()/log2)
    assert d == 327_679 and log_miss+22 < -152
    print("Log2 miss probability bounds, one label and whole prefix",
          float(log_miss), float(log_miss+22))

    survivors, _ = screen()
    aggregate = int(survivors.sum())*(EXPONENT-1)-22*(width-1)
    write_years = aggregate*(EXPONENT-2)/(8*320e9*31557600)
    print("LCM lower bound in bits, TB, dense write years",
          aggregate, aggregate/8e12, write_years)
    assert aggregate > 21.46*8e12 and write_years > 713


def recurrence(labels, base, h, r, u0, width):
    modulus = fmpz(1)
    for m in labels:
        modulus = modulus.lcm(m)
    continuation = 3**(h-r+1)
    t = pow(fmpz(base), 4*3**(r-1), modulus)
    step = t*t % modulus
    final_step = pow(step, continuation, modulus)
    x = pow(t, u0, modulus)
    y = pow(x, continuation, modulus)

    lower = upper = fmpz(1)
    for i in range(width):
        lower = lower*(x-1) % modulus
        upper = upper*(y-1) % modulus
        if i+1 < width:
            x = x*step % modulus
            y = y*final_step % modulus
    first = lower.gcd(modulus)
    last = upper.gcd(modulus)
    assert last % first == 0
    return last//first


def separate(labels, base, h, r):
    answer = fmpz(1)
    continuation = 3**(h-r+1)
    for m in labels:
        x = pow(fmpz(base), (m-1)//continuation, m)
        if x != 1 and pow(x, continuation, m) == 1:
            answer *= m
    return answer


def reference(primes, base, h, r, u0, width):
    """Independent scalar powers at prime moduli, including every cross term."""
    answer = 1
    for p in primes:
        if base % p == 0:
            continue
        if all(pow(base, 4*(u0+2*i)*3**(r-1), p) != 1 for i in range(width)):
            answer *= p
            # Supply and verify a shortened order certificate independently.
            witness = pow(base, 4*((p-1)//(4*3**h)), p)
            x = pow(witness, 3**(r-1), p)
            for _ in range(h-r+1):
                if (x*x+x+1) % p == 0:
                    break
                witness = pow(witness, 3, p)
                x = pow(x, 3, p)
            else:
                raise AssertionError("Missing order witness")
            x = pow(witness, 3**(r-1), p)
            assert (x*x+x+1) % p == 0
    return answer


def reduced():
    width = 48
    total_primes = total_labels = groups = shared = 0
    aggregate_times = []
    separate_times = []
    for h in (34, 39, 44, 54, 59, 69, 79, 84, 94):
        b = (3**h).bit_length()-8
        r = order_threshold(h, b, width)
        u0 = (3 << b)+1
        row = [1+4*fmpz(3)**h*(u0+2*i) for i in range(width)]
        for labels in (row[::2], row[1::2]):
            primes = [int(m) for m in labels if m.is_prime()]
            total_labels += len(labels)
            total_primes += len(primes)
            groups += 1
            shared += any(m.gcd(n) != 1 for i, m in enumerate(labels) for n in labels[:i])
            expected = reference(primes, 2, h, r, u0, width)
            assert expected == prod(primes)
            for method, timings in (
                (lambda: recurrence(labels, 2, h, r, u0, width), aggregate_times),
                (lambda: separate(labels, 2, h, r), separate_times),
            ):
                runs = []
                for _ in range(3):
                    start = process_time()
                    result = method()
                    runs.append(process_time()-start)
                    assert result == expected
                timings.append(median(runs))
        if h == 34:
            # Force a pure order 3^r at j=17. Another position kills the batch hit.
            p = int(row[17])
            special = pow(2, (p-1)//(3**r), p)
            assert fmpz(p).is_prime() and pow(special, 3**(r-1), p) != 1
            assert separate([row[17]], special, h, r) == p
            assert recurrence([row[17]], special, h, r, u0, width) == 1
            assert reference([p], special, h, r, u0, width) == 1
            print("Forced cross-term loss at h=34, i=17 verified")
    print("Labels, primes, groups, groups with common factors",
          total_labels, total_primes, groups, shared)
    print("Sum of median CPU ms, recurrence and separate",
          1000*sum(aggregate_times), 1000*sum(separate_times))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    started = process_time()
    target()
    reduced()
    print("Total CPU seconds", round(process_time()-started, 3))
