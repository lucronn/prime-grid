"""Project the scaled stopping probabilities to the dyadic quotient of units."""

from time import process_time
from flint import ctx, fmpz

from proth_cm58wrapcollision import FIRST, SIZE, M


def projection(p, k, n):
    mod = 4*n
    subgroup = sorted({pow(t, n, p) for t in range(1, p)})
    assert len(subgroup) == k
    period = 1
    x = 3
    while x != 1:
        x = 3*x % p
        period += 1
    assert period % n == 0
    denominator = (3**period-1)//mod
    assert denominator % 2
    weight = [0]*p
    value = pow(denominator, -1, mod)
    inverse = pow(3, -1, p)
    x = inverse
    for _ in range(period):
        weight[x] = value
        x = x*inverse % p
        value = 3*value % mod

    interval = []
    coefficients = []
    seen = set()
    x = 1
    for j in range(n):
        coset = [x*t % p for t in subgroup]
        assert sum(coset) % p == 0 and not seen.intersection(coset)
        seen.update(coset)
        interval.append(sum(3*t < p for t in coset))
        coefficients.append(sum(weight[t] for t in coset) % mod)
        for slope, shift, divisor in ((1, 0, 1), (-3, 5, 7), (p+11, 73, 101)):
            frac = sum((slope*t*divisor+p*shift) % (p*divisor) for t in coset)
            assert frac % (p*divisor) == p*(k*shift % divisor)
        x = x*3 % p

    assert len(seen) == p-1
    assert sum(interval) % 2 and len(set(coefficients)) == n
    assert all(3*coefficients[j] % mod == coefficients[j-1] for j in range(n))
    # Compare the projected source at the identity with the full weighted sum.
    at_one = sum(a*b for a, b in zip(coefficients, interval, strict=True)) % mod
    direct = sum(weight[t] for t in range(1, p) if weight[t]
                 for s in subgroup if 3*(s*t % p) < p) % mod
    assert at_one == direct and at_one % 2
    for j in {1, n//2, n-1}:
        projected = sum(coefficients[i]*interval[(i+j) % n] for i in range(n))
        assert projected % mod == at_one*pow(3, j, mod) % mod
    return (p-1)//period


def main():
    ctx.threads = 1
    start = process_time()
    primes = cosets = cycles = 0
    for p in range(17, 20001, 24):
        n = (p-1) & (1-p)
        k = (p-1)//n
        if not 1 < k < n or not fmpz(p).is_prime():
            continue
        cycles += projection(p, k, n)
        primes += 1
        cosets += n
    print("Primes, cycles, projected cosets, profiles", primes, cycles, cosets, 3*cosets)
    largest = 29*(FIRST+6*(SIZE-1))**2
    assert largest+1 < 2**63
    print("Largest k and minimum number of subset sums", largest, (M+62)//63)
    print("CPU", process_time()-start)


if __name__ == "__main__":
    main()

