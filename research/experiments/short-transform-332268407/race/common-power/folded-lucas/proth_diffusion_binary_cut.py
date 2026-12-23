"""Sum all upper binary choices against the unrestricted first row of the section tower."""

from collections import Counter
from functools import cache
from hashlib import sha256
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_cm import cm_mask
from proth_eta import COUNT, EXPONENT
from proth_eta_paths import substitute


def spread_table():
    """Map binary digits to base-four digits, including a terminal sentinel."""
    costs = [0]
    for i in range(15):
        costs += [v + (1 << (2*i)) for v in costs]
    costs.append(1 << 30)
    return costs


COST = spread_table()


def base_case(m, a, b):
    out = [0, 0]
    stop = 2 + isqrt(3*((b << m)+1))
    assert stop <= len(COST)
    for x in range(1, stop):
        sigma = x & -x
        if sigma.bit_length() % 2 == 0:
            continue
        low = x - sigma - 4*COST[x]
        y = (a << m) + low
        z = (b << m) + low + 2*x
        if z >= 0 and not y & z:
            out[int(y < 0)] += 1
    return tuple(out)


def split(m, b):
    n = m//2-1
    high_bound = b << (m % 2)
    assert high_bound < COST[-1]
    assert (3*(isqrt(3*high_bound)+1)).bit_length() <= n+1
    return n, high_bound


@cache
def lower(n, x):
    """Both signs for a fixed nonzero upper word x, including empty remainder."""
    positive, negative = solve(n, x, 3*x)
    sigma = x & -x
    if (n+sigma.bit_length()-1) % 2 == 0 and not (x-sigma) & (3*x-sigma):
        positive += 1
    return positive, negative


def solve(m, a, b):
    if m <= 12:
        return base_case(m, a, b)
    n, hi_b = split(m, b)
    hi_a = a << (m % 2)
    out = [0, 0]
    for x in range(1, len(COST)):
        first = hi_a-COST[x]
        second = hi_b-COST[x]
        if second < 0:
            break
        if not first & second:
            out[int(first < 0)] += lower(n, x)[0]
        if not (first-1) & second:
            out[int(first <= 0)] += lower(n, x)[1]
    return tuple(out)


def row(m, height):
    """Invert the top split for all transformed indices u at once."""
    n, limit = split(m, height)
    scale = 1 << (m % 2)
    values = Counter()
    for x in range(1, len(COST)):
        cost = COST[x]
        if cost > limit:
            break
        positive, negative = lower(n, x)
        if positive and cost % scale == 0:
            values[cost//scale] += positive
        if negative:
            power = 1
            while power + cost <= limit:
                if (power + cost) % scale == 0:
                    values[(power + cost)//scale] += negative
                power *= 2
    for i in range(m % 2, height.bit_length(), 2):
        values[1 << i] += 1
    return values


def explicit(m, height):
    """Check separate upper monomials and the Fibonacci coefficients of R_1."""
    weight = 1 << height.bit_length()
    depth = (m+1+height.bit_length()+1)//2
    result = Counter()
    for x in range(1 << (depth-1)):
        cost = sum(4**i for i in range(x.bit_length()) if x >> i & 1)
        n = (weight << m)-2*x
        for u in range(1, height+1):
            p = (u << m) - 4*cost + x
            if p < 1:
                continue
            for s in range(0, p.bit_length(), 2):
                y = p - (1 << s)
                if 2*y < n and not y & (n-1-2*y):
                    result[u] += 1
    return result


def original(values, height):
    series = sum(1 << u for u, v in values.items() if u <= height and v % 2)
    return substitute(series, height+1)


def check():
    cases = 0
    for m in range(13, 18):
        height = 41
        assert explicit(m, height) == row(m, height)
        cases += height
    print("Transformed coefficients checked", cases)
    for exponent in (27, 93, 1175, 1191):
        values = row(exponent-4, 29)
        result = original(values, 29) >> 29
        number = fmpz(1+(29 << exponent))
        prime = pow(fmpz(3), (number-1)//2, number) == number-1
        assert prime == (exponent != 1191)
        if not prime:
            assert number % 82889 == 0 and number % (82889**2)
            assert fmpz(82889).is_prime()
            assert not fmpz(number//82889).is_square()
        assert not result
        print("Exponent, partial bit, full bit", exponent, result, int(prime))


def archive():
    lower.cache_clear()
    start = process_time()
    values = row(EXPONENT-4, 3*COUNT-1)
    elapsed = process_time()-start
    support = sorted(u for u, v in values.items() if v % 2)
    digest = sha256(b"".join(i.to_bytes(4, "little") for i in support)).hexdigest()
    assert digest == "d0d54945dca5397cb73f2db637a78ef94b73fb019c5b4c3c151e8345d894e590"
    assert (sum(values.values()), len(values), len(support), max(values.values())) == (
        97_854, 20_514, 14_504, 60,
    )
    print("Transformed row CPU, cached states", elapsed, lower.cache_info().currsize)
    print("Total paths, nonempty indices, odd indices, maximum", sum(values.values()),
          len(values), len(support), max(values.values()))
    print("First odd indices", support[:18])
    print("SHA256 sorted odd indices", digest)
    assert not any(values[u] for u in (5, 21, 29))
    bits = original(values, 3071)
    mask = cm_mask()
    marked = [t for t in range(1024) if bits >> (3*t+2) & 1]
    eligible = [t for t in range(1024) if mask[t//8] >> (t % 8) & 1]
    overlap = sorted(set(marked).intersection(eligible))
    assert (len(marked), len(eligible), len(overlap)) == (343, 76, 31)
    print("Marked, eligible and overlap in first 1024 labels", len(marked), len(eligible), overlap)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    check()
    archive()
    print("Total CPU", process_time()-start_time)

