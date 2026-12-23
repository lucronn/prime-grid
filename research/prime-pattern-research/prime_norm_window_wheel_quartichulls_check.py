"""Check the frozen affine obstructions from their integer data, without LP."""

from collections import Counter
from pathlib import Path

from flint import fmpz


def prime_product():
    # Incremental trial sieve, one product for the complete TF17 interval.
    limit = 1 << 17
    struck = bytearray(limit+1)
    primes = []
    for p in range(2, limit+1):
        if not struck[p]:
            primes.append(p)
            for j in range(p*p, limit+1, p):
                struck[j] = 1
    value = fmpz(1)
    for p in primes:
        value *= p
    return value


def symbol(x, odd):
    result = 1
    x %= odd
    while x:
        while x % 2 == 0:
            x //= 2
            if odd % 8 in (3, 5):
                result *= -1
        if odd % 4 == x % 4 == 3:
            result *= -1
        x, odd = odd % x, x
    assert odd == 1
    return result


def signature(a, n):
    code = 0
    indices = [(2*a+m)//(2*m) for m in range(1, 10)]+[a-1, a+1, a+2]
    for e in indices:
        for shift in (-1, 1):
            code = 2*code+int(symbol((-2)**e+shift, n) == -1)
    return code


def census():
    primorial = prime_product()
    cells = {}
    count = 0
    for a in range(192, 384):
        x = 1 << a
        for v in range(-63, 64, 2):
            if v == -1 or v % 3 == 0:
                continue
            t = 1 if (v+(-1)**a) % 3 == 0 else -1
            n = x**4+t*x**3+v*x*x+1
            if primorial.gcd(n) != 1:
                continue
            assert n % 24 == 17 and (t*x+v) % 2
            code = signature(a, n)
            prime = pow(fmpz(6), n//2, fmpz(n)) == n-1
            cells[code] = cells.get(code, False) or prime
            count += 1
    assert (count, len(cells), sum(cells.values())) == (1214, 1213, 36)
    return cells


def vector(code):
    return (1, *(1 if bit == "0" else -1 for bit in f"{code:024b}"))


def check(cells):
    path = Path(__file__).with_name("prime_norm_window_wheel_quartichulls.txt")
    seen = set()
    multiplicities = Counter()
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        left, right = line.split("|")
        common, *positive = map(int, left.split())
        assert common > 0 and positive and len(set(positive)) == len(positive)
        assert all(cells[x] for x in positive)
        group = tuple(sorted(positive))
        assert all(group == prior or set(group).isdisjoint(prior) for prior in multiplicities)
        multiplicities[group] += 1
        totals = [common*sum(column) for column in zip(*(vector(x) for x in positive))]
        data = list(map(int, right.split()))
        for weight, y in zip(data[::2], data[1::2], strict=True):
            assert weight > 0 and not cells[y] and y not in seen
            seen.add(y)
            totals = [x-weight*bit for x, bit in zip(totals, vector(y), strict=True)]
        assert not any(totals)
    assert len(multiplicities) == 10 and sum(multiplicities.values()) == 24
    loads = sorted(multiplicities.values(), reverse=True)
    print("repeats by disjoint occupied group", loads, "empty supports", len(seen))
    print("forced false marks for 0..10 misses", [sum(loads[i:]) for i in range(11)])


if __name__ == "__main__":
    check(census())
