"""Continued-fraction reflection and two different block rank bounds."""

from collections import Counter
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz


def first_row(word):
    d, e = 1, 0
    for digit in word:
        d, e = digit*d+e, d
    return d, e


def half_word(d, e):
    digits = []
    while e:
        q, r = divmod(d, e)
        digits.append(q)
        d, e = e, r
    assert d == 1 and digits[-1] >= 2
    return tuple(reversed(digits))


def palindromes(n):
    divisors = [1]
    for p, power in fmpz(n).factor():
        divisors += [d*int(p)**power for d in divisors]
    words = {(n,)}
    for d in divisors:
        if d == 1 or d*d > n:
            continue
        q = n//d
        b = (q//d-1)//2*2+1
        e = (q-b*d)//2
        assert 0 < e < d and gcd(d, e) == 1
        half = half_word(d, e)
        word = (*half, b, *reversed(half))
        assert first_row(word)[0] == n
        words.add(word)
    return words


def all_words(limit):
    """Grow canonical continuants by appending digits. No coprimality scan."""
    stack = [((), 1, 0)]
    while stack:
        prefix, d, e = stack.pop()
        for b in range(1 if prefix else 2, (limit-e)//d+1):
            word = (*prefix, b)
            n = d*b+e
            if n+d <= limit:
                stack.append((word, n, d))
            if b >= 2 and n > 2 and n % 2:
                yield n, word


def reflection():
    limit = 256
    totals = Counter()
    marked = Counter()
    fixed = {}
    for n, word in all_words(limit):
        x = first_row(word[::-1])[1]
        y = first_row(word)[1]
        assert 2*x < n and 2*y < n
        assert (x*y) % n == (1 if len(word) % 2 else n-1)
        totals[n] += 1
        marked[n] += len(word)
        if len(word) % 2 and word == word[::-1]:
            fixed.setdefault(n, set()).add(word)
    for n in range(3, limit, 2):
        factors = fmpz(n).factor()
        phi = prod(int(p-1)*int(p)**(power-1) for p, power in factors)
        assert totals[n] == phi//2
        assert fixed[n] == palindromes(n)
        assert marked[n] % 2 == (len(factors) == 1)
    print("Odd denominators, words, marked words and fixed marks", len(totals),
          sum(totals.values()), sum(marked.values()), sum(map(len, fixed.values())))


def identity_block(u, s):
    n = 1+58*(s << u)**2
    d = 1
    while d < 1 << u:
        d *= 3
    rows = []
    columns = []
    middles = []
    for D in range(d+1, 2*d):
        if gcd(D, 6*n) > 1:
            continue
        e = n*pow(D, -1, d) % d
        E = n*pow(d, -1, D) % D
        b, rem = divmod(n-e*D-d*E, d*D)
        assert rem == 0 and 0 < b < 2**64
        left, right = half_word(d, e), half_word(D, E)
        assert first_row((*left, b, *reversed(right)))[0] == n
        rows.append(left)
        columns.append(right)
        middles.append(b)
    for i, left in enumerate(rows):
        x, y = first_row(left)
        for j, right in enumerate(columns):
            z, w = first_row(right)
            b, rem = divmod(n-y*z-x*w, x*z)
            assert (rem == 0 and b > 0) == (i == j)
    print("Identity block u, s, d, rank and maximum middle bits",
          u, s, d, len(rows), max(middles).bit_length())


def binary_rank(rows):
    pivots = {}
    for x in rows:
        while x:
            pivot = x.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = x
                break
            x ^= pivots[pivot]
    return len(pivots)


def folded_block():
    """Squarefree CRT certificate for the first 40 rows at scale 8."""
    primes = (31, 37)
    period = prod(primes)
    rows = [0]
    for p in primes:
        step = (period//p)**2
        rows.extend(step*i for i in range(1, p))
    cut = 1 << max(rows).bit_length()
    assert cut == 65536
    columns = []
    attempts = 0
    for offset in rows:
        suffix = offset*pow(cut, -1, period) % period
        for trial in range(1, 16):
            attempts += 1
            high = suffix+trial*period
            packed = 0
            for i, low in enumerate(rows):
                k = low+cut*high
                n = 1+58*(8*(1+6*k))**2
                factors = fmpz(n).factor()
                if any(e > 1 for _, e in factors):
                    break
                divisors = [1]
                for p, _ in factors:
                    divisors += [d*int(p) for d in divisors]
                value = sum(d <= 40 for d in divisors) % 2
                assert value == (1+sum(n % p == 0 for p in primes)) % 2
                packed |= value << i
            else:
                columns.append(packed)
                break
        else:
            raise AssertionError("No squarefree lift found for this column")
    rank = binary_rank(columns)
    assert rank >= sum(p-1 for p in primes)
    print("Folded squarefree matrix dimensions, rank and lifts",
          len(rows), len(columns), rank, attempts)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    reflection()
    for u, s in ((6, 3073), (8, 3079), (9, 402656251)):
        identity_block(u, s)
    folded_block()
    print("Total CPU seconds", process_time()-start)
