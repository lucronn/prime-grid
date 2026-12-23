"""Independent FLINT and Python replay of the historical Mersenne nominations."""
from fractions import Fraction
from hashlib import sha256

from flint import ctx, fmpz
from sympy.ntheory.primetest import MERSENNE_PRIME_EXPONENTS

ctx.threads = 1
WIDTH = 8_192
LIMIT = 8_192
SMALL = [q for q in range(3, 1024, 2) if fmpz(q).is_prime()]
RULES = ("s1", "s2", "s1-s2", "pass8192")


def panel(p):
    start = p - p % WIDTH
    for x in range(start + p % 4, start + WIDTH, 4):
        if fmpz(x).is_prime():
            yield x


def neighbors(x, step):
    return sum(bool(fmpz(x + r * step).is_prime()) for r in range(-6, 7) if r)


def first_hit(x):
    # Every prime divisor is at least 2x+1, so below its square only
    # prime q = 2kx+1 can divide the Mersenne number.
    assert 2 * LIMIT * x + 1 < (2 * x + 1) ** 2
    possible = bytearray([1]) * (LIMIT + 1)
    for ell in SMALL:
        start = pow(-2 * x, -1, ell)
        possible[start::ell] = bytes(1 + (LIMIT - start) // ell)
    for k in range(1, LIMIT + 1):
        if possible[k] and pow(2, x, 2 * k * x + 1) == 1:
            return k
    return LIMIT + 1


def ranks(scores, p):
    for i, score in enumerate(scores[p]):
        ordered = sorted((row[i] for row in scores.values()), reverse=True)
        above = ordered.index(score)
        tied = ordered.count(score)
        midrank = above + Fraction(tied + 1, 2)
        first = Fraction(int(above == 0), tied)
        yield RULES[i], midrank, first, above, tied


def main():
    cases = sorted(p for p in MERSENNE_PRIME_EXPONENTS if p > 360_372)
    assert len(cases) == len({p // WIDTH for p in cases}) == 21
    digest = sha256()
    totals = dict.fromkeys(RULES, Fraction())
    hits = totals.copy()
    for p in cases:
        scores = {}
        for x in panel(p):
            a = neighbors(x, 30_030)
            b = neighbors(x, 60_060)
            k = first_hit(x)
            keep, deep = int(k > 4096), int(k > LIMIT)
            digest.update(f"{p},{x},{a},{b},{keep},{deep}\n".encode("ascii"))
            if keep:
                scores[x] = (a, b, a - b, deep)
        assert scores[p][-1] == 1
        for name, rank, first, _, _ in ranks(scores, p):
            totals[name] += rank
            hits[name] += first
    print("Panel SHA-256", digest.hexdigest())
    for name in RULES:
        print(name, "sum of midranks", totals[name], "expected firsts", float(hits[name]))

    example = 334_424_399
    scores = {}
    for x in panel(example):
        a = neighbors(x, 30_030)
        b = neighbors(x, 60_060)
        scores[x] = (a, b, a - b)
    print("Unscreened example, pool size, scores", example, len(scores), scores[example])
    for name, rank, _, above, tied in ranks(scores, example):
        print(name, "midrank", rank, "higher", above, "tied", tied)


if __name__ == "__main__":
    main()
