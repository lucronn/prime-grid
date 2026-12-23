"""Check the denominator gcds of the 4096 actual inverse-jump rows."""

from hashlib import sha256
from math import ceil, log, log1p
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_fareydouble import FIRST, U, SIZE, N as PRIOR_N, mask as prior_mask

N = 13_894_041
MASK_HASH = "3516a8082a718c59996b83b047b8af485b398f7cd30fee2571cb27ab36605f74"


def progressions():
    # d is a square root of -58 at each large prime of the row.
    for d in range(65536, 69632):
        for p, _ in fmpz(58+d*d).factor():
            p = int(p)
            if p <= 2**24:
                continue
            scale = pow(58*pow(2, U, p), -1, p)
            for sign in (-1, 1):
                start = (sign*d*scale-FIRST)*pow(6, -1, p) % p
                yield p, start, d


def independently():
    # Strip all possible small cofactors. A cofactor of a prime above
    # 2^24 in this range is at most 289. On these primes S = +/- 1/d.
    assert (69631**2+58) < 290*2**24
    for d in range(65536, 69632):
        p = 58+d*d
        for a in range(2, 290):
            while p % a == 0:
                p //= a
        if p <= 2**24 or not fmpz(p).is_prime():
            continue
        coeff = d*pow(2, U, p)
        inv = pow(6*coeff, -1, p)
        for sign in (-1, 1):
            start = (sign-coeff*FIRST)*inv % p
            yield p, start, d


def extend(live, report=False):
    rows = sorted(progressions())
    if report:
        assert rows == sorted(independently())
    new = []
    raw = 0
    for p, start, d in rows:
        for i in range(start, SIZE, p):
            raw += 1
            if live[i]:
                value = 1+29*pow(2, 2*U+1, p)*(FIRST+6*i)**2
                assert value % p == 0 and (d*d+58) % p == 0
                new.append((i, p, d))
                live[i] = 0
    count = live.count(1)
    assert count == PRIOR_N-len(new)
    digest = sha256(live).hexdigest()
    assert count == N and digest == MASK_HASH
    if report:
        print("large primes, raw hits, new factors, distinct primes",
              len(rows)//2, raw, len(new), len({row[1] for row in new}))
        print("first, last, largest", min(new), max(new), max(new, key=lambda r: r[1]))
        print("remaining, digest", count, digest)
        p = arb("1.78825")/count
        tests = int((arb("0.5").log()/(1-p).log()).ceil().unique_fmpz())
        assert tests == ceil(log(0.5)/log1p(-1.78825/count))
        print("tests, years, selection seconds per label", tests,
              ((tests+1)*2_300_000+1000)/31_536_000, 26_935_000/count)
    return live


def mask():
    return extend(prior_mask())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    live = prior_mask()
    middle = process_time()
    extend(live, True)
    print("prior sieve, extension CPU", middle-start, process_time()-middle)
