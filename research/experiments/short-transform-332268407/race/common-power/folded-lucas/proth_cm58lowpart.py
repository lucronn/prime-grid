"""All 64-bit prime divisors with at most 16 bits in the odd part of p-1."""

from hashlib import sha256
from math import ceil, log, log1p
from time import process_time

from proth_cm58period import (
    B, FIRST, MASK_HASH as PRIOR_HASH, N as PRIOR_N, SIZE, U, ctx, fmpz, mask as prior,
)
from proth_diffusion_fareyboxzeros import hits, tonelli

N = 13_876_596
MASK_HASH = "06dd9fece13443e81df2b4835d14edddc1030cdd3edd933b937a8dd55d6aa77f"


def candidates():
    for a in range(1, 1 << 16, 2):
        width = a.bit_length()
        for b in range(25-width, 65-width):
            p = 1+(a << b)
            if fmpz(p).is_prime():
                yield p


def alternate(p):
    square = -pow(29*pow(2, 2*U+1, p), -1, p) % p
    root = tonelli(square, p)
    if root is None:
        return []
    inv = pow(6, -1, p)
    return sorted(i for s in (root, -root) for i in range((s-FIRST)*inv % p, SIZE, p))


def extend(live, check=False):
    assert sha256(live).hexdigest() == PRIOR_HASH
    start = process_time()
    primes = list(candidates())
    generated = process_time()
    incidences = []
    for p in primes:
        assert B < p < 1 << 64
        for i in hits(p):
            incidences.append((p, i))
    solved = process_time()

    if check:
        other = []
        for b in range(9, 64):
            first = max(1, 1 << max(0, 24-b)) | 1
            for a in range(first, 1 << min(16, 64-b), 2):
                p = 1+(a << b)
                if fmpz(p).is_prime():
                    other.append(p)
        assert sorted(primes) == sorted(other)
        assert sorted(incidences) == sorted((p, i) for p in other for i in alternate(p))

    fresh = []
    for p, i in sorted(incidences):
        if live[i]:
            s = FIRST+6*i
            assert (1+29*s*s*pow(2, 2*U+1, p)) % p == 0
            fresh.append((i, p))
            live[i] = 0
    n = live.count(1)
    digest = sha256(live).hexdigest()
    assert n == PRIOR_N-len(fresh) == N and digest == MASK_HASH
    if check:
        tests = ceil(log(.5)/log1p(-1.78825/n))
        print("Primes, hits, fresh, distinct fresh primes", len(primes), len(incidences),
              len(fresh), len({p for i, p in fresh}))
        print("First, last, largest", min(fresh), max(fresh), max(fresh, key=lambda pair: pair[1]))
        print("Remaining, excluded, SHA-256", n, SIZE-n, digest)
        print("Tests, T4-years, seconds", tests, ((tests+1)*2300000+1000)/31536000, 26935000/n)
        print("CPU prime list, roots, verification", generated-start, solved-generated,
              process_time()-solved)
    return live


def mask():
    return extend(prior())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    live = prior()
    print("Prior CPU", process_time()-start, flush=True)
    extend(live, True)
    print("Total CPU", process_time()-start)
