"""Full-size witnesses obtained from the period-six polynomial and its factors."""

from hashlib import sha256
from math import ceil, log, log1p
from time import process_time

from proth_cm58support import (
    B, FIRST, MASK_HASH as PREVIOUS_HASH, N as PREVIOUS_N, SIZE, U,
    ctx, fmpz, mask as previous,
)
from proth_diffusion_fareyboxzeros import tonelli

LIMIT = 1 << 16
N = 13_880_821
MASK_HASH = "673c61ac7141fd9e77c939bb6f1f3d511e4c6170cc8f7f20f444110258a7ccf2"


def divisors():
    """Collect the unique factor above B in each polynomial value, when present."""
    assert 1+58*LIMIT**2 < B**2 and 2*LIMIT < B
    for r in range(1, LIMIT+1):
        value = 1+58*r*r
        for q, _ in fmpz(value).factor():
            if q > B:
                p = int(q)
                assert value % p == 0 and p < B**2
                yield p, r


def independent():
    """Remove small cofactors with polynomial sieving, then test residuals."""
    values = [1+58*r*r for r in range(LIMIT+1)]
    maximum = values[-1]//B
    primes = bytearray([1])*(maximum+1)
    for q in range(2, maximum+1):
        if not primes[q]:
            continue
        if q*q <= maximum:
            primes[q*q::q] = bytes((maximum-q*q)//q+1)
        if q in (2, 29):
            continue
        root = tonelli(-pow(58, -1, q) % q, q)
        if root is None:
            continue
        for start in (root, q-root):
            for r in range(start, LIMIT+1, q):
                while values[r] % q == 0:
                    values[r] //= q
    for r, p in enumerate(values):
        if p > B and fmpz(p).is_prime():
            yield p, r


def indices(p, r):
    s = r*pow(2, -U, p) % p
    for sign in (1, -1):
        start = (sign*s-FIRST)*pow(6, -1, p) % p
        for i in range(start, SIZE, p):
            yield i, sign


def alternate(p):
    a = 29*pow(2, 2*U+1, p) % p
    root = tonelli(-a % p, p)
    assert root is not None
    step = pow(6*a, -1, p)
    return sorted(i for x in (root, -root)
                  for i in range((x-a*FIRST)*step % p, SIZE, p))


def extend(live, check=False):
    assert sha256(live).hexdigest() == PREVIOUS_HASH
    rows = list(divisors())
    assert len({p for p, _ in rows}) == len(rows)
    if check:
        assert rows == list(independent())
        reference = live.copy()
    fresh = []
    raw = whole = 0
    for p, r in rows:
        exact = p == 1+58*r*r
        whole += exact
        hits = list(indices(p, r))
        if check:
            direct = alternate(p)
            assert sorted(i for i, _ in hits) == direct
            for i in direct:
                reference[i] = 0
        for i, sign in hits:
            raw += 1
            if live[i]:
                s = FIRST+6*i
                assert (1+29*s*s*pow(2, 2*U+1, p)) % p == 0
                fresh.append((i, p, r, sign, exact))
                live[i] = 0
    count = live.count(1)
    digest = sha256(live).hexdigest()
    assert count == PREVIOUS_N-len(fresh) == N and digest == MASK_HASH
    if check:
        assert reference == live
        proper = [entry for entry in fresh if entry[-1]]
        positive = [entry for entry in proper if entry[3] == 1]
        units = [i for i, p, *_ in positive if
                 (1+58*((FIRST+6*i)*pow(2, U, p*p))**2) % (p*p)]
        print("Primes, whole values, hits", len(rows), whole, raw)
        print("New exclusions, distinct primes, whole values, positive, unitary",
              len(fresh), len({p for _, p, *_ in fresh}), len(proper), len(positive), len(units))
        print("First positive, first and last, largest", min(positive), min(fresh),
              max(fresh), max(fresh, key=lambda x: x[1]))
        print("Survivors, excluded, hash", count, SIZE-count, digest)
        tests = ceil(log(.5)/log1p(-1.78825/count))
        print("Tests, years, allowed seconds", tests, ((tests+1)*2_300_000+1000)/31_536_000,
              26_935_000/count)
    return live


def mask():
    return extend(previous())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    live = previous()
    done = process_time()
    extend(live, True)
    print("CPU prior mask and checked extension", done-start, process_time()-done)
