"""Exact support of H(c ± w) and the survivor mask after all zero symbols."""

from hashlib import sha256
from math import ceil, log, log1p, prod
from time import process_time

from flint import arb, fmpz_mod_poly_ctx

from proth_cm58octic import local
from proth_cm58shift import BITS, H, W, ctx, fmpz, np, shifted
from proth_diffusion_fareyboxzeros import (
    FIRST, MASK_HASH as PRIOR_HASH, N as PRIOR_N, SIZE, U, hits, mask as prior_mask,
)
from proth_diffusion_fareyboxwalk import PAIRS

B = 1 << 24
N = 13_886_957
MASK_HASH = "6f8ac17cfd496ad6ce35be44905d01639ca146c5d9e81cb2f199fc658f99b9f7"
WITNESSES = [(13_514_551, 38_469_713), (63_446_890, 26_522_033), (64_922_052, 87_663_089)]


def support(report):
    """Check prime support both by factoring and by lifting the two orientations."""
    split = set()
    inert = set()
    for c in range(1, BITS+1):
        v = H(c+W) % (W**2+58)
        norm = v[0]**2+58*v[1]**2
        assert norm == (W**2+58).resultant(H(c+W))
        factors = norm.factor()
        assert norm == prod(p**e for p, e in factors)
        for q, _ in factors:
            assert q.is_prime()
            p = int(q)
            if p in (2, 29):
                continue
            if fmpz(-58).jacobi(p) == -1:
                assert v[0] % p == v[1] % p == 0
                inert.add(p)
                continue
            split.add(p)
            assert local(p)
            root = int(fmpz(-58).sqrtmod(p))
            assert any(H(c+sign*root) % p == 0 for sign in (-1, 1))
            ring = fmpz_mod_poly_ctx(p)
            x = ring.gen()
            assert x.pow_mod(p, ring(H)) == x
    if report:
        print("Split primes, inert primes and support above B", len(split), sorted(inert),
              len([p for p in split if p > B]))
    return sorted(p for p in split if p > B)


def compute_hits(primes, report):
    rows = {}
    multiplier = 2*U+1
    for p in primes:
        found = hits(p)
        # Solve independently for s^2, then solve the linear congruence for i.
        r = int(fmpz(-pow(29*pow(2, multiplier, p), -1, p) % p).sqrtmod(p))
        direct = sorted(i for x in (r, -r)
                        for i in range((x-FIRST)*pow(6, -1, p) % p, SIZE, p))
        assert found == direct
        for i in found:
            s = FIRST+6*i
            assert (1+29*s*s*pow(2, multiplier, p)) % p == 0
            w = 58*s*pow(2, U, p) % p
            assert any(H(c+sign*w) % p == 0 for c in range(1, BITS+1) for sign in (1, -1))
        if found:
            rows[p] = found
    indices = sorted(set(i for group in rows.values() for i in group))
    valid, _ = shifted(U, np.array(indices))
    assert not valid.any()
    if report:
        print("Full raw hits", rows)
    return rows


def bounds(primes, n):
    prior = arb("1.78825")/n
    assert prior < arb("1.43390e-7")
    ratio = prod(arb(p-1)/(p-3) for p in primes)
    old = {58*a*a+b*b for a, b in PAIRS}
    old = {p//(p & -p) for p in old}
    assert all(fmpz(p).is_prime() and p > B for p in old)
    extra = prod(arb(p-1)/(p-3) for p in old)
    exponent = arb("0.996339")+arb(4)/(B-1)
    assert exponent < arb("0.99634")
    all_shifts = exponent.exp()
    for label, factor in (("32 signs", ratio), ("all shifts", all_shifts),
                          ("all shifts and old signs", all_shifts*extra)):
        print(label, "gain cap, twelve-try cap percent", factor.str(13),
              (1200*prior*factor).str(13))


def extend(live, report=False):
    assert sha256(live).hexdigest() == PRIOR_HASH
    primes = support(report)
    rows = compute_hits(primes, report)
    fresh = []
    for p, group in rows.items():
        for i in group:
            if live[i]:
                fresh.append((i, p))
                live[i] = 0
    remaining = live.count(1)
    digest = sha256(live).hexdigest()
    assert remaining == PRIOR_N-len(fresh) == N
    assert digest == MASK_HASH and sorted(fresh) == WITNESSES
    if report:
        print("Additional witnesses", sorted(fresh))
        print("Remaining, removed, SHA-256", remaining, SIZE-remaining, digest, flush=True)
        tests = ceil(log(0.5)/log1p(-1.78825/remaining))
        print("Tests and years", tests, (1000+(tests+1)*2_300_000)/31_536_000)
        bounds(primes, remaining)
    return live


def mask():
    return extend(prior_mask())


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    live = prior_mask()
    middle = process_time()
    extend(live, True)
    print("CPU prior and extension", middle-start, process_time()-middle)
