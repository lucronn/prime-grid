"""Blind ranking using a square-completed part of the class-number heat sum."""

from hashlib import sha256
from math import prod
from time import process_time

from flint import arb
from proth_diffusion_fareyheat import FIRST, K, SIZE, candidate, ctx, fmpz, np, report, truth

BLOCKS = (("Test", range(89, 105), 18_832_951, 14),
          ("Replication", range(162, 178), 49_032_883, 25))
B = 1 << 24
SCALE = 1 << 192
PRIMES = [p for p in range(5, 257) if fmpz(p).is_prime()]


def survivors(candidates, primorial):
    """Batch gcd with one primorial using a product and remainder tree."""
    levels = [candidates]
    while len(levels[-1]) > 1:
        row = levels[-1]
        parents = [a*b for a, b in zip(row[::2], row[1::2])]
        if len(row) % 2:
            parents.append(row[-1])
        levels.append(parents)
    rems = [primorial % levels[-1][0]]
    for row in reversed(levels[:-1]):
        rems = [rems[j//2] % n for j, n in enumerate(row)]
    return np.fromiter((n.gcd(r) == 1 for n, r in zip(candidates, rems, strict=True)),
                       dtype=bool, count=len(candidates))


def sieve(exponents, offset, primes):
    small, normal, deep = primes
    raw = [(u, i, fmpz(candidate(u, i))) for u in exponents for i in range(offset, offset+SIZE)]
    early = [r for r in raw if r[2].gcd(small) == 1]
    live = survivors([n for _, _, n in early], normal)
    groups = np.array([(u, i) for (u, i, _), keep in zip(early, live) if keep])
    chosen = [n for (_, _, n), keep in zip(early, live) if keep]
    later = survivors(chosen, deep)
    for j in range(0, len(chosen), 1021):
        assert chosen[j].gcd(normal) == 1 and (chosen[j].gcd(deep) == 1) == later[j]
    return groups, later


def scale(u, denominator):
    with ctx.workprec(u+280):
        x = arb.pi()*arb(174).sqrt()*(1 << (u+1))*SCALE/(27*denominator)
        return int((x+arb("0.5")).floor().unique_fmpz())


def factors(u, indices, primes):
    """Only the exponent modulo p-1 and index modulo p are needed."""
    s = FIRST+6*indices
    values = np.ones(len(indices), dtype=object)
    for p in primes:
        lookup = np.array([p+int(fmpz(-3*(1+58*r*r)).jacobi(p))
                           for r in range(p)], dtype=np.int64)
        values *= lookup[(s % p)*pow(2, u, p) % p]
    return s*values


def rank(u, group, primes):
    a = scale(u, prod(primes))
    distances = abs((a*factors(u, group, primes)) % (4*SCALE) - 2*SCALE)
    return group[np.argsort(distances, kind="stable")]


def check_order(u, ordered, primes):
    """Independent direct values at the actual discriminant, with strict comparisons."""
    with ctx.workprec(u+185):
        denom = prod(primes)
        last = None
        gap = 1.
        for i in ordered:
            d = 3*candidate(u, i)
            num = prod(p+int(fmpz(-d).jacobi(p)) for p in primes)
            value = arb.pi()*arb(d).sqrt()*(2*num)/(27*denom)
            distance = abs(value-4*(value/4).floor()-2)
            if last is not None:
                assert last < distance
                gap = min(gap, float(distance-last))
            last = distance
        return gap


def freeze(block, primorials, rng):
    name, exponents, offset, k = block
    primes = PRIMES[:k]
    digest = sha256()
    results = []
    elapsed = np.zeros(3)
    gap = 1.
    for j in range(0, len(exponents), 8):
        start = process_time()
        part = exponents[j:j+8]
        groups, later = sieve(part, offset, primorials)
        elapsed[0] += process_time()-start
        for u in part:
            live = groups[:, 0] == u
            group = groups[live, 1]
            start = process_time()
            heat = rank(u, group, primes)
            done = process_time()
            gap = min(gap, check_order(u, heat, primes))
            elapsed[1:] += [done-start, process_time()-done]
            random = rng.permutation(group)
            deep = random[later[live][np.searchsorted(group, random)]]
            assert min(len(deep), len(group)) >= K
            for order in (group, heat, random, deep):
                digest.update(np.asarray([u, len(order), *order], dtype="<u4").tobytes())
            results.append((u, group, heat, random, deep))
    print(name, "k, P, gap, sieve/rank/check CPU", k, prod(primes), gap, elapsed)
    print("SHA-256", digest.hexdigest(), flush=True)
    return results


def main():
    ctx.threads = 1
    start = process_time()
    streams = [np.random.default_rng(seed) for seed in np.random.SeedSequence(2026121791).spawn(6)]
    primorials = [fmpz.primorial_ui(k) for k in (4096, B, 2*B)]
    print("Primorial setup CPU", process_time()-start, flush=True)
    groups = [freeze(block, primorials, streams[j]) for j, block in enumerate(BLOCKS)]
    for j, batch in enumerate(groups):
        report(BLOCKS[j][0], batch, streams[j+2])
        shuffled = sum(streams[j+4].permutation(truth(u, group))[np.searchsorted(group, heat[:K])].sum()
                       for u, group, heat, _, _ in batch)
        print("Shuffled-label hits", shuffled)
    before = process_time()
    products = factors(166_096_403, np.arange(SIZE), PRIMES[:25])
    print("Prize raw products only", len(products), process_time()-before, "CPU seconds")
    print("Internal CPU", process_time()-start)


if __name__ == "__main__":
    main()
