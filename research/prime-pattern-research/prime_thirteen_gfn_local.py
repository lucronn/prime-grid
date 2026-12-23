"""Check fixed-prime obstructions for affine generalized Fermat bases."""

from math import isqrt

from structure import progression_primes


N = 1 << 21
MULTIPLIERS = [d for d in range(458, 639, 2) if d % 3]


def eligible_primes():
    """Compare a sieve on k with trial division of each q = 2Nk + 1."""
    bound = 169*N
    primes = progression_primes(2*N, bound)
    trial = [q for q in range(2*N+1, bound+1, 2*N)
             if all(q % p for p in range(3, isqrt(q)+1, 2))]
    assert primes == trial
    assert [q // (2*N) for q in primes] == [25, 27, 33, 37, 39, 40, 55]
    assert primes[0] > 50*N
    return primes


def square(q):
    """Find a parity-preserving translation of all 169 sites, then replay it."""
    offsets = [2*(30_030*r+x) for r in range(13) for x in range(-6, 7)]
    first = next(a for a in range(14, 202, 2)
                 if all(pow(a+h, N, q) != q-1 for h in offsets))
    for column in range(13):
        value = first-12+2*column
        for row in range(13):
            residue = value
            for _ in range(21):
                residue = residue*residue % q
            assert residue != q-1 and residue == pow(first+offsets[13*row+column], N, q)
            value += 60_060
    return first


def check_multipliers(q, generator):
    """Compare excluded S^N classes with direct tests on class representatives."""
    blocked = {(-pow(d, -N, q)) % q for d in MULTIPLIERS}
    classes = (q-1)//N
    representatives = [pow(generator, j, q) for j in range(classes)]
    images = {pow(s, N, q) for s in representatives}
    assert len(images) == classes and blocked <= images
    safe = {pow(s, N, q) for s in representatives
            if all(pow(d*s, N, q) != q-1 for d in MULTIPLIERS)}
    assert safe == images - blocked and 1 in safe
    return len(safe)


def main():
    primes = eligible_primes()
    for q in primes:
        print("Prime, first center for 169 sites", q, square(q))
    assert len(MULTIPLIERS) == 61
    exceptions = [q for q in primes if q-1 <= len(MULTIPLIERS)*N]
    for q, generator, expected in zip(exceptions, (3, 7), (13, 19), strict=True):
        safe = check_multipliers(q, generator)
        assert safe == expected
        print("Prime, safe unit classes, total", q, safe, (q-1)//N)
    cut = 1 << 42
    for jobs in (1_582_313, 1_582_593):
        assert jobs*N < cut
        print("Affine forms, lower bound after 42 bits", jobs, 1-jobs*N/cut)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
