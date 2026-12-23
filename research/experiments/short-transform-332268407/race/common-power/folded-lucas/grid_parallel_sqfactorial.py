"""Prime counts modulo 11!/5 from descending coprime blocks in eleven residues."""
from math import comb, factorial, gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly

from grid_companion_powers import LAST as PIXEL_END, viewer_sieve
from grid_parallel_sqceiling import floors
from grid_parallel_sqcomplement import SURVIVORS, survivor_flags
from grid_parallel_sqjoint import halves
from grid_parallel_sqprimitive import HEIGHT

WIDTH = 11
MODULUS = factorial(WIDTH)//5
WEIGHTS = [0]+[(-1)**(j-1)*factorial(j-1) for j in range(1, WIDTH+1)]


def term(n, x):
    """One canonical ordering per set partition of the prime powers of n."""
    remaining, previous = n, n+1
    for i in range(WIDTH):
        d = gcd(x-i, n)
        if d == 1 or d >= previous:
            return 0
        remaining //= d
        if remaining == 1:
            return WEIGHTS[i+1]
        previous = d
    return 0


def values(omega):
    """Compare the canonical sum to the alternating combination of root counts."""
    row = [1]+[0]*WIDTH
    for _ in range(omega):
        row = [0]+[row[j-1]+j*row[j] for j in range(1, WIDTH+1)]
    signed = sum(w*k for w, k in zip(WEIGHTS, row))
    difference = sum((-1)**(j-1)*comb(WIDTH, j)*j**(omega-1)
                     for j in range(1, WIDTH+1))
    assert signed == difference and signed % factorial(WIDTH) == int(omega == 1)
    return signed, row


def direct():
    for n in (2917, 746497, 3779137, 13**2*17, 13*17*19, 13*17*19*23):
        start = process_time()
        hits = [(x, w) for x in range(n) if (w := term(n, x))]
        elapsed = process_time()-start
        factors = fmpz(n).factor()
        signed, row = values(len(factors))
        assert len(hits) == sum(row)
        assert sum(w for x, w in hits) == signed
        assert signed % MODULUS == int(fmpz(n).is_prime())
        print("Direct n, nonzero, total, CPU", n, len(hits), signed, round(elapsed, 5))

    # Composite and prime inputs with overlap. Check each common-period summand.
    for labels in ((13, 17), (13*17, 13*19), (13, 17, 13*19), (13*17, 19)):
        period = prod(labels)
        inverse = pow(period, -1, MODULUS)
        total = location = 0
        for x in range(period):
            for j, n in enumerate(labels, 1):
                weight = inverse*n*term(n, x % n)
                total += weight
                location += j*weight
        expected = [j for j, n in enumerate(labels, 1) if fmpz(n).is_prime()]
        assert total % MODULUS == len(expected)
        assert location % MODULUS == sum(expected)
        print("Full common period, prime count, index sum", period, total % MODULUS,
              location % MODULUS)


def small():
    for k in range(1, 101):
        values(k)
    cases = primes = 0
    for height in range(7, 36, 2):
        halves_by_base = halves(height)
        labels = halves_by_base[2]+halves_by_base[3]
        period = prod(int(item.n) for item in labels)
        accum = [0, 0]
        actual = []
        for item in labels:
            n = int(item.n)
            factors = item.n.factor()
            assert min(p for p, _ in factors) > WIDTH
            assert prod(int(p)**e for p, e in factors) == n
            signed, _ = values(len(factors))
            assert signed % MODULUS == int(item.n.is_prime())
            contribution = n*(period//n)*signed
            accum[0] += contribution
            accum[1] += item.r*contribution
            if item.n.is_prime():
                actual.append(item.r)
        assert [int(x)*pow(period, -1, MODULUS) % MODULUS for x in accum] == [
            len(actual), sum(actual)]
        cases += len(labels)
        primes += len(actual)
    print("Reduced balanced labels, primes", cases, primes)


def prefix():
    # Each label equals 1 modulo 2^8 and 3^4. The other three factors of the
    # modulus only require v and r modulo 15. Lift those exponents above zero.
    assert MODULUS == 2**8*3**4*5*7*11
    assert factorial(WIDTH-1) < SURVIVORS < MODULUS < 2**23
    flags = survivor_flags()
    classes = np.zeros(225, dtype=np.int64)
    ranks = np.zeros(225, dtype=np.int64)
    seen = 0
    block = 1 << 19
    for lo in range(0, len(flags), block):
        r = (np.flatnonzero(flags[lo:lo+block])+lo+1).astype(np.uint64)
        v = HEIGHT-r-2*floors(r)
        assert (v >= 18).all() and (r >= 9).all()
        cell = (15*(v % 15)+(r % 15)).astype(np.int64)
        classes += np.bincount(cell, minlength=225)
        ordinal = np.arange(seen+1, seen+1+len(r), dtype=np.int64)
        np.add.at(ranks, cell, ordinal)
        seen += len(r)
    assert int(classes.sum()) == seen == SURVIVORS
    assert int(ranks.sum()) == seen*(seen+1)//2
    period, total, location = 1, 0, 0
    for i in range(225):
        v, r = divmod(i, 15)
        n = (1+pow(2, 4*(v+15)+2, MODULUS)*pow(3, 4*(r+15)+2, MODULUS)) % MODULUS
        period = period*pow(n, int(classes[i]), MODULUS) % MODULUS
        total += n*int(classes[i])
        location += n*int(ranks[i])
    inverse = pow(period, -1, MODULUS)
    words = (period, inverse, total*inverse % MODULUS, location*inverse % MODULUS)
    assert words == (3_939_841, 6_428_161, 1_363_536, 1_542_312)
    print("Original period modulo M, inverse, normalized count and rank prefixes", *words)
    bound = (arb(10)**100_000_002*factorial(WIDTH)).log()/WIDTH/arb(10).log()
    assert bound > 9_090_909
    print("Guaranteed prefix log10 below", float(bound))


def ranks():
    for n in (13*17, 17**2*19, 13*17*19, 13*17*19*23):
        residues = [term(n, x) % 2 for x in range(n)]
        bound = prod((int(p)-1)*int(p)**(e-1)-1 for p, e in fmpz(n).factor())
        base = nmod_poly([1]+[0]*(n-1)+[1], 2)
        for centered in (False, True):
            residues[0] = 0 if centered else 1
            rank = n-base.gcd(nmod_poly(residues, 2)).degree()
            assert rank >= bound
            print("Binary rank, n, centered, actual, bound", n, centered, rank, bound)

    cutoff = 70_000_000
    cap = 12_746_814
    assert cap*arb(cutoff).log() > 332_192_826*arb(2).log()
    first = cutoff+1+(-cutoff) % 12
    length = 1+(PIXEL_END-first)//12
    high = first+12*(length-1)
    pixels = viewer_sieve(PIXEL_END, f"""
        process.stdout.write(primeProgression({high}, {length}, 12).reverse());
    """)
    # Round each reciprocal upward to a multiple of 2^-48.
    unit = 1 << 48
    trial = np.frombuffer(pixels, dtype=np.uint8)
    total = seen = 0
    block = 1 << 19
    for lo in range(0, len(trial), block):
        primes = first+12*(lo+np.flatnonzero(trial[lo:lo+block]))
        total += int(((unit+primes-1)//primes).sum())
        seen += len(primes)
    assert seen < cap
    total += (cap-seen)*(1+unit//PIXEL_END)
    assert 10000*(unit-2*total) > 9215*unit
    print("Viewer split primes, binary rank fraction exceeds", seen, 1-2*total/unit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 144
    ctx.threads = 1
    direct()
    small()
    prefix()
    ranks()
