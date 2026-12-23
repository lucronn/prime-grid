"""Distinct simultaneous square support, observable-only controls and generation costs."""
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx

from grid_parallel_sqsplit import character_code
from grid_strip_holdout import small_primes

BOUND = 4_000_000
BITS = 64
FIELD_SIZE = 1 << BITS
REDUCTION = 0x1B


def exceptional_mass(primes):
    """Sum an upper bound on 1/(q-1) in the all-positive classes above B^2."""
    left = BOUND**2
    period = 8
    phi = 4
    total = arb(0)
    for rank in range(2, 97):
        assert phi % (1 << rank) == 0
        classes = phi >> rank
        next_prime = primes[rank-1]
        right = period*next_prime
        if right > left:
            log_width = (arb(right)/left).log() if rank < 96 else arb(231_000_000)
            total += classes*(1/arb(left) + log_width/period)
            left = right
        period = right
        phi *= next_prime-1
    assert total < arb("0.000195")
    return total


def target_bounds():
    primes = list(small_primes(BOUND))
    dimension = len(primes)+1
    modulus = 4*fmpz.primorial_ui(BOUND)
    assert dimension == 283_147 and modulus.bit_length() == 5_766_921
    density = prod(arb(q-1)/q for q in primes)
    log_x = 100_000_000*arb(10).log()
    log_two = arb(2).log()
    assert log_x+2 < 231_000_000
    assert log_x > 2*arb(modulus).log()+1000
    rough = arb("0.03693")
    assert density*(1-arb(2)**-1000) > rough
    print("Coordinates, period bits, screened fraction", dimension,
          modulus.bit_length(), float(density))

    # Central binomial coefficient. The error below uses only X > 2^1000.
    error = 4*231_000_000*arb(2)**-500
    lower = arb("0.459")
    assert ((2*log_two/3-error)*log_x/(log_x+log_two)) > lower
    upper = 2*log_two
    assert 4*log_x/(log_x-log_two) < arb("4.01")

    mass = exceptional_mass(primes)
    collision = arb(dimension-1)/FIELD_SIZE
    assert collision < arb("1.54e-14")
    negligible = (4*(1+log_x)+2)*log_x/arb(2)**dimension
    assert negligible < arb("1e-10")
    contaminated = (arb("4.01")*(arb("0.000195").exp()-1) +
                    collision*log_x + negligible)
    cap = arb("0.00079")
    assert contaminated < cap
    print("Exceptional mass bound, collision bound, normalized composite bound",
          float(mass), float(collision), float(contaminated))

    distinct = lower/(lower+cap)
    bad_seed = 9*cap/lower
    proposals = rough*log_x/(upper+cap)
    observable = 2/(rough*(log_x-arb(modulus).log()))
    assert distinct > arb("0.99828") and bad_seed < arb("0.0155")
    assert proposals > 6_130_000 and observable < arb("2.394e-7")
    print("Ideal prime share lower, bad-seed upper, mean proposals lower,",
          "residue-only prime share upper", float(distinct), float(bad_seed),
          float(proposals), float(observable))


def columns(dimension, alpha):
    binary = fmpz_mod_poly_ctx(2)
    x = binary([0, 1])
    poly = x**BITS + sum(x**j for j in range(BITS) if REDUCTION >> j & 1)
    assert poly.is_irreducible()
    powers = [1]
    while len(powers) < dimension:
        a, b, value = powers[-1], alpha, 0
        while b:
            if b & 1:
                value ^= a
            b >>= 1
            a <<= 1
            if a & FIELD_SIZE:
                a ^= FIELD_SIZE | REDUCTION
        powers.append(value)
    return powers


def target_probe():
    """Use only residues of one prize-size label, never a local square oracle."""
    residues = [(q, pow(10, 100_000_000, q)) for q in small_primes(BOUND)]
    k = next(k for k in range(1, 1024, 2)
             if all((a+k) % q for q, a in residues))
    assert k == 37
    signs = [k % 4 == 3, k % 8 in (3, 5)]
    for q, a in residues[1:]:
        sign = fmpz((a+k) % q).jacobi(q) < 0
        signs.append(sign ^ (q % 4 == 3 and k % 4 == 3))
    powers = columns(len(signs), 2)
    value = 0
    for column, negative in zip(powers, signs):
        if negative:
            value ^= column
    assert sum(signs) == 141_692 and signs.index(True) == 1
    powers[signs.index(True)] ^= value
    projected_value = 0
    for column, negative in zip(powers, signs):
        if negative:
            projected_value ^= column
    assert value != 0 and projected_value == 0
    print("Offset, negatives, initial hash, projected hash", k,
          sum(signs), hex(value), projected_value)


def projected(w, v):
    return w ^ v if w & (v & -v) else w


def direct_square_check(n, basis, powers, v, hashed):
    """Independent exhaustive square tables for tiny labels only."""
    coefficients = powers.copy()
    if v:
        coefficients[(v & -v).bit_length()-1] ^= hashed[v]
    squares = {i*i % n for i in range(n)}
    supported = True
    for j in range(BITS):
        value = prod(d for d, coefficient in zip(basis, coefficients)
                     if coefficient >> j & 1)
        assert fmpz(value).jacobi(n) == 1
        supported &= value % n in squares
    return supported


def controls():
    basis = (-1, *small_primes(31))
    period = 4*prod(basis[1:])
    powers = columns(len(basis), 0x89527F27DE39AAB1)
    hashed = [0]
    for column in powers:
        hashed.extend([x ^ column for x in hashed])
    assert len(set(hashed)) == len(hashed)
    cube = 37**3
    assert direct_square_check(cube, basis, powers, character_code(cube, basis), hashed)

    for low, length in ((37**2, 512), (1 << 28, 1 << 20)):
        # All observable features and the predicted mask are fixed before labels.
        rows = []
        for n in range(low, low+length):
            if gcd(n, period) == 1:
                v = character_code(n, basis)
                rows.append((n, v, hashed[projected(v, v)] == 0))
        assert all(row[2] for row in rows)
        training = [[0, 0] for _ in hashed]
        midpoint = low+length//2
        for n, v, _ in rows:
            if n < midpoint:
                training[v][0] += int(fmpz(n).is_prime())
                training[v][1] += 1

        def score(v):
            positive, size = training[v]
            return (positive+1)/(size+2)

        best = set(sorted(range(len(hashed)), key=score, reverse=True)[:len(hashed)//4])

        prime_count = support_count = 0
        held = picked = held_prime = picked_prime = 0
        for n, v, _ in rows:
            prime = bool(fmpz(n).is_prime())
            prime_count += prime
            # Small-label reference only. No local signs enter the selector.
            supported = all(hashed[projected(character_code(q, basis), v)] == 0
                            for q, _ in fmpz(n).factor())
            assert supported or not prime
            if length == 512:
                assert direct_square_check(n, basis, powers, v, hashed) == supported
            support_count += supported
            if n >= midpoint:
                held += 1
                held_prime += prime
                if v in best:
                    picked += 1
                    picked_prime += prime
        print("Start, screened and observable pass, prime, ideal support",
              low, len(rows), prime_count, support_count)
        if length == 512:
            assert (len(rows), prime_count, support_count) == (77, 70, 70)
        else:
            assert (len(rows), prime_count, support_count) == (160272, 54150, 54153)
            assert (held, held_prime, picked, picked_prime) == (80142, 27049, 20174, 6787)
            print("Held-out labels, primes, picks, hits, rate ratio",
                  held, held_prime, picked, picked_prime,
                  picked_prime*held/(picked*held_prime))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    target_bounds()
    target_probe()
    controls()
    print("CPU seconds", round(process_time()-start, 4))
