"""One short projection of the prime product of the full quadratic interval."""

from collections import Counter
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx

from proth_diffusion_fareypool import FIRST, SIZE, U
from proth_diffusion_fareydouble import N


M = 2*U+1
FACTORS = (3, 5, 17, 47, 30269, 291280009243618888211558641)
MOD = prod(FACTORS)
SHIFT = 1 << 57
LAST = FIRST+6*(SIZE-1)


def odd(n):
    return n//(n & -n)


NORMAL = prod(odd(p-1) for p in FACTORS)


def pair_lift(residue):
    """Resolve the folded product of two hits by its residue modulo 232."""
    a = SHIFT**2*residue % MOD
    lifted = a+MOD*(((SHIFT+29)**2-a)*pow(MOD, -1, 232) % 232)
    quotient = (lifted-SHIFT**2)//29
    # 29*(s*t)^2 = quotient-2*SHIFT modulo 2^60.
    roots = [1]
    for j in range(1, 60):
        roots = [r for x in roots for r in (x, x+(1 << j))
                 if (29*r*r+2*SHIFT-quotient) % (1 << (j+1)) == 0]
    return quotient, min(roots)


def decode(residue):
    """Use the promised bound of at most two hits."""
    if residue == 1:
        return []
    if residue % 3 == 2:
        square = (SHIFT*residue % MOD-SHIFT)//29
        roots = [isqrt(square)]
        assert roots[0]**2 == square
    else:
        assert residue % 3 == 1
        quotient, pair = pair_lift(residue)
        squares, rem = divmod(quotient-29*pair**2, SHIFT)
        assert not rem
        total, gap = isqrt(squares+2*pair), isqrt(squares-2*pair)
        roots = [(total-gap)//2, (total+gap)//2]
        assert roots[0]*roots[1] == pair and sum(s*s for s in roots) == squares
    assert all(FIRST <= s <= LAST and (s-FIRST) % 6 == 0 for s in roots)
    return [(s-FIRST)//6 for s in roots]


def run_interval(start, length, exponent, multiplier):
    """Evaluate the unreduced GCD on a small interval using modular recurrence."""
    values = [1+(29*(FIRST+6*i)**2 << exponent) for i in range(start, start+length)]
    modulus = prod(values)
    assert max(values) < 1 << (2*exponent)
    base = pow(3, 29*multiplier << (exponent-1), modulus)
    first = FIRST+6*start
    power = pow(base, first**2, modulus)
    ratio = pow(base, 12*first+36, modulus)
    acceleration = pow(base, 72, modulus)
    result = 1
    for _ in range(length):
        result = result*(power+1) % modulus
        power, ratio = power*ratio % modulus, ratio*acceleration % modulus
    witness = gcd(result, modulus)
    primes = [start+j for j, n in enumerate(values) if fmpz(n).is_prime()]
    assert witness == prod(values[i-start] for i in primes)
    if len(primes) <= 2:
        assert decode(witness % MOD) == primes
    return modulus % MOD, witness % MOD, primes


def controls():
    hits = Counter()
    for exponent in (127, 311):
        for start in range(0, 256, 16):
            normal = run_interval(start, 16, exponent, NORMAL)
            if start == 0:
                assert run_interval(start, 16, exponent, 1) == normal
            hits[len(normal[2])] += 1
    print("Intervals by number of primes", sorted(hits.items()))
    samples = [run_interval(0, 12, m, NORMAL) for m in (127, 311)]
    assert samples[0][0] == samples[1][0] and samples[0][1] != samples[1][1]
    print("Aliased input product, real outputs", samples)
    rng = Random(64811)
    unit = pow(2, M, MOD)
    for j in range(4096):
        labels = [0, SIZE-1] if j == 0 else sorted(rng.sample(range(SIZE), j % 3))
        residue = prod(1+29*unit*(FIRST+6*i)**2 for i in labels) % MOD
        assert decode(residue) == labels
    print("Planted full-size sets", 4096)


def folded_inputs(width):
    """Compute the full input product modulo MOD with a blocked rising product."""
    x = fmpz_mod_poly_ctx(MOD).gen()
    c = 29*pow(2, M, MOD) % MOD
    level = [1+c*(x+6*j)**2 for j in range(width)]
    while len(level) > 1:
        level = [a*b for a, b in zip(level[::2], level[1::2])]
    samples = level[0].multipoint_evaluate([FIRST+6*i for i in range(0, SIZE, width)])
    assert len(samples)*width == SIZE
    for j in (0, len(samples)//2, len(samples)-1):
        check = 1
        for i in range(j*width, (j+1)*width):
            check = check*(1+c*(FIRST+6*i)**2) % MOD
        assert int(samples[j]) == check
    result = 1
    for block in samples:
        result = result*int(block) % MOD
    return result


def normalized_input(length):
    unit = pow(2, length, MOD//3)
    return unit+(MOD//3)*((1-unit)*pow(MOD//3, -1, 3) % 3)


def projections():
    assert M == 332_192_807 and all(fmpz(p).is_prime() for p in FACTORS)
    assert MOD.bit_length() == 117 and (M+57) % 184 == 0 and pow(2, 184, MOD) == 1
    assert gcd(MOD, 232) == 1 and (SHIFT+29*LAST**2)**2 < 232*MOD
    assert LAST**2 < 1 << 58 and pair_lift(1)[1] > LAST**2
    x = pow(3, 29*NORMAL << 126, MOD)
    assert x % 3 == 0 and x % (MOD//3) == 1
    assert pow(x+1, 12, MOD) == normalized_input(12)
    assert all((m+57) % 184 == 0 for m in (127, 311, M))
    print("Modulus, largest square, zero-case root", MOD, LAST**2, pair_lift(1)[1])
    print("Normalized other operand on 12 labels", normalized_input(12))
    for mean in ("1.5", "1.78825", "2.2"):
        p = arb(mean)/N
        assert (N-1)*(N-2)*p*p > 2*(1-p)**2
        success = N*p*(1-p)**(N-1)+N*(N-1)//2*p*p*(1-p)**(N-2)
        assert success > arb("0.5")
        print("Mean, modeled probability of one or two primes", mean, success.str(17))
    minimum = SIZE*M//8
    budget = 31_536_000-1_000-2*2_300_000
    print("Bytes, 320GB/s full writes in budget, years for M-1 writes",
          minimum, 320*10**9*budget//minimum, minimum*(M-1)//(320*10**9*31_536_000))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    projections()
    controls()
    middle = process_time()
    full = folded_inputs(4096)
    assert folded_inputs(8192) == full
    print("Target input residues and gcd of residues",
          full, normalized_input(SIZE), gcd(full, normalized_input(SIZE)))
    print("CPU controls and target folds",
          round(middle-start, 4), round(process_time()-middle, 4))
