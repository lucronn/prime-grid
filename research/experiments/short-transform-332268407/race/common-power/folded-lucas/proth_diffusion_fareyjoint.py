"""Check joint Frobenius signs, folded resultants and the local-pair reduction."""

from collections import Counter
from itertools import combinations, product
from math import gcd
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly, nmod_poly

from proth_diffusion_fareymix import DEN, offset, split_table
from proth_diffusion_fareypool import FIRST, SIZE, U


PENDING = 16_670_138


def sign(k):
    return 1 - 2*(k % 2)


def folded(m):
    """Real geometric polynomial by the Dickson recurrence."""
    z = fmpz_poly([0, 1])
    a, b = fmpz_poly([1]), z+1
    for _ in range((m-1)//2):
        a, b = b, z*b-a
    return a


def resultants():
    indices = [m for m in range(1, 130, 2) if m % 3]
    real = {m: folded(m) for m in indices}
    full = {m: fmpz_poly([1]*m) for m in indices}
    pairs = shared = 0
    for m in indices[1:]:
        assert real[m].discriminant() == m**((m-3)//2)
        assert full[m].discriminant() % 3 == fmpz(3).jacobi(m) % 3
    for m, n in combinations(indices, 2):
        g = gcd(m, n)
        q = n//g
        expected = fmpz(q).jacobi(m//g)
        assert (real[m]//real[g]).resultant(real[n]//real[g]) == expected
        assert (full[m]//full[g]).resultant(full[n]//full[g]) == 1
        assert real[g].resultant(real[n]//real[g]) == q**((g-1)//2)
        assert full[g].resultant(full[n]//full[g]) == q**(g-1)
        shared += g > 1
        pairs += 1
    print("Integer resultant pairs, intersecting", pairs, shared)


def joint_signs():
    targets = [n for n in range(17, 300, 24) if len(fmpz(n).factor()) > 1 or fmpz(n).is_prime()]
    exponents = [1, 2] + [1]*(len(targets)-2)
    atoms = []
    for n, j in zip(targets, exponents):
        poly = fmpz_poly.cyclotomic(n**j)
        atoms.append(nmod_poly(list(map(int, poly.coeffs())), 3))
    checks = 0
    for block_size in (1, 2, 4, len(atoms)):
        for start in range(0, len(atoms), block_size):
            section = slice(start, start+block_size)
            poly = nmod_poly([1], 3)
            for atom in atoms[section]:
                poly *= atom
            primes = sum(fmpz(n).is_prime() for n in targets[section])
            assert int(poly.discriminant()) == sign(primes) % 3
            checks += 1
    print("Primitive group checks, labels", checks, targets)


def layers():
    checks = 0
    for b in (5, 25, 35):
        order = b*b
        parts = [{0}, set(range(b, order, b)), {x for x in range(order) if x % b}]
        for a, c in product(range(3), repeat=2):
            image = {(2*b**a*x) % order for x in parts[c]}
            assert image == parts[max(c-a, 0)]
            counts = Counter((x+y) % order for x in parts[a] for y in parts[c])
            if a != c or a == 0:
                assert set(counts) == parts[max(a, c)]
                assert set(counts.values()) == {len(parts[min(a, c)])}
            else:
                low = set.union(*parts[:a])
                assert set(counts) == parts[a] | low
                assert all(counts[x] == b**(a-1)*(b-2+int(x in low)) for x in counts)
            checks += 1
    print("Power and exact convolution layer checks", checks)


def local_pair(i, j, u):
    """Jacobi(n_j/g, n_i/g) with moduli of at most 65 bits."""
    s = FIRST+6*i
    delta = (j-i)*(FIRST+3*(i+j))

    def residue(modulus):
        return (1+58*s*s*pow(4, u, modulus)) % modulus

    g = gcd(residue(abs(delta)), delta)
    k = abs(174*delta//g)
    w = (k & -k).bit_length()-1
    c = k >> w
    assert 8*c*g < 2**65
    a = residue(8*c*g)//g
    parity = w*((a*a-1)//8) + ((a-1)//2)*((c-1)//2 + int(delta < 0))
    return g, sign(parity)*fmpz(a).jacobi(c)


def reductions():
    rng = Random(435)
    pairs = [(0, 1), (0, SIZE-1), (SIZE-2, SIZE-1)]
    pairs.extend(rng.sample(range(SIZE), 2) for _ in range(1024))
    shared = checks = 0
    for u in (1, 4, 37, 117, 1024):
        for i, j in pairs:
            m, n = [1+58*((FIRST+6*x) << u)**2 for x in (i, j)]
            g, value = local_pair(i, j, u)
            assert g == gcd(m, n)
            assert value == fmpz(n//g).jacobi(m//g)
            shared += g > 1
            checks += 1
    print("Direct integer Jacobi checks, intersecting", checks, shared)
    outcomes = Counter()
    for i, j in pairs:
        g, value = local_pair(i, j, U)
        assert local_pair(j, i, U) == (g, sign((g-1)//2)*value)
        outcomes[g > 1, int(value)] += 1
    print("Target pair reciprocity by intersection and sign", sorted(outcomes.items()))


def local_ceiling():
    log_gain = arb(0)
    for i, count in enumerate(split_table(), start=17*DEN):
        if i >= 20*DEN:
            p_min = 2*offset(i)+1
            log_gain += arb(2)*count/(p_min-3)
    gain = log_gain.exp()
    chance = 12*arb(22)*gain/(10*PENDING)
    print("Split-prime gain and modeled twelve-attempt upper", gain.str(13), chance.str(13))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    resultants()
    joint_signs()
    layers()
    reductions()
    local_ceiling()
    print("CPU seconds", round(process_time()-started, 4))
