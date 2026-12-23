"""Exact factorial-moment certificates for three attempts in random block order."""

from functools import cache
from itertools import combinations, product
from math import comb, lcm

from flint import arb, ctx, fmpq, fmpq_mat

from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_service import WIDTH
from prime_norm_window_sampler_smooth import effective

BLOCKS = 300
LEVEL = 72_000_000
P = fmpq(34_732_713_928_624, 10**16)
Q = fmpq(11_546_745_364_444, 10**15)

# LP supports are simply interpolation points. Reconstruct the two rational
# certificates from scratch and verify every constraint without an optimizer.
SUPPORT = {
    3: [(0, 0), (2, 0), (0, 3), (2, 1), (3, 1), (2, 4), (0, 7),
        (0, 300), (285, 15), (286, 14)],
    4: [(0, 1), (1, 0), (0, 2), (1, 1), (2, 1), (1, 3), (0, 5), (1, 4),
        (2, 3), (0, 6), (4, 2), (6, 0), (3, 4), (4, 3), (3, 8)],
    5: [(0, 0), (0, 1), (1, 0), (0, 2), (1, 1), (2, 1), (1, 3), (0, 5),
        (1, 4), (2, 3), (4, 1), (5, 0), (0, 6), (4, 2), (3, 4), (4, 3),
        (2, 6), (3, 5), (1, 8), (1, 9), (164, 136)],
    6: [(0, 0), (0, 1), (1, 0), (1, 1), (0, 3), (2, 1), (1, 3), (3, 1),
        (4, 0), (0, 5), (1, 4), (2, 3), (4, 1), (0, 6), (3, 3), (4, 2),
        (2, 5), (1, 7), (2, 6), (3, 5), (5, 3), (6, 2), (7, 2), (4, 6),
        (10, 0), (0, 12), (0, 300), (78, 222)],
    8: [(0, 0), (0, 1), (1, 0), (0, 2), (1, 1), (2, 0), (2, 1), (3, 0),
        (0, 4), (1, 3), (2, 2), (4, 0), (0, 5), (2, 3), (3, 2), (4, 1),
        (5, 0), (1, 5), (4, 2), (5, 1), (6, 0), (0, 7), (1, 6), (2, 5),
        (3, 4), (0, 8), (4, 4), (5, 3), (5, 4), (6, 3), (7, 2), (0, 10),
        (1, 9), (3, 7), (8, 2), (1, 10), (2, 9), (4, 7), (5, 6), (6, 7),
        (7, 7), (13, 1), (14, 1), (8, 8), (0, 300)],
}


def endpoints():
    with ctx.workprec(180):
        two = arb(2)
        mark = (1+two**-122)/(arb('.04049846092781')*effective(LEVEL)*two.log())
        win = WIDTH*prime_density(arb('.04049846092782'))
        win *= 1-(WIDTH-1)*(1+two**-20)*mark
        assert WIDTH == 32767 and 0 < arb(P) < win < mark*WIDTH < arb(Q) < 1


def success(wins, losses):
    count = wins+losses
    used = min(count, 3)
    return 1-fmpq(comb(losses, used), comb(count, used))


def verify_grid(basis, coefficients):
    """Bound the winning probability on the integer triangle using Pascal updates."""
    degree = max(i+j for i, j in basis)
    denom = lcm(*(int(c.denominator) for c in coefficients))
    scaled = [int(c*denom) for c in coefficients]
    checks = 0
    for wins in range(BLOCKS+1):
        differences = [0]*(degree+1)
        for (i, j), coeff in zip(basis, scaled):
            differences[j] += comb(wins, i)*coeff
        for losses in range(BLOCKS-wins+1):
            total = wins+losses
            used = min(total, 3)
            ways = comb(total, used)
            assert ways*differences[0] <= denom*(ways-comb(losses, used)), (wins, losses)
            checks += 1
            for j in range(degree):
                differences[j] += differences[j+1]
    assert checks == comb(BLOCKS+2, 2)
    return denom, scaled


@cache
def certificate(degree):
    endpoints()
    basis = [(i, size-i) for size in range(degree+1) for i in range(size+1)]
    support = SUPPORT[degree]
    assert len(set(support)) == len(support) == len(basis)
    assert all(a >= 0 and f >= 0 and a+f <= BLOCKS for a, f in support)
    matrix = fmpq_mat([[comb(a, i)*comb(f, j) for i, j in basis] for a, f in support])
    rhs = fmpq_mat([[success(a, f)] for a, f in support])
    moments = fmpq_mat([[comb(BLOCKS, i)*comb(BLOCKS-i, j)*P**i*(Q-P)**j]
                        for i, j in basis])
    coeff = matrix.solve(rhs)
    mass = matrix.transpose().solve(moments)
    assert matrix*coeff == rhs and matrix.transpose()*mass == moments
    assert min(mass.entries()) >= 0 and sum(mass.entries()) == 1
    value = (moments.transpose()*coeff)[0, 0]
    assert (mass.transpose()*rhs)[0, 0] == value
    denom, scaled = verify_grid(basis, coeff.entries())
    return value, denom, scaled


def gross(degree):
    """Worst-case success under the rounded block moments, before all debits."""
    return arb(certificate(degree)[0])


def miniature():
    # Across all ternary rows, verify the random ordering formula independently
    # by direct first-three selection and the factorial-moment product identity.
    size = 7
    checks = 0
    for a in range(size+1):
        for f in range(size-a+1):
            hits = total = 0
            for active in combinations(range(size), a+f):
                for locations in combinations(active, a):
                    total += 1
                    hits += any(i in locations for i in active[:3])
            assert fmpq(hits, total) == success(a, f)
            checks += total
    assert checks == 3**size
    sums = {(i, j): fmpq(0) for i in range(size+1) for j in range(size+1-i)}
    for sequence in product(range(3), repeat=size):
        a = sequence.count(1)
        f = sequence.count(2)
        mass = P**a*(Q-P)**f*(1-Q)**(size-a-f)
        for i in range(a+1):
            for j in range(f+1):
                sums[i, j] += comb(a, i)*comb(f, j)*mass
    for (i, j), moment in sums.items():
        assert moment == comb(size, i)*comb(size-i, j)*P**i*(Q-P)**j
    print('ordered rows, factorial moments', checks, len(sums))


if __name__ == '__main__':
    miniature()
    with ctx.workprec(180):
        for degree in SUPPORT:
            value, denom, scaled = certificate(degree)
            print('degree, support size, tested pairs, gross',
                  degree, len(scaled), comb(BLOCKS+2, 2), gross(degree))
            if degree == 4:
                print('degree four denominator, coefficients', denom, scaled)
        assert gross(3) < arb('.5') < arb('.52411') < gross(4)
        assert gross(5) < arb('.55') < gross(6) < gross(8) < arb('.571')
