"""Jump across the late roots in the square-height tree and verify the next two steps."""

from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bridge import L
from proth_diffusion_farey import children, tree_counts


def expand(nodes):
    return [child for node in nodes for child in children(*node)]


def late(root, age):
    """All triples of an equal-even root before the first possible comparison change."""
    scale = 2 << age
    return [((1 << (2*root-2))-u*(scale-u), scale*u, scale*(scale-u))
            for u in range(1, max(2, scale//2), 2)]


def root_residue(r, factor, modulus):
    square = fmpz(factor) << (2*r)
    value = square.isqrt()
    assert 0 <= square-value*value <= 2*value
    return int(value % modulus)


def gate(r):
    """Parity of odd integers in two open intervals with irrational endpoints."""
    j = pow(2, r, 60)
    a = root_residue(r, 55, 60)
    b = root_residue(r, 39, 60)
    floors = [(8*j-a-1)//6, (8*j-b-1)//10, (b-2*j)//10, (10*j-a-1)//6]
    return a, b, [v % 4 for v in floors], sum((v+1)//2 for v in floors) % 2


def compare():
    prior = post = 0
    for r in range(5, 14):
        nodes = [((1 << (2*r-2))-1, 2, 2)]
        for age in range(r):
            assert sorted(nodes) == sorted(late(r, age))
            bits = tuple(value % 2 for value in tree_counts(nodes))
            assert bits == (int(age == 3), 0, int(age == 1))
            prior += len(nodes)
            if age+1 < r:
                nodes = expand(nodes)
        values = [0, 0]
        for x, y, z in nodes:
            first = expand([(x, y, z)])
            assert tree_counts(first)[2] == 0
            second = expand(first)
            a, b, _ = tree_counts(second)
            assert a % 2 == int(x > 3*y and x % 32 == 1) and b == 0
            c = tree_counts(expand(second))[2]
            expected = (3*y < 5*x and 3*x < 5*y) ^ (3*z < 5*x+4*y and 4*y < 3*z+3*x)
            assert c % 2 == expected
            values[0] ^= a % 2
            values[1] ^= c % 2
            post += 1
        limit = (4*pow(2, r-1, 16)-1-root_residue(r-1, 15, 16)) % 16
        assert values[0] == int(1 <= limit < 15)
        assert values[1] == gate(r)[-1]
    print("Nodes checked before and at the change", prior, post)


def same_low_bits():
    # Each comparison input is a quadratic in j. Coefficients stay below 16*6^3
    # in absolute value, so j=2^16 has the same signs and residues as the target.
    j = 1 << 16
    choices = [(16*j*j+1-j, j, j*j-j), (4*j*j+1-2*j, 2*j, 4*j*j-2*j)]
    totals = []
    for node in choices:
        assert tuple(x % j for x in node) == (1, 0, 0)
        first = expand([node])
        third = expand(expand(first))
        totals.append((tree_counts([node])[2], tree_counts(first)[1], tree_counts(third)[0]))
    assert totals == [(0, 0, 8), (0, 0, 1)]
    print("Equal-residue nodes, contributions by level", totals)


def target():
    n = (L-1)//4
    assert n == 41_524_100 and 2*n+1 == (L+1)//2
    # floor(2^n sqrt(15)) = 15 mod 64 from the earlier 8T triangle replay.
    limit = (-1-15) % 16
    assert limit == 0
    print("Final two radical residues, endpoint floors modulo four and parity", gate(n-1))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    compare()
    same_low_bits()
    target()
    print("CPU seconds", round(process_time()-start, 4))
