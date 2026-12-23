"""One discriminant and sign test for complete subtrees of the four strict counts."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_farey import children, marked
from proth_diffusion_fareyreal import HEIGHTS as NONSQUARES, local, marks
from proth_diffusion_squarerange import HEIGHTS, prime_table, roots


def root(level):
    return (1 << (2*level-2))-1, 2, 2


def level_nodes(level):
    nodes = [(3, 2, 2)]
    for r in range(3, level+1):
        nodes = [root(r)] + [child for t in nodes for child in children(*t)]
    return nodes


def base(node):
    x, y, z = node
    hits = sum(local(c, x, y, z) for c in NONSQUARES)
    hits += sum(x > a and (x-a) % 32 == 1 for a in (y, z))
    return hits % 2


def correction(stage, odd, even):
    if stage == 2:
        return (even % 64 == 16 and odd % 8 == 1) or (
            even % 16 == 4 and odd % 16 in (5, 9, 13))
    return stage == 3 and even % 16 == 4 and odd % 8 == 5


def literal(node, k):
    """Expand all children, including only the single legal child of a tie."""
    if k == 0:
        return base(node)
    x, y, z = node
    hits = sum(correction(k, a, y+z) for a in (x+y, x+z) if a > y+z)
    return (hits + sum(literal(child, k-1) for child in children(*node))) % 2


@cache
def rows(k):
    """List all mixed rows with odd positive A, from the opposite pair A,B or A,C."""
    result = []
    for p in HEIGHTS:
        radius = p << (2*k)
        for r in range(-isqrt(radius-1), isqrt(radius-1)+1):
            product = radius-r*r
            for d in range(1, isqrt(product)+1):
                q, rem = divmod(product, d)
                if rem:
                    continue
                for a in ((d,) if d == q else (d, q)):
                    if not a % 2:
                        continue
                    b = -product//a
                    c = a+b+2*r
                    result.append((a, b, c))
                    if c >= 0:
                        result.append((a, c, b))
    assert len(result) == len(set(result))
    return result


def halfspace(node, k):
    x, y, z = node
    parity = 0
    for a, b, c in rows(k):
        value = a*x+b*y+c*z
        parity ^= value < 0 and value % 32 in (1, 31)
    return parity


@cache
def flips(k):
    return [(a, b, c) for a, b, c in rows(k) if b < 0 and b % 2]


def reversal(node, k):
    x, y, z = node
    return sum((a*x+b*y+c*z) % 32 in (1, 31) for a, b, c in flips(k)) % 2


def residues():
    for total in range(1, 32, 4):
        for y in range(0, 32, 2):
            x = (total-y) % 32
            yield x, y, -x*y*pow(total, -1, 64) % 64


def alternatives(x, a, b):
    """Both signed linear substitutions, independent of the order of x and a."""
    return (x-a, 2*a, 2*a+4*b), (a-x, 2*x, 2*x+4*b)


def residue_key(node):
    x, y, z = node
    assert (x+y) % 4 == 1 and y % 2 == 0 and (x*y+x*z+y*z) % 64 == 0
    return x % 32, y % 32


def constants():
    tables = [{residue_key(t): base((65536+t[0], 64+t[1], 128+t[2])) for t in residues()}]
    for k in (1, 2, 3):
        previous = tables[-1]
        current = {}
        for x, y, z in residues():
            hit = 0
            for a, b in ((y, z), (z, y)):
                left, right = alternatives(x, a, b)
                first = previous[residue_key(left)] ^ correction(k, x+b, a+b)
                second = previous[residue_key(right)] ^ reversal((x, a, b), k)
                assert first == second
                hit ^= first
            current[x, y] = hit
        tables.append(current)
    return tables


def check_tables():
    tables = [marks(p) for p in NONSQUARES]
    for key in tables[0]:
        k, a, e = key
        original = marked(k+1, a, e) + sum(table[key] for table in tables)
        assert original % 2 == correction(k, a, e)
    weights = []
    for k in (1, 2, 3, 4):
        weights.append(sum(reversal(t, k) for t in residues()))
        for t in residues():
            total = 0
            for x, y, z in alternatives(*t):
                total += reversal((x, y, z), k) + reversal((x, z, y), k)
            assert total % 2 == reversal(t, k+1)
    offsets = constants()
    sizes = [sum(table.values()) for table in offsets]
    assert weights == [48, 64, 64, 0] and sizes == [40, 32, 16, 0]
    assert all(literal(root(14), k) == 0 for k in range(4))
    print("Correction keys, R weights, offsets", len(tables[0]), weights, sizes)
    print("Mixed rows and R rows", [(len(rows(k)), len(flips(k))) for k in range(1, 6)])
    comparisons = 0
    for t in level_nodes(9)[1:]:
        for k in range(6):
            expected = offsets[k][residue_key(t)] if k < 3 else 0
            assert literal(t, k) == halfspace(t, k) ^ expected
            comparisons += 1
    print("Literal comparisons", comparisons)


def strict_counts(h):
    """Direct enumeration by m=4^t n using all permitted residues of i/2^t."""
    table = prime_table(isqrt((7 << (2*h))-1)//2)
    counts = []
    for p in HEIGHTS:
        total = 0
        for t in range(h//2+1):
            scale = 1 << (h-t)
            height = p*scale*scale
            slope = 4 << (2*t)
            for n in range(1, isqrt((height-1)//slope)+1, 2):
                # Odd squares modulo 8 are 1. This discards impossible n early.
                if (height-slope*n*n-1) % 8 not in (n % 8, -n % 8):
                    continue
                solutions = roots(p, n, table)
                if not solutions:
                    continue
                bound = isqrt(height-slope*n*n-1)
                inverse = pow(16, -1, n)
                for w in range(1, 16, 2):
                    if (height-slope*n*n-w*w) % 32 not in (n % 32, -n % 32):
                        continue
                    for r in solutions:
                        offset = w+16*((scale*r-w)*inverse % n)
                        total += (bound-offset)//(16*n)+1
        counts.append(total)
    return counts


def check_levels():
    for h in (13, 16, 17):
        direct = strict_counts(h)
        if h == 13:
            assert direct == [9981, 5251, 5980, 11183]
        if h == 16:
            assert direct[0] == 117455
        nodes = level_nodes(h-2)[1:]
        count = sum(literal(t, 3) for t in nodes)
        assert (sum(direct)-count) % 2 == 0
        print("h, strict totals, odd nodes, coordinate", h, direct, count, 1 ^ (count % 2))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_tables()
    check_levels()
    print("CPU seconds", round(process_time()-start, 4))
