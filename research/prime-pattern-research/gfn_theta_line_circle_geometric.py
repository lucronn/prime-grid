"""Geometric signed endpoints on two full-size, variable-width parity trees."""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import accumulate

from gfn_theta_line_circle_cofactor import N, up
from gfn_theta_line_circle_local import RISK, score
from gfn_theta_line_circle_prefix import floor_at
from gfn_theta_line_linear import FLOOR


CAP = F("31.086458513828")
DEPTH = 14
FIXED = (1, 639, 640, 512, 512, 640, 640, 512, 512, 640, 640, 512, 512, 640, 639, 1)


def balanced(total, count):
    base, extra = divmod(total, count)
    return [base]*(count-extra)+[base+1]*extra


def unequal(z):
    counts = [1 << j for j in range(10, -1, -1)]+[1]
    weights = [F(a)/(1+z*F(a, 2048)) for a in counts]
    quotas = [N*w/sum(weights) for w in weights]
    sizes = [int(v) for v in quotas]
    order = sorted(range(len(sizes)), key=lambda i: quotas[i]-sizes[i], reverse=True)
    for i in order[:N-sum(sizes)]:
        sizes[i] += 1
    leaves = []
    for slots, count in zip(sizes, counts):
        for block in balanced(slots, count):
            leaves.extend([1, *balanced(block-2, 6), 1])
    return leaves


def tree(widths, bits, cases):
    """Visit both replies at every cut, carrying only the two known precisions."""
    edges = list(accumulate(widths, initial=0))
    assert len(widths) == 1 << DEPTH and edges[-1] == N and len(bits) == DEPTH
    levels = Counter()
    groups = []

    def walk(a, b, left_bits, right_bits, depth):
        if depth == DEPTH:
            assert b == a+1 and widths[a] > 0
            k = min(left_bits, right_bits)
            if widths[a] > 1:
                assert k >= 3 and widths[a] <= 2**(k-2)
                cases.add((widths[a], k))
            else:
                assert k <= 1 or a == 0
            if b == len(widths):
                groups.append(widths[a])
            return 1, 0
        m = (a+b)//2
        precision = bits[depth]
        if b == len(widths):
            groups.append(edges[m]-edges[a])
            levels[precision] += edges[m]
        left, first = walk(a, m, left_bits, precision, depth+1)
        right, last = walk(m, b, precision, right_bits, depth+1)
        return left+right, edges[m]-edges[a]+max(first, last)

    count, visits = walk(0, len(widths), max(bits), 0, 0)
    assert count == len(widths) and sum(groups) == N
    print("Groups", groups)
    print("Local visits, cumulative by width and total", visits, dict(levels), sum(levels.values()))
    return F(sum(g*g for g in groups), N*N)


def layout(widths, bits, cases, margin):
    concentration = tree(widths, bits, cases)
    bound = concentration+F(".005") if margin else F(".34")
    assert concentration <= bound <= F(".34")
    pairs = sum(w*(w-1) for w in widths)
    error = up(RISK*CAP*pairs/N)
    floors = [floor_at(error, bound, rho) for rho in (D(1), D(".99"))]
    print("Bits, max leaf, sum squares, pair loss, nominal, .99, .99 at .34",
          sum(bits), max(widths), float(concentration), float(error),
          *(round(x, 12) for x in (*floors, score(error))))
    return min(floors), score(error)


def decoder(cases):
    checked = wrong = short = extra = 0
    for k in (11, 12):
        modulus = 1 << k
        table = {}
        residue = 1
        for e in range(1 << (k-2)):
            table[residue] = table[-residue % modulus] = e
            residue = 5*residue % modulus
        assert residue == 1 and len(table) == modulus//2
        for width, bits in sorted(cases):
            if bits != k:
                continue
            factor = pow(5, width, modulus)
            # Distinct addresses colliding at one less bit, even with a known sign.
            seen = set()
            for e in range(width):
                tag = pow(5, e, modulus//2)
                short += tag in seen
                seen.add(tag)
            for index in range(width):
                for sign in (-1, 1):
                    term = sign*pow(5, width-index-1, modulus)
                    for start in (0, 99, 777, 3211):
                        end = (start*factor+term) % modulus
                        residual = (end-start*factor) % modulus
                        assert width-1-table[residual] == index
                        wrong += table[(end-start) % modulus] != width-1-index
                        checked += 1
                    noise = 2 if index+1 < width else 10
                    extra += table[(term+noise) % modulus] != width-1-index
    assert short and wrong and extra
    print("Width/precision pairs, controls, wrong transport, short, contaminated",
          len(cases), checked, wrong, short, extra)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 48
        cases = set()
        passing, old = layout(FIXED*1024, [1]*10+[11]*2+[12]*2, cases, False)
        assert passing == old > FLOOR
        for z in (0, 1, F(3, 2)):
            print("Shape", z)
            passing, old = layout(unequal(z), [1]*11+[12]*3, cases, True)
            assert old < FLOOR and (passing > FLOOR) == (z > 0)
        decoder(cases)
