"""Check two overlapping three-product rows and their two neighbors.

Let a,b,c,d,e,f be the scaled digits, M=2**18, p=1+2MP, q_i=1+2Mt_i
and C_i=product(q)/q_i. For pivot h the exact emission is
    D = C_h L_h + sum_i lambda_i (C_h-C_i) v_i/M.
In the field, multiply by 2M/C_h. The level has weight 2M and each
tail has weight 2 lambda_i (t_i-t_h)/(t_i-P), since C_i/C_h=q_h/q_i.
These two examples give integers at this common scale.

  P=2070, h=A: 2M D/C_A = 2M L_A - 153(b+d+e) - 192(c+d+f)
  P=2067, h=B: 2M D/C_B = 2M L_B - 132(-a+d+f) - 108(c+d+e)

Multiplying each row by -P restores head weight 1 because -2MP=1 mod p.
The same identities in the two fields, with their own head weight set to one,

  P=2070: D/C_A = L_A + 316710(b+d+e) + 397440(c+d+f)
  P=2067: D/C_B = L_B + 272844(-a+d+f) + 223236(c+d+e)

These are field congruences. Each row may choose its own pivot. The first
cost allows only disjoint groups. The second also allows any three-product
row using one head and two signed words. Both costs count weighted terms,
including the head, and omit the preparation of sums.
"""

from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, prod


M = 1 << 18
P = (2070, 2067, 2049, 2015, 2010)
T = (2105, 2102, 2097, 2090, 2084, 2081)
Q = tuple(1+2*M*t for t in T)
C = tuple(prod(Q)//q for q in Q)
SCALES = (836, 816, 324, 230, 51, 44)
WORDS = [v for v in product(range(-2, 3), repeat=5)
         if v > (0,)*5 and sum(map(abs, v)) <= 3 and gcd(*v) == 1]


def weights(scales, source, h):
    """Use the full integer cofactors independently of the small fractions."""
    p = 1+2*M*source
    inv = pow(C[h], -1, p)
    row = []
    for i, scale in enumerate(scales):
        if i != h:
            diff, rem = divmod(C[h]-C[i], M)
            assert rem == 0
            value = scale*diff*inv % p
            assert value not in (0, 1, p-1)
            row.append(value)
    return tuple(row)


def check_crossings():
    # Each displayed string gives the signed contributions at A through F.
    examples = ((2070, 0, 153, "0+0++0", 192, "00++0+"),
                (2067, 1, 132, "-00+0+", 108, "00+++0"))
    for source, h, x, first, y, second in examples:
        p = 1+2*M*source
        sign = {"0": 0, "+": 1, "-": -1}
        small = [-x*sign[a]-y*sign[b] for a, b in zip(first, second)]
        assert small == [Fraction(2*scale*(t-T[h]), t-source) for t, scale in zip(T, SCALES)]
        full = weights(SCALES, source, h)
        assert full == tuple(-source*w % p for i, w in enumerate(small) if i != h)
        print("P, pivot, group weights, shared d", source, "ABCDEF"[h],
              source*x, source*y, source*(x+y))


def disjoint(row, p):
    """The head is alone. Partition the five tails by their first unused slot."""
    @cache
    def visit(rest):
        if not rest:
            return 0
        a, *others = rest
        cost = 1+visit(tuple(others))
        for b in others:
            if b in (a, 2*a, p-2*a) or a in (2*b, p-2*b):
                tail = list(others)
                tail.remove(b)
                cost = min(cost, 1+visit(tuple(tail)))
        if others.count(a) >= 2:
            others.remove(a)
            others.remove(a)
            cost = min(cost, 1+visit(tuple(others)))
        return cost

    return 1+visit(tuple(min(x,p-x) for x in row))


def two_words(target, p):
    """Proportional projections of distinct words certify a two-word span."""
    # A word misses at least two slots, so its image cannot vanish. The
    # primitive words have a fixed sign and every minor is smaller than p.
    assert all(x % p for x in target)
    seen = set()
    for w in WORDS:
        image = [(w[i]*target[0]-w[0]*target[i]) % p for i in range(1, 5)]
        factor = pow(next(v for v in image if v), -1, p)
        direction = tuple(x*factor % p for x in image)
        if direction in seen:
            return True
        seen.add(direction)
    return False


def compare(scales):
    base, expanded, hits = [], [], []
    for source in P:
        p = 1+2*M*source
        costs = []
        possible = False
        for h in range(6):
            row = weights(scales, source, h)
            costs.append(disjoint(row, p))
            # Choose one head L_h or L_h ± v_i. Subtract it from any
            # other head, leaving a legal word of absolute sum at most two.
            for shift in range(-5, 6):
                target = list(row)
                if shift:
                    target[abs(shift)-1] -= 1 if shift > 0 else -1
                if two_words(target, p):
                    hits.append((source, "ABCDEF"[h], shift))
                    possible = True
        base.append(min(costs))
        expanded.append(3 if possible else min(costs))
    print(scales, "disjoint", base, sum(base), "with two-word rows", expanded, sum(expanded),
          "three-product pivots", hits)
    return base, expanded, hits


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact checks")
    assert len(WORDS) == 105
    top = (1 << 31)-1
    assert 3*(max(Q)//2) <= top < 4*(min(Q)//2)
    assert min(Q)+2*(min(Q)//2) > top and 2*min(Q) > top
    assert max(Q)+sum(SCALES)*max(T)+max(Q)//2 <= top
    check_crossings()
    both = [(2070, "A", 0), (2067, "B", 0)]
    assert compare(SCALES) == ([4, 4, 6, 6, 6], [3, 3, 6, 6, 6], both)
    assert compare((835, 816, 324, 230, 51, 44)) == (
        [4, 5, 6, 6, 6], [3, 5, 6, 6, 6], both[:1])
    assert compare((836, 816, 324, 229, 51, 44)) == (
        [4, 4, 6, 6, 6], [4, 4, 6, 6, 6], [])
