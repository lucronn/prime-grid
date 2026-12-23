"""How many additional GFN rows could adaptive prime-column scheduling remove?"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import prod

from flint import arb, ctx
from gmpy2 import jacobi
import numpy as np

from gfn_shift_four import axis


L = 1 << 55
K = 5 << 57
MAX_D = 56_584_254_208
QUOTAS = (1_654_046, 1_670_831)
DISTANCES = (1, 2, 4, 8, 16, 32, 48, 56, 64)  # units of K/64


def kernels(low, high):
    values, factors = axis(low, high)
    odd = []
    for value, row in zip(values, factors, strict=True):
        kernel = prod(p for p, e in Counter(row).items() if p != 2 and e % 2)
        assert prod(row) == value
        odd.append(kernel)
    return np.array(odd, dtype="<i8")


def collisions():
    """Overcount repeated kernels by including rejected and duplicate pairs."""
    left = kernels(237377, 247389)
    right = kernels(219468, 228725)
    assert 247389*228725 < MAX_D
    grid = np.empty((len(left), len(right)), dtype="<i8")
    for i, x in enumerate(left):
        g = np.gcd(x, right)
        grid[i] = (x//g)*(right//g)
    ordered = grid.ravel()
    ordered.sort()
    assert len(ordered) == 5_760_000 and ordered[-1] < MAX_D
    print("Sorted kernel SHA256", sha256(ordered).hexdigest())

    first = groups = largest = pairs = 0
    while first < len(ordered):
        last = min(first+100_000, len(ordered))
        while last < len(ordered) and ordered[last-1] == ordered[last]:
            last += 1
        cuts = np.flatnonzero(np.diff(ordered[first:last]))+1
        counts = np.diff(np.r_[0, cuts, last-first])
        groups += len(counts)
        largest = max(largest, int(counts.max()))
        pairs += int((counts*(counts-1)).sum())
        first = last
    print("Distinct kernels, maximum multiplicity, ordered collisions", groups, largest, pairs)
    assert (groups, largest, pairs) == (4_874_247, 293, 4_820_680)
    return pairs


def character_checks():
    """Directly sum shifted triangular weights, including imprimitive products."""
    checks = 0
    for d, e in combinations((1, 5, 7, 11, 35, 55, 77, 385), 2):
        for start in (-45, 0, 17):
            for m in (1, 2, 9, 32, 89, 512):
                total = 0
                for j in range(3*m-2):
                    count = min(j+1, m, 3*m-2-j)
                    k = start-(m-1)+j
                    assert (count == m) == (start <= k < start+m)
                    total += count*jacobi(1+(k << 24), d*e)
                assert total**2 <= 2*d*e*m*m
                checks += 1
    print("Character sum controls", checks)


def adaptive_checks():
    """Enumerate two-row policies choosing a second column after the first mask."""
    positions = (3, 4, 5, 7)
    initial = set(positions[:2])
    # Two hits coincide at k=3, are disjoint at 4, and are singletons at 5 and 7.
    outcomes = {3: (3, 0, 0), 4: (1, 2, 0, 0), 5: (1, 0, 0, 0, 0), 7: (2, 0, 0, 0, 0, 0, 0)}

    def risk(k, row):
        return Fraction(sum(bool(mask & row) for mask in outcomes[k]), k)

    def survival(chosen, row):
        return prod(1-risk(k, row) for k in chosen)

    policies = paths = 0
    for first in positions:
        for follow in product([k for k in positions if k != first], repeat=4):
            for row in (1, 2):
                base = survival(initial, row)
                mass = live = advantage = 0
                for mask in outcomes[first]:
                    second = follow[mask]
                    chosen = {first, second}
                    probability = Fraction(1, first*second)
                    current = survival(chosen, row)
                    upper = sum(risk(k, row)/(1-risk(k, row)) for k in chosen-initial)
                    upper -= sum(risk(k, row) for k in initial-chosen)
                    assert base-current <= base*upper
                    for reply in outcomes[second]:
                        alive = int(not ((mask | reply) & row))
                        weighted = probability*alive/current
                        mass += weighted
                        live += probability*alive
                        advantage += weighted*(base-current)
                        paths += 1
                assert mass == 1 and advantage == base-live
            policies += 1
    print("Adaptive policies and row paths", policies, paths)


def harmonic(end):
    """Brun–Titchmarsh bound on the sum of 1/(k-1) over [L,end)."""
    upper = arb(end)
    lower = arb(L)
    return (4*(upper+1)/((upper-1)*upper.log())
            +4*((lower+1)/(lower-1))**2*(upper.log()/lower.log()).log())


def limit(n, pairs, equal_count):
    """Upper bound on extra mean removal, before any extra prime count credit."""
    eps = arb("1e-13")
    assert (arb(256)/(L-2)).exp()-1 < eps
    minimum = arb(67)/100
    penalty = arb(65)/100
    assert (-harmonic(K)).exp() > minimum
    if equal_count:
        maximum = arb(11)/10
        assert 4*(K+1)/arb(K).log() < (K-1)/arb(10)
        diagonal = minimum*(maximum-minimum)
    else:
        maximum = arb(2)
        assert (K-L) < K-1
        diagonal = arb(1)
    variance = diagonal/n+eps
    collision_weight = (maximum*n+(1+eps)*pairs)/n**2

    def moment(length):
        return 2*length*collision_weight+arb(2).sqrt()*MAX_D*(1+eps)

    stride = K//64
    length = 2*stride
    near = (4*length*moment(length)/arb(length).log()).sqrt()/(2*(K-stride))
    far = arb(0)
    for a, b in zip(DISTANCES, DISTANCES[1:]):
        gap = arb(a)/64
        for start, stop in ((K+a*stride, K+b*stride), (max(L, K-b*stride), K-a*stride)):
            assert stop > start >= L
            far += moment(stop-start)/(8*start*penalty*gap)
    clipping = variance*harmonic(2*K)/(8*(minimum-penalty))
    bound = near+far+clipping+arb(1)/(K-1)
    rows = bound*n
    assert rows < (63 if equal_count else 72)
    print("Rows, equal prime cap, variance, near, far, clipping, fraction, expected rows",
          n, equal_count, *(v.str(15) for v in (variance, near, far, clipping, bound, rows)))
    if not equal_count:
        # h + sqrt(V h) must at least cover twice the remaining fractional gain.
        goal = 2*(arb(1)/100-bound)
        h = (((variance+4*goal).sqrt()-variance.sqrt())/2)**2
        assert h > 0 and h*K > 14_200_000_000_000_000
        print("Extra prime joins needed for one point, fraction of raw quota",
              (h*K).str(17), (h*K/(K-L)).str(15))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    character_checks()
    adaptive_checks()
    pairs = collisions()
    with ctx.workprec(192):
        print("Harmonic caps through K and 2K", harmonic(K).str(15), harmonic(2*K).str(15))
        for n in QUOTAS:
            for equal in (True, False):
                limit(n, pairs, equal)
