"""Check the remaining two scalar forward levels after a bounded byte decoder."""
from fractions import Fraction
from itertools import product
from math import floor, gcd

from gfn_discovery_byte_offset import CHUNK, LIMIT, PRIMES, R, bounds, weighted_bound
from gfn_discovery_tiles import root, splits
from gfn_skip_layers import layers
from gfn_skip_wings_range import encode, times


def advance(m, q):
    exact = floor(Fraction(q,2)+Fraction(m*(q//2),R))
    assert exact == weighted_bound(m,q)
    return m+exact


def signed_products(q, m, roots):
    trials = ties = 0
    for w in roots:
        _, t = encode(w,q)
        inputs = {0,1,-1,m,-m}
        # Nonzero t gives a half-integer exactly when x is an odd
        # multiple of R/(2 gcd(t,R)). Check both signs when reachable.
        if t:
            half = LIMIT//gcd(t,R)
            if half <= m:
                inputs.update((half,-half))
        for x in inputs:
            y = times(x,w,q)
            assert y%q == (x*w)%q and abs(y) <= weighted_bound(m,q)
            assert abs(y)+m < LIMIT
            if x*t%R == LIMIT:
                assert y+times(-x,w,q) == -q
                ties += 1
            trials += 1
    return trials,ties


def check_field(q):
    _, _, decoded = bounds(q)
    assert decoded == advance(CHUNK,q)
    intermediate = advance(decoded,q)
    final = advance(intermediate,q)
    scalar = layers(q,False)[5]
    assert final <= scalar < LIMIT, (q,final,scalar)
    samples = ties = 0
    for m, roots in (
            (CHUNK, (0,1,-1,q//2,-(q//2),65536)),
            (decoded, [root(q,3,k) for k in range(8)]),
            (intermediate, [root(q,4,k) for k in range(16)])):
        count, equal = signed_products(q,m,roots)
        samples += count
        ties += equal

    # Independent evaluation at the four roots represented by the two
    # consecutive splits. Reversing the two children must be visible.
    mistakes = trials = 0
    for i in range(8):
        points = [root(q,4,2*i+j)*s%q for j in range(2) for s in (1,-1)]
        assert len(set(points)) == 4
        for data in product((-decoded,0,decoded),repeat=4):
            actual = list(data)
            splits(actual,q,i)
            expected = [sum(v*pow(w,j,q) for j,v in enumerate(data))%q for w in points]
            residues = [v%q for v in actual]
            assert residues == expected and max(map(abs,actual)) <= final
            mistakes += residues[2:]+residues[:2] != expected
            trials += 1
    assert mistakes
    return decoded,intermediate,final,scalar-final,samples,ties,trials,mistakes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    assert len(PRIMES) == 64
    rows = list(map(check_field,PRIMES))
    print("Maxima after decoder and two splits",*[max(c) for c in list(zip(*rows))[:3]])
    print("Minimum slack to K",min(row[3] for row in rows))
    print("Products, ties, vectors, detected child swaps",*[sum(c) for c in list(zip(*rows))[4:]])
