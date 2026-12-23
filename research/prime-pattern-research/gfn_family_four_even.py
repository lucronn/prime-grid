"""The 2,675² screen, odd-part stock bound and primary classes for C=4(xy)^4."""
from collections import Counter
from decimal import localcontext
from hashlib import sha256
from struct import pack

import numpy as np
from flint import arb, ctx

import gfn_family_four_twist as twist
from gfn_family_four_twist_cost import height
from gfn_family_square_cost import BUCKET, SPAN


SIZE = 2675
CAP = 3
SEED = 20261223921
CLASS_DIGEST = {
    32: "0b66ae532a155511e062e8951ac0d3556ce5a68141f6a7c3fbf6d79b92a10044",
    40: "8853e66f6e80fe5e7d5c1db1b4172f2c3ed7a99cdb32e71bd39c0a3681396b6f",
}


def axes():
    x, y = [twist.axis(*pair, size=SIZE, max_twos=CAP) for pair in twist.AXES]
    left, right = [{p for row in table.values() for p in row} for table in (x,y)]
    assert min(x) > max(y) and 2 in left & right
    assert max(left | right)**8 < 1 << 87
    assert all(n%3 and n%16 for n in (*x,*y))
    print("Left, right, combined seed counts and maximum",
          len(left), len(right), len(left | right), max(left | right))
    return x, y


def screen():
    x, y = axes()
    eligible = twist.candidates(x, y, max_twos=2*CAP)
    assert eligible[0] >= twist.MINIMUM and eligible[-1] <= twist.MAXIMUM
    live = twist.screen(x, y, eligible)
    assert len(live) == 5_051_947
    assert sha256(live).hexdigest() == "3fdc19bf4b7927b53421af9d65254d0ccd30dcb89cef7765118d4716ed17d129"
    return live


def census(live, *, depth=32):
    # Price sorted groups of 4,096 within each class s=v2(C).
    # The lower log bound pays for W<2^373, the upper for W>=2^37.
    lo, hi = height(live[0])-374, height(live[-1])-38
    histogram = Counter()
    fixtures = []
    powers = (live & 127).astype(np.uint8)
    twos = powers & -powers
    for a in range(2*CAP+1):
        part = live[twos == 1 << a]
        s = 2+4*a
        assert len(part) > 1
        print("Radix valuation, population, endpoints", s, len(part), part[0], part[-1])
        fixtures.extend((int(part[0]), int(part[len(part)//2]), int(part[-1])))
        for start in range(0, len(part), 4096):
            group = part[start:start+4096]
            spans = (height(group[0])-374)//SPAN
            upper = height(group[-1])-38
            bucket = min(hi, (upper+BUCKET-1)//BUCKET*BUCKET)
            assert 316 <= spans <= 317 and upper <= bucket
            histogram[spans, bucket, s] += len(group)
    assert histogram.total() == len(live)
    digest = sha256()
    for (b, top, s), count in sorted(histogram.items()):
        digest.update(pack("<IIII", b, top, s, count))
    assert digest.hexdigest() == CLASS_DIGEST[depth]
    print("Log bounds, classes, SHA-256", lo, hi, len(histogram), digest.hexdigest())
    classes = [(b, s, top, count) for (b, top, s), count in histogram.items()]
    return classes, lo, hi, fixtures


def main():
    live = screen()
    census(live)
    hits = twist.sample(live, seed=SEED)
    rate = twist.variance(max_twos=2*CAP)
    assert 2*(-arb(27)).exp() < arb("1e-10")
    twist.stock(hits, len(live), rate)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 60
        main()
