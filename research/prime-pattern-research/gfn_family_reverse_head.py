"""Verify the 32-bit high-word carry against both d=484 B plans using integers."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
from random import Random
import re


R, C, B = 1 << 32, 1 << 16, 1 << 24
F = R*C
LIMIT = R//2
GUARD = Fraction(9951, 10000)
VARIABLE = [1085276161, 1083703297, 1006108673, 976224257, 957349889]
FIXED = [1103626241, 1102053377, 1099431937, 1095761921, 1092616193, 1091043329]
S, T = prod(VARIABLE), prod(FIXED)
RADIX = 484*S
MANIFEST = "9a5f1550018e6adaf37a3a4cd61bcc72373e242afd2ddc921c7c5dd52dca735a"
# The signed coefficient of the predecessor in each archived output row.
ENCODED = [-169833864, -91142757, -113869410, 3725830, -124901737,
           -374668334, -184479057, -511637103, -359337843, 505958642, -164767384]


def nearest(x, q):
    return (x+q//2)//q


def center(x, q):
    return x-nearest(x, q)*q


def row(weights):
    cross = sum(weights[i]*weights[i+1] for i in range(0, len(weights)-1, 2))
    assert abs(cross) < 1 << 63 and max(map(abs, weights)) < 1 << 30
    return [weights, cross]


def original_plan(a):
    """Derive the cofactor multipliers from the inverse scaling equations."""
    assert RADIX == 535255573885629324128182618837934620010063331812
    assert S*T >= 5450*RADIX**2
    fields = VARIABLE+FIXED
    parts, cofactors = [], []
    for i, (q, word) in enumerate(zip(fields, ENCODED, strict=True)):
        scale = word*pow(R, -1, q) % q
        assert 0 < scale <= q//2 and q*(2-q) % R == 1
        base = S//q if i < 5 else S*(T//q)
        target = 1 if i < 5 else R
        k = target*R*pow((1 << 18)*scale**2*base, -1, q) % q
        assert k == 1 or k == next(n for n in range(2, 14) if pow(n, (q-1)//2, q) == q-1)
        assert k % 2 == 1
        if i < 5:
            parts.append(k*base)
        else:
            cofactors.append(k*(T//q))

    first = [row([center(R**2*x*pow(S*y, -1, q), q) for x in parts])
             for q, y in zip(FIXED, cofactors, strict=True)]
    output = []
    for i, (q, word) in enumerate(zip(fields, ENCODED, strict=True)):
        if i < 5:
            factors = [a*x for x in cofactors]+[a*T, 1]
        else:
            factors = [-RADIX, 1, a*cofactors[i-5]]
        output.append(row([center(x*word, q) for x in factors]))

    weights = [nearest(F*a*x, RADIX) for x in cofactors]
    hi = [nearest(w, B) for w in weights]
    lo = [center(w, B) for w in weights]
    recip = nearest(F*RADIX, a*T)
    whole = nearest(a*T, RADIX)
    frac = nearest((a*T-whole*RADIX)*B, RADIX)
    expected = {1: (86254579, 3263305, -4229318), 3: (28751526, 9789914, 4089263)}
    assert (recip, whole, frac) == expected[a]
    plan = [fields, [], [], True, [], [center(RADIX, q) for q in FIXED],
            first, row(hi), row(lo), recip, whole, frac, output]
    return plan, cofactors, weights


def archived_plans(folder):
    hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in folder.iterdir() if p.is_file()}
    assert sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest() == MANIFEST
    source = (folder/"gfn_discovery_direct_plan.h").read_text()
    entries = re.findall(r"parameters<([13])>\(\) \{\s*return (.*?);", source)
    assert len(entries) == 2
    return {int(a): json.loads(body.replace("{", "[").replace("}", "]").replace("LL", ""))
            for a, body in entries}


def bounds():
    """Uniform limits using the published field, multiplier and radix strip."""
    low, high = (256*3256033567)**4, (256*3536515888)**4
    assert low <= RADIX <= high and Fraction(995, 1000)+Fraction(65*(high+1), T) < GUARD
    mu_min, mu_max = Fraction(T, high), Fraction(3*T, low)
    caps = [(q+q//2+1)//2 for q in FIXED]
    mass = sum(caps)
    y = sum(Fraction(13*x, q) for x, q in zip(caps, FIXED, strict=True))
    level = int(y)+3
    assert F/mu_min+1 < LIMIT
    for base, limb in ((B, B//2), (C, C)):
        divisor = F//base
        error = 1+Fraction(mass*(2*limb+1), 2*F)
        top = mu_max*y+error
        margin = GUARD+error/mu_min+top/(2*F)
        assert margin < 1 and top < LIMIT and top*(F/mu_min+1) < 1 << 63
        weight = mu_max*13*divisor/min(FIXED)+2
        assert weight < 1 << 30 and max(caps)+max(weight, limb) < LIMIT
        assert 3*max(weight, limb)**2 < 1 << 63
        low_dot = mass*limb+65535*R
        high_dot = mass*weight
        final = high_dot+low_dot//base+1+level*(divisor//2)
        assert max(low_dot, high_dot, final) < 1 << 63
        assert level*(mu_max+2)+final/divisor+1 < LIMIT
        print("Low radix, guard plus error, max high weight", base, float(margin), int(weight))
    return caps


def paired(v, terms):
    weights, cross = terms
    total = -cross
    for i in range(0, 6, 2):
        left, right = v[i]+weights[i+1], v[i+1]+weights[i]
        assert max(abs(left), abs(right)) < LIMIT
        total += left*right-v[i]*v[i+1]
    assert abs(total) < 1 << 63
    return total


def samples(caps, old_high):
    yield from product(*[(-x, x) for x in caps])
    yield from product((-1, 0, 1), repeat=6)
    for i in range(1, 6):
        for sign in (-1, 1):
            v = [0]*6
            v[0], v[i] = sign*old_high[i], -sign*old_high[0]
            yield v
    rng = Random(20261224057)
    for _ in range(4096):
        yield [rng.randint(-x, x) for x in caps]


def packed(whole, frac):
    if frac == B//2:
        whole, frac = whole+1, -B//2
    assert -LIMIT <= frac*256 < LIMIT
    return whole, frac*256


def replay(plan, cofactors, weights, caps):
    old_high, old_low, recip, whole, frac = plan[7:12]
    hi = [2*(w//(2*C))+1 for w in weights]
    lo = [w-C*h for w, h in zip(weights, hi, strict=True)]
    assert all(-C <= x < C for x in lo)
    high, low = row(hi), row(lo)
    m, f = packed(whole, frac)
    assert m*R+f == whole*R+256*frac
    stats = Counter()
    for v in samples(caps, old_high[0]):
        stats["vectors"] += 1
        t0, u0 = paired(v, old_high), paired(v, old_low)
        t, u = paired(v, high), paired(v, low)
        exact = sum(x*w for x, w in zip(v, weights, strict=True))
        assert t0*B+u0 == t*C+u == exact and (sum(v)^t)&1 == 0
        z0 = ((t0 >> 24)*recip) >> 48
        z = ((t >> 32)*recip) >> 48
        stats["changed estimates"] += z != z0
        raw = sum(x*w for x, w in zip(v, cofactors, strict=True))
        floor = raw//T
        for j in (-floor, -floor-1):
            lifted = raw+j*T
            if abs(lifted) > GUARD*T:
                continue
            bit = lifted & 1
            assert -z0-((z0^bit^sum(v))&1) == -z-((z^bit^t)&1) == j
            assert -z-((z^bit^t^1)&1) != j
            stats["guarded levels"] += 1
            amount = exact+j*B*frac
            boundary = ((-amount) % F)//R
            near = 8*((boundary-4)//8)+4
            for draw in (4, 65532, near % 65536, (near+8) % 65536):
                expected = j*whole+(amount+draw*R)//F
                old = j*whole+(t0+(u0+draw*R)//B+j*frac)//B
                new = j*m+(t+(u+draw*R)//C+j*f)//R
                assert old == new == expected
                without_low = j*m+(t+draw*R//C+j*f)//R
                stats["omission faults"] += without_low != expected
                stats["draws"] += 1
    assert stats["changed estimates"] and stats["omission faults"]
    assert stats["guarded levels"] >= stats["vectors"]
    print("High, low", hi, lo)
    print(dict(stats))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic audit")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path, help="B confirmation archive source directory")
    args = cli.parse_args()
    archived = archived_plans(args.source) if args.source else None
    caps = bounds()
    assert packed(0, B//2) == (1, -LIMIT)
    for a in (1, 3):
        plan, cofactors, weights = original_plan(a)
        if archived is not None:
            assert plan == archived[a]
        print("Scalar, archived plan compared", a, archived is not None)
        replay(plan, cofactors, weights, caps)


if __name__ == "__main__":
    main()
