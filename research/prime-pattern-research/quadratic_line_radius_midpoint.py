"""Signed low words, a short determinant, and exact complete-radius theta points."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

from quadratic_line_cartier import ideal_points
from quadratic_line_fourth import lift
from quadratic_line_radius_code import Decoder
from quadratic_section import affine_box, solve_h
from quadratic_theta_block import theta


def direction(h, slope):
    """Consecutive Euclidean rows always form a basis of H = slope*J mod h."""
    prev, coeff = h, 0
    p, q = slope, 1
    while p*p > h:
        quotient, remainder = divmod(prev, p)
        prev, p = p, remainder
        coeff, q = q, coeff-quotient*q
    assert abs(prev*q-coeff*p) == h
    assert p > 0 and q*q <= h and (p-slope*q) % h == 0
    return p, q


def low_words(width, h, stats):
    base = (width-1)**2-width
    slopes = set()
    small = 0
    limit = isqrt(h)//4
    for b in range(1, h, 2):
        a = 1+4*solve_h(b, 2, (base-1)//8, 2*h)
        assert a < 8*h and (a*a+8*b*b-base) % (16*h) == 0
        inverse = pow(a, -1, h)
        slope = -(b+h//2)*inverse % h
        slopes.add(slope)
        p, q = direction(h, slope)
        g = gcd(p, q)
        if g > 1:
            assert (p//g-slope*(q//g)) % h
            stats["invalid divisions"] += 1
        if any(min(slope*j % h, -slope*j % h) <= limit
               for j in range(1, limit+1)):
            small += 1
        if h <= 16:
            head = ((base-a*a-8*b*b)//(16*h))*inverse
            for i in range(h):
                for j in range(h):
                    norm = (a+8*h*i)**2+8*(b+h*j)**2
                    assert ((norm-base) % (16*h*h) == 0) == ((i-head-slope*j) % h == 0)
                    stats["affine checks"] += 1
        stats["bases"] += 1
        yield a, b, inverse, p, q
    assert slopes == set(range(1, h, 2)) and small <= 4*limit*limit
    stats["small directions"] += small


def legacy(n, stats):
    """Reuse the signed section on this family without the old mod-nine test."""
    top, ymax = isqrt(n), isqrt((n-1)//8)
    step = 1 << ((2*ymax.bit_length()+2)//3)
    for residue in range(1, min(step, ymax)+1, 2):
        stats["prefixes"] += 1
        x0, slope = lift(n, residue, step)
        size = 1+(ymax-residue)//step
        for j, x in affine_box(x0, slope, 4*step*step, -top, top, size, stats):
            y = residue+step*j
            stats["box hits"] += 1
            if x*x+8*y*y == n:
                yield abs(x), y


def scan(width, h, multiplier, labels, bases, midpoint, stats):
    period = 8*h*h
    bound = isqrt(h)*width
    found = [[] for _ in labels]
    first = [0]*len(labels)
    positive = [0]*len(labels)
    for a, b, inverse, p, q in bases:
        form = 8*p*p+q*q
        head = (labels[0]-a*a-8*b*b)//(16*h)*inverse
        origin = 8*p*b-q*a-8*h*q*head
        increment = q*width//2*inverse*multiplier**2
        if midpoint:
            assert 8*increment % period == 0
        for c, target in enumerate(labels):
            r0 = origin+increment*((2*c+1)**2-1)
            start = 1-bound+(r0+bound-1) % period
            lines = range(start, 3*bound, period)
            if not midpoint:
                assert len(lines) <= 1
            stats["prefix slopes"] += 1
            stats["empty intervals"] += not lines
            stats["lines"] += len(lines)
            for r in lines:
                delta = form*target-r*r
                if delta < 0:
                    continue
                assert delta % 8 == 0
                stats["square tests"] += 1
                d = isqrt(delta//8)
                if 8*d*d != delta:
                    continue
                stats["square hits"] += 1
                for dot in (d, -d) if d else (0,):
                    x, rx = divmod(8*p*dot-q*r, form)
                    y, ry = divmod(q*dot+p*r, form)
                    if rx or ry or y <= 0 or (x-a) % (8*h) or (y-b) % h:
                        continue
                    assert x % 4 == 1 and x*x+8*y*y == target
                    assert (width-1)**2-target == width*multiplier**2*(2*c+1)**2
                    found[c].append((abs(x), y))
                    first[c] ^= r == start
                    positive[c] ^= dot >= 0
                    stats["points"] += 1
    for i, points in enumerate(found):
        bit = len(points) % 2
        stats["first-line errors"] += bit != first[i]
        stats["one-sign errors"] += bit != positive[i]
    return found


def checks():
    decoder = Decoder(128)
    algebra, old = Counter(), Counter()
    profiles = {True: Counter(), False: Counter()}
    for k in (3, 4, 5, 6, 7, 9):
        size = 2**k
        width = 2*size*size
        splits = {True: size, False: 2**((4*k+2)//3)}
        bases = {h: list(low_words(width, h, algebra)) for h in splits.values()}
        multipliers = [size//4+1] if k == 9 else [1, 7, size//4+1]
        for multiplier in multipliers:
            top = isqrt(((width-1)**2-1)//(width*multiplier**2))
            labels = [(width-1)**2-width*(multiplier*t)**2 for t in range(1, top+1, 2)]
            if not labels:
                continue
            truth = []
            for n in labels:
                points = {(x, y) for x, y in ideal_points(n) if y % 2}
                if k <= 5:
                    assert points == {(x, y) for x, y in theta(n) if y % 2}
                    assert sorted(points) == sorted(legacy(n, old))
                    old["labels"] += 1
                truth.append(points)
            word = decoder.encode(i for i, points in enumerate(truth) if len(points) % 2)
            algebra["labels"] += len(labels)
            algebra["batches"] += 1
            algebra["nonzero words"] += bool(word)
            for midpoint, h in splits.items():
                stats = profiles[midpoint]
                start = process_time()
                result = scan(width, h, multiplier, labels, bases[h], midpoint, stats)
                stats["scan CPU"] += process_time()-start
                assert all(sorted(got) == sorted(expected) for got, expected in zip(result, truth))
                assert word == decoder.encode(i for i, points in enumerate(result) if len(points) % 2)
    assert algebra["invalid divisions"] and profiles[True]["first-line errors"]
    assert all(stats["one-sign errors"] for stats in profiles.values())
    print("Shared algebra and labels", dict(algebra))
    print("Prior signed sections", dict(old))
    for midpoint, stats in profiles.items():
        print("Midpoint" if midpoint else "Balanced", dict(stats))


if __name__ == "__main__":
    checks()
