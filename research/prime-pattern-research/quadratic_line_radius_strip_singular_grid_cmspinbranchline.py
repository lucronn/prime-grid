"""Direct odd-vertex recursion, fixed-norm jumps, and selected arithmetic progressions."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspindivstrip import chi, squarefree
from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinpanels import log_table
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors
from quadratic_line_radius_strip_singular_grid_cmspinwordlift import records


def turn(triple):
    d, e, z = triple
    return (d-e)**2 < 4*z*z


def offspring(triple):
    d, e, z = triple
    for s in (z, -z):
        pure = 0
        for a, b, w in ((d, 4*e+4*s-d, 2*s-d), (4*d-4*s-e, e, 2*s+e)):
            if a <= 0 or b <= 0:
                continue
            assert (a % 8, b % 8, w % 4) == (1, 7, 1)
            assert a*b+w*w == 4*(d*e+z*z)
            if b-a > 2*w:
                previous = a, (b-a-2*w)//4, (w+a)//2
            else:
                previous = (a-b+2*w)//4, b, (w-b)//2
            assert previous == (d, e, s)
            node = a, b, w
            pure += not turn(node)
            yield node
        assert pure == 1


def direct(k):
    bound = 8 << (2*k)
    for t in range(1, isqrt(bound)+1, 2):
        z = t if t % 4 == 1 else -t
        n = bound-z*z
        for d in divisors(n):
            if d % 8 == 1:
                yield d, n//d, z


def selected_weights(triple):
    d, e, _ = triple
    if d*e % 5 not in (2, 3):
        return 0, 0, 0
    common = gcd(d, e)
    weight = chi(d)
    return weight*prod(1-chi(p) for p, _ in factors(common)), weight*(common == 1), weight


def jump(node, t):
    if t == 0:
        yield node
        return
    d, e, z = node
    h = min(d, e)
    size = 1 << t
    bound = (d*e+z*z)*size**2
    for sign in (1, -1):
        first = 1-size
        first += ((1-sign*size*z)*h-first) % 4
        for b in range(first, size, 4):
            w = sign*size*z+b*h
            g = (bound-w*w)//h
            assert g > h and g*h+w*w == bound
            yield (h, g, w) if d == h else (g, h, w)


def count_jump(node, t, modulus, target):
    """Three integer weights in one signed address, without constructing its descendants."""
    d, e, z = node
    h, g = sorted((d, e))
    size = 1 << t
    bound = size**2*(d*e+z*z)
    answer = [0, 0, 0]
    for sign in (1, -1):
        center = sign*size*z
        residue = (target-center)*pow(h, -1, modulus) % modulus
        first = 1-size+(residue+size-1) % modulus
        if first >= size:
            continue
        for b in range(first, min(size, first+5*modulus), modulus):
            if (bound-(center+h*b)**2) % 5 not in (2, 3):
                continue
            length = 1+(size-1-b)//(5*modulus)
            answer[2] += chi(h)*length
            for q, mu in squarefree(h):
                pole = sign*size*g*pow(2*z, -1, q) % q
                offset = (pole-b)*pow(5*modulus, -1, q) % q
                count = (length+q-1-offset)//q
                answer[0] += count*mu*chi(h)*chi(q)
                answer[1] += count*mu*chi(h)
    return tuple(answer)


def addressed_indices(z, h, t, m, high, residue):
    """For t <= m, use floor(w0/2^t) and w0 mod h. The offset is odd."""
    assert 1 <= t <= m
    stride = 1 << (m+2-t)
    inverse = pow(pow(2, m+2, h), -1, h)
    image = pow(2, t, h)*z % h
    for sign in (1, -1):
        lower = (sign*z-h-high+stride-1)//stride
        upper = (sign*z+h-high-1)//stride
        i = lower+((sign*image-residue)*inverse-lower) % h
        if i <= upper:
            assert i+h > upper
            yield sign, i


def check_jumps(k, starts, nodes, stats):
    observed = {node for node in nodes if turn(node)}
    for level, node in starts:
        t = k-level
        destinations = list(jump(node, t))
        assert len(destinations) == 1 << t
        assert len({w % (4 << t) for _, _, w in destinations}) == 1 << t
        for item in destinations:
            assert not turn(item) and item not in observed
            observed.add(item)
        stats["pure endpoints"] += len(destinations)
        if not t:
            continue
        for m in sorted({max(t-2, 0), t, min(k+1, t+2)}):
            modulus = 4 << m
            target = pow(5, k+node[0], modulus)
            hits = [triple for triple in destinations if triple[2] % modulus == target]
            if m <= t:
                assert len(hits) == 1 << (t-m)
            else:
                assert len(hits) <= 1
            if m >= t:
                h = min(node[:2])
                rows = addressed_indices(node[2], h, t, m, target >> t, target % h)
                assert [target+modulus*i for _, i in rows] == [w for _, _, w in hits]
                stats["indexed"] += 1
            weights = [selected_weights(item) for item in hits]
            total = tuple(sum(row[i] for row in weights) for i in range(3))
            assert count_jump(node, t, modulus, target) == total
            stats["jump addresses"] += 1
            stats["jump selected"] += sum(row[2] != 0 for row in weights)
            stats["jump overlap"] += sum(row[2] != 0 and row[1] == 0 for row in weights)
    assert observed == nodes


def census(k, nodes, stats):
    assert nodes == set(direct(k))
    emissions = {row[:3]: row[3] for row in records(1 << k, Counter())}
    assert set(emissions) == nodes
    hist, missing, ordinary, unitary = Counter(), Counter(), Counter(), Counter()
    for triple in nodes:
        d, e, z = triple
        assert turn(triple) == (emissions[triple] in ("AB", "BA"))
        if turn(triple):
            assert (d+e)**2 < 4*(8 << (2*k))
            stats["turns"] += 1
            inherited = [min(child[:2]) for child in offspring(triple) if not turn(child)]
            assert sorted(inherited) == sorted((d, e))
            stats["wrong inherited norm"] += inherited != [min(d, e)]*2
        primitive, coprime, raw = selected_weights(triple)
        hist[z] += primitive
        missing[z] += primitive*(not turn(triple))
        ordinary[z] += raw
        unitary[z] += coprime
        stats["vertices"] += 1
    words = Counter()
    for signs in product((1, -1), repeat=k):
        u, z, v = spin(signs, False)
        words[z] += gcd(u, v) == 1
        stats["spin words"] += 1
    assert hist == words
    for z in hist:
        assert (hist[z]-unitary[z]) % 2 == 0
        stats["lost turn bits"] += (hist[z]-missing[z]) % 2
        stats["lost gcd bits"] += (hist[z]-ordinary[z]) % 2
    logs = log_table(k+1)
    for j in range(1, k+2):
        stride = 2 << j
        parents = 1 << (j-1)
        checked, truth = Counter(), Counter()
        for z in hist:
            index = logs[z % (8 << k)]
            parent = index % parents
            origin = pow(5, parent, 2*stride)
            checked[parent] += (1-2*((z-origin)//stride % 2))*hist[z]
            truth[parent] += (1-2*(index//parents % 2))*words[z]
        assert truth == checked
        stats["parents"] += parents


def turn_supply():
    assert 9*(11**2*16-2)**2 > 2*4096**2
    assert 25*9**2*2 < 16*16**2
    cases = 0
    for k in (16, 20, 24):
        side = 1 << (k//2)
        bound = 1 << (2*k-1)
        root = isqrt(bound)
        distinct = set()
        for x in range(11*side//16+1, 3*side//4, 2):
            for y in range(2, side//64+1, 2):
                if gcd(x, y) != 1:
                    continue
                d = x*x-2*y*y
                assert d % 8 == 1 and 25*d*d < 16*bound and 9*d*d > 4*bound
                r = (1 << (k-1))*x*pow(y, -1, d) % d
                first = root-(root-r) % d
                second = root-(root+r) % d
                hits = []
                for z in (first, second):
                    assert (bound-z*z) % d == 0
                    for step in (1, 2):
                        current = bound << (2*step)
                        limit = isqrt(current)
                        z = limit-(limit-2*z) % d
                        if z % 2:
                            hits.append((step, d, z))
                            assert (d+(current-z*z)//d)**2 < 4*current
                assert hits and hits[0] not in distinct
                distinct.add(hits[0])
        assert len(distinct) > (1 << (k-13))
        cases += len(distinct)
    print("Distinct turns forced in the top two layers", cases)


def sparse_controls():
    k, level = 166490646, 64
    t = k-level
    h = (1 << 61)-1
    ll = 4
    for _ in range(59):
        ll = (ll*ll-2) % h
    assert ll == 0
    root = 1 << 31
    lift_error = (root*root-2)//h
    lifted = root+h*((-lift_error*pow(2*root, -1, h)) % h)
    assert (lifted*lifted-2) % (h*h) == 0
    raw = pow(2, level+1, h)*root % h
    odd = raw if raw % 2 else raw-h
    z = odd if odd % 4 == 1 else -odd
    other, remainder = divmod((8 << (2*level))-z*z, h)
    assert remainder == 0 and other > h and not turn((other, h, z))
    stats = Counter()
    for width in (2753536, 1180672):
        power = pow(2, k-width-1, h*h)
        desired = pow(2, k+1, h*h)*lifted % (h*h)
        repeated = (desired-1-27*power)*pow(90*power, -1, h*h) % (h*h)
        for lag in (22, 21, 20):
            m = k-lag-3
            nearby = "shifted" if width == 1180672 else "miss"
            for shift, expected in ((0, "repeated"), (h, "single"), (1, nearby), (1 << 30, "miss")):
                start = repeated+shift
                assert start.bit_length() <= width-75
                multiplier = 27+90*start
                assert multiplier.bit_length() <= width-level
                w = (1+power*multiplier) % (h*h)
                assert (1+pow(2, k-width-1, 5)*multiplier) % 5 == 0
                n = (pow(2, 2*k+3, h*h)-w*w) % (h*h)
                hits = list(addressed_indices(z, h, t, m, 0, w % h))
                if expected == "miss":
                    assert not hits and n % h
                elif expected == "shifted":
                    i = -90*(1 << ((lag-width) % 61))
                    assert hits == [(1, i)] and i % 5 == 0 and n % h
                    shifted = (w+i*pow(2, m+2, h*h)) % (h*h)
                    assert (pow(2, 2*k+3, h*h)-shifted*shifted) % h == 0
                else:
                    assert len(hits) == 1 and hits[0][1] == 0 and n % h == 0
                    sign = hits[0][0]
                    size = pow(2, t, h*h)
                    b, remainder = divmod(w-sign*size*z, h)
                    assert remainder == 0
                    complement = (size*size*other-2*sign*size*z*b) % h
                    assert complement == n//h and (complement == 0) == (expected == "repeated")
                stats[expected] += 1
    print("Sparse levels skipped and controls", t, dict(stats))


if __name__ == "__main__":
    current = {(1, 7, 1)}
    sources = [(0, (1, 7, 1))]
    for lower, upper in ((1, 6), (7, 11)):
        total = Counter()
        for height in range(lower, upper+1):
            next_level = set()
            for previous in current:
                for child in offspring(previous):
                    assert child not in next_level
                    next_level.add(child)
                    if turn(previous) and not turn(child):
                        sources.append((height, child))
            current = next_level
            census(height, current, total)
            check_jumps(height, sources, current, total)
        print(lower, upper, dict(total))
    turn_supply()
    sparse_controls()
