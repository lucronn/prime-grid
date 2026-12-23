"""Independent axis filters and small local colors on the fixed TF25 sampler."""

from collections import Counter
from itertools import combinations, product

from flint import fmpz

from prime_norm_half_images import norm_residue
from prime_norm_half_jump import first, positive, second
from prime_norm_half_occupied import packed_primes
from structure import primes_through
from theta_decode import Field


H = 332_192_840
DEPTH = 18
SMALL = primes_through(109)[1:]
PALETTE = primes_through(509)[1:]+[1511, 2579]


def image(p, n):
    squares = {x*x % p for x in range(p)}
    return {4*x % p for x in squares} & {(n-3*y) % p for y in squares}


def sieve(primes):
    length = 2**(DEPTH+1)
    flags = bytearray([1])*length
    witnesses = Counter()
    stats = Counter()
    for p in primes:
        if p == 2:
            continue
        if p > 109 and p % 12 != 5:
            continue
        inverse = pow(2, (DEPTH-H) % (p-1), p)
        if p <= 109:
            values = image(p, norm_residue(p))
            forbidden = set(range(p))-{(a-b)*inverse % p for a in values for b in values}
        else:
            forbidden = (inverse, p-inverse)
        stats["primes"] += 1
        for r in forbidden:
            if r >= length:
                continue
            hits = sum(flags[r::p])
            if hits:
                flags[r::p] = bytes(len(range(r, length, p)))
                witnesses[p] += hits
    assert flags[0]
    assert sum(flags)+sum(witnesses.values()) == length
    print("sieve", dict(stats), len(witnesses), sum(flags), "survivors")
    return flags


def surviving(flags, depth):
    scale = 2**(DEPTH-depth)
    return [j for j in range(1, 2**(depth+1)) if flags[j*scale]]


def color(p, n, offsets, cap):
    """Exact bounded coloring with a canonical order of first appearances."""
    vertices = sorted(image(p, n))
    forbidden = {d % p for d in offsets} | {-d % p for d in offsets}
    if 0 in forbidden:
        return None
    edges = {u: {v for v in vertices if (u-v) % p in forbidden} for u in vertices}
    colors = {}

    def search():
        if len(colors) == len(vertices):
            return True
        remaining = [u for u in vertices if u not in colors]
        blocked = {u: {colors[v] for v in edges[u] if v in colors} for u in remaining}
        u = max(remaining, key=lambda x: (len(blocked[x]), len(edges[x])))
        for c in range(min(cap, len(set(colors.values()))+1)):
            if c not in blocked[u]:
                colors[u] = c
                if search():
                    return True
                del colors[u]
        return False

    if not search():
        return None
    assert all(colors[a] != colors[b] for a, b in product(vertices, repeat=2)
               if (a-b) % p in forbidden)
    return colors


def single_colors(flags):
    for depth, expected in ((8, (2, 61)), (9, (3, 109)), (10, None)):
        indices = surviving(flags, depth)
        found = None
        for cap, p in product(range(2, 5), SMALL):
            unit = pow(2, H-depth, p)
            if color(p, norm_residue(p), [j*unit for j in indices], cap):
                found = cap, p
                break
        assert found == expected
        print("one prime", depth, found)
    assert not surviving(flags, 2)
    print("first lags 3 to 8", [surviving(flags, d)[0] for d in range(3, 9)])


def forks(steps, depth, primes):
    possible = [(1 << len(steps))-1-(1 << i) for i in range(len(steps))]
    for p in primes:
        inverse = pow(2, depth-H, p)
        local = [(x*inverse) % p for x in image(p, norm_residue(p))]
        buckets = [0]*p
        for i, step in enumerate(steps):
            buckets[step % p] |= 1 << i
        friends = [0]*p
        for x in local:
            choices = 0
            for y in local:
                choices |= buckets[(y-x) % p]
            for y in local:
                friends[(y-x) % p] |= choices
        for i, step in enumerate(steps):
            possible[i] &= friends[step % p]
    out = []
    for word in possible:
        indices = []
        while word:
            bottom = word & -word
            indices.append(bottom.bit_length()-1)
            word -= bottom
        out.append(indices)
    return out


def walks(indices, depth, primes, fast=True):
    info = Counter()
    steps = indices+[-j for j in indices]
    neighbors = forks(steps, depth, primes) if fast else None
    positions = {s: i for i, s in enumerate(steps)}
    local = []
    for p in primes:
        inverse = pow(2, depth-H, p)
        allowed = sum(1 << (x*inverse % p) for x in image(p, norm_residue(p)))
        local.append((allowed, p))

    def extend(path, ends):
        info[len(path)-1] += 1
        if len(path) > 8 or info.total() > 100_000:
            return path
        candidates = range(len(steps)) if not fast or len(path) == 1 else neighbors[positions[path[-2]-path[-1]]]
        for index in candidates:
            step = steps[index]
            pt = path[-1]+step
            if pt in path:
                if pt == 0 and len(path) % 2:
                    if len(path) == 3:
                        info["triangles"] += 1
                    else:
                        return path+(0,)
                continue
            nxt = []
            for end, (allowed, p) in zip(ends, local):
                left, right = step % p, (-step) % p
                end = ((end << left) | (end >> right)) & allowed
                if not end:
                    break
                nxt.append(end)
            else:
                stop = extend(path+(pt,), nxt)
                if stop:
                    return stop

    found = extend((0,), [v for v, shifts in local])
    return found, info


def rank_three(primes, flags):
    assert all(j in surviving(flags, 17) for j in (45, 43617, 43662))
    stats = Counter()
    for p in primes:
        if p == 2 or p > 16641 and p % 12 != 11:
            continue
        unit = pow(2, H-17, p)
        a, b = 45*unit % p, 43662*unit % p
        if p <= 16641:
            n = norm_residue(p)

            def good(x):
                return (pow(x, (p-1)//2, p) != p-1
                        and pow(3*(n-x), (p-1)//2, p) != p-1)

            if p == 3:
                assert a == b == 0 and image(3, n) == {1}
            else:
                assert any(good(x) and good(x+a) and good(x+b) for x in range(p))
            stats["literal primes"] += 1
            continue
        stats["inert"] += 1
        if a in (1, p-1) or b in (1, p-1) or (b-a) % p in (1, p-1):
            stats["overlap primes"] += 1
            for u, v in combinations((0, a, b), 2):
                if (v-u) % p in (1, p-1):
                    base = -u if (v-u) % p == 1 else -v
                    assert all(pow(y, (p-1)//2, p) != p-1
                               for x in (0, a, b) for y in (x+base, 1-x-base))
    print("triangle", dict(stats))


def assign(x, neighbors):
    adj = neighbors[x]
    if not adj or len(adj) > 2:
        return 0
    if len(adj) == 1:
        other, = adj
        return int(len(neighbors[other]) > 1 or x > other)
    a, b = adj
    return sorted((a, b, x)).index(x) if a in neighbors[b] else 0


def toy_palette(k):
    primes = (3, 5, 7)
    vertices = list(product(*(image(p, norm_residue(p)) for p in primes)))
    for depth in range(5, -1, -1):
        unit = 2**(2*k-depth)
        offsets = {tuple(j*unit % p for p in primes)
                   for j in range(-2**(depth+1)+1, 2**(depth+1)) if j}
        adj = {x: {y for y in vertices if tuple((a-b) % p for a, b, p in zip(x, y, primes))
                   in offsets} for x in vertices}
        if any(x in adj[x] for x in vertices):
            continue
        if any(d not in (a, b, c) for a in vertices for b in adj[a]
               for c in adj[b]-{a} for d in adj[c]):
            continue
        colors = {x: assign(x, adj) for x in vertices}
        assert all(colors[x] != colors[y] for x in vertices for y in adj[x])
        return depth, colors
    raise AssertionError("no toy palette")


def toys():
    stats = Counter()
    field = Field(22)
    for k in (8, 9, 10):
        depth, palette = toy_palette(k)
        size = 2**(2*k-5)
        period = size >> depth
        norms = positive(2**(2*k)-1)
        exact, bare, no_color, short, positive_only = (Counter() for _ in range(5))

        def key(x):
            return tuple(x % p for p in (3, 5, 7))

        for r in range(-2**(k-3), 2**(k-3)):
            left = first(r)
            x = key(4*(4*r+1)**2)
            for s in range(-2**(k-4), 2**(k-4)):
                right = second(s)
                if left >= size or right >= size:
                    continue
                y = key(2047-3*(16*s+3)**2)
                value = left+right
                bare[value % period] += 1
                if x in palette and y in palette:
                    no_color[value % period] += 1
                    if palette[x] == palette[y]:
                        exact[value % period] += 1
                        short[value % (period//2)] += 1
                        positive_only[value % period] += r >= 0 and s >= 0
        for label in range(2047, 2**(2*k), 3360):
            index = (label-31)//32
            count = norms[label]
            assert exact[index % period] == count
            stats["targets"] += 1
            stats["bare errors"] += (bare[index % period]-count) % 2
            stats["short errors"] += (short[index % (period//2)]-count) % 2
            stats["sign errors"] += (positive_only[index % period]-count) % 2
            wrong = (no_color[index % period]-count) % 2
            stats["color errors"] += wrong
            stats["prime errors"] += wrong and int(fmpz(label).is_prime())
        for origins in product(range(4), repeat=3):
            for gap in range(1, 5):
                got = expected = 0
                for row, origin in enumerate(origins):
                    for i in range(4 if row == 0 else 2):
                        label = 2047+3360*(origin+i*gap)
                        tag = (1 ^ (i << 1) ^ (field.power(i, 3) << 23)
                               if row == 0 else (i+2*(row-1)) << 23)
                        if exact[((label-31)//32) % period] % 2:
                            got ^= tag
                        if norms[label] % 2:
                            expected ^= tag
                assert got == expected
                stats["words"] += 1
        print("toy", k, depth, 1+max(palette.values()))
    print("controls", dict(stats))
    assert all(stats[key] for key in ("bare errors", "short errors", "color errors",
                                      "sign errors", "prime errors"))


if __name__ == "__main__":
    toys()
    primes = packed_primes(2**25)
    flags = sieve(primes)
    single_colors(flags)
    rank_three(primes, flags)
    small = surviving(flags, 12)
    assert walks(small, 12, SMALL) == walks(small, 12, SMALL, fast=False)
    rows = sum(len(image(p, norm_residue(p))) for p in PALETTE)
    for depth in (16, 17, 18):
        indices = surviving(flags, depth)
        path, stats = walks(indices, depth, PALETTE)
        assert not path and not stats[3] and bool(stats["triangles"]) == (depth > 16)
        assert stats[1] == 2*len(indices)
        print("colors", depth, len(indices), dict(stats), "table bytes", rows*((len(indices)+3)//4))
