"""Direct checks of the signed shell minor after folding two free signs."""

from collections import Counter, defaultdict
from math import gcd

from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step


def certificates():
    # With k = 1 mod 6, an eligible prime is 5 mod 12.
    primes = []
    for k in range((1 << 21)+5, 1 << 22, 6):
        p = (k << 24)+1
        if pow(3, (p-1)//2, p) == p-1:
            primes.append(p)
            if len(primes) == 512:
                break
    assert len(set(primes)) == 512
    assert all(1 << 45 < p < 1 << 46 and p % 8 == 1 for p in primes)
    for count, gap in ((40, 5000), (512, 70000)):
        assert 182*count+150 <= (3*gap-128)//2
    print("Proth certificates, first and last", len(primes), primes[0], primes[-1])


def project(point, p):
    first = next(x for x in point if x % p)
    scale = pow(first, -1, p)
    return tuple(x*scale % p for x in point)


def backward(word, length):
    # Pull back the axis through the fixed final plus and all suffix signs.
    u, v, x = 0, 0, 1
    signs = [1]+[1-2*((word >> j) & 1) for j in range(length)]
    for sign in signs:
        u, v, x = sign*(4*u-x-v), 8*sign*u, 2*(x+4*u-3*v)
    return u, v, x


def nodes(length):
    points = [START]
    for _ in range(length):
        points = [step(node, d) for node in points for d in (1, -1)]
    return points


def reverse_pairs(length, stats):
    width = 1 << (length//2)
    heads = nodes(length//2)
    tails = [backward(s, length//2) for s in range(width)]
    full = [step(node, 1) for node in nodes(length)]
    log_table = {pow(5, i, 128): i for i in range(32)}
    logs = [log_table[x % 128] for _, _, x in full]
    content = [gcd(u, v) for u, v, _ in full]
    for p in (17, 7):
        front = [project(node, p) for node in heads]
        back = [project(node, p) for node in tails]
        for w, c in enumerate(content):
            i, j = divmod(w, width)
            assert (front[i] == back[j]) == (c % p == 0)
        stats["axis checks"] += len(full)

    for mask in (3, 3*width, width+1):
        cells = defaultdict(list)
        for w, y in enumerate(logs):
            if content[w] != 1:
                continue
            i, j = divmod(w, width)
            anchor = i*width
            frozen = (y % 8, w & mask, i % 4, logs[anchor] % 8,
                      logs[anchor ^ (mask & -width)] % 8)
            left, right = front[i], back[j]
            assert left != right
            for other in cells[frozen, right, left]:
                stats["reversed pairs"] += 1
                first = i*width+other % width
                second = other//width*width+j
                assert content[first] % 7 == content[second] % 7 == 0
                assert logs[first] % 8 == logs[second] % 8 == y % 8
                stats["off axis if unfiltered"] += 2
                extra = [point for point in (w, other) if (logs[point ^ mask]-y) % 8 == 0]
                if extra:
                    stats["extra hits without response"] += sum(
                        content[point ^ mask] == 1 for point in extra
                    )
                    continue
                single = mask & -mask
                for point in (w, other, first, second):
                    retained = [logs[b]//8 for b in (point, point ^ single,
                                point ^ single ^ mask, point ^ mask)
                                if content[b] == 1 and logs[b] % 8 == y % 8]
                    expected = [logs[point]//8] if point in (w, other) else []
                    assert retained == expected
                    stats["folded entries"] += 1
                stats["minor type "+str((mask >= width)+(mask >= 2*width))] += 1
            cells[frozen, left, right].append(w)


def shared_checks():
    # Compare conditional collision frequencies with two synchronized copies.
    seed = project(START, 7)
    states = [seed]
    transitions = {}
    for state in states:
        choices = tuple(project(step(state, d), 7) for d in (1, -1))
        transitions[state] = choices
        for other in choices:
            if other not in states:
                states.append(other)
    assert len(states) == 28
    pairs = [{(seed, seed): 1}]
    checks = wrong = 0
    for length in range(1, 8):
        updated = []
        for counts in pairs:
            shared, independent = defaultdict(int), defaultdict(int)
            for (a, b), value in counts.items():
                for x, y in zip(transitions[a], transitions[b]):
                    shared[x, y] += 2*value
                for x in transitions[a]:
                    for y in transitions[b]:
                        independent[x, y] += value
            updated.extend((shared, independent))
        pairs = updated
        endpoints = [project(point, 7) for point in nodes(length)]
        control = sum(n*n for n in Counter(endpoints).values())
        for free, counts in enumerate(pairs):
            cells = Counter((i & ~free, x) for i, x in enumerate(endpoints))
            direct = sum(n*n for n in cells.values()) << (length-free.bit_count())
            assert direct == sum(value for (a, b), value in counts.items() if a == b)
            wrong += direct != control
            checks += 1
    print("Shared-sign comparisons and all-independent errors", checks, wrong)
    assert (166490646-128)//4-7 >= 8*5200000
    assert 207*1000+2000000 < 3*858**2 and 7*10000 < 360*14**2
    assert 998**2*360 < 359*1000**2
    assert 5200000*10 > 10317*720*7


if __name__ == "__main__":
    certificates()
    for lengths in ((8, 10), (12, 14)):
        sample = Counter()
        for size in lengths:
            reverse_pairs(size, sample)
        print(lengths, dict(sample))
    shared_checks()
