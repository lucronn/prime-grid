"""Recompose exact shift-four keys over a smaller signed product graph."""

from collections import Counter, defaultdict
from math import gcd, isqrt, prod
from time import process_time

from gfn_group_seeds import POWER, RADIX, trial
from gfn_seed_join import frequent_pairs
from gfn_strided_mask import PRIMES


def greedy(axis, reverse, remark):
    values, rows = axis
    cutoff = isqrt(max(values))
    terms = [list(row) for row in rows]
    if reverse:
        for row in terms:
            index = -1 if remark and row[-1] > cutoff else 0
            row[index] = -row[index]
            row.sort()
    seeds = sorted({p for row in terms for p in row})
    nodes = []
    frequent_pairs(terms, lambda a, b: nodes.append((a, b)))
    return seeds, nodes, [tuple(row) for row in terms]


def divisors(factors):
    allowed = {1}
    for p in factors:
        allowed.update([x*abs(p) for x in allowed])
    return sorted(allowed-{1, abs(prod(factors))})


def recipes(value, factors, depth):
    """Only the last operand may be marked. Prefer two operands at any output."""
    parts = [a for a in divisors(factors) if a in depth]
    pairs = [(a, value//a) for a in parts
             if value//a in depth and (value < 0 or a*a <= value)]
    if value in depth:
        return [(a, b) for a, b in pairs if max(depth[a], depth[b]) < depth[value]]
    if pairs:
        return pairs
    return [(a, b, value//(a*b)) for a in parts for b in parts
            if a <= b and value % (a*b) == 0 and value//(a*b) in depth
            and (value < 0 or b <= value//(a*b))]


def alternatives(axis, graph):
    seeds, nodes, outputs = graph
    depth = dict.fromkeys(seeds, 0)
    factors = {p: (abs(p),) for p in seeds}
    for a, b in nodes:
        assert a*b not in depth and (a > 0 or b > 0)
        depth[a*b] = 1+max(depth[a], depth[b])
        factors[a*b] = factors[a]+factors[b]
    choices = {}
    for a, b in nodes:
        choices[a*b] = recipes(a*b, factors[a*b], depth)
        assert (a, b) in choices[a*b] or (b, a) in choices[a*b]
    for value, row, terms in zip(*axis, outputs, strict=True):
        target = prod(terms)
        assert value == abs(target) and target not in depth and target not in choices
        choices[target] = recipes(target, row, depth)
        assert choices[target]
    return depth, choices


def prune(depth, choices):
    consumers = defaultdict(set)
    for value, options in choices.items():
        for terms in options:
            for x in terms:
                consumers[x].add(value)
    # Fix the order once, before deleting any recipes.
    nodes = [x for x in depth if depth[x] > 0]
    nodes.sort(key=lambda x: (-depth[x], len(consumers[x]), x))
    for x in nodes:
        live = [v for v in consumers[x] if v in choices]
        if any(all(x in terms for terms in choices[v]) for v in live):
            continue
        del choices[x]
        for v in live:
            choices[v] = [terms for terms in choices[v] if x not in terms]


def plan(axis, reverse, *, remark=True):
    """Return signed seeds, level-sorted binary nodes and original-order outputs.

    Each node's key is the product of its two labels. A negative inverse
    label includes a factor of 16 in its denominator. Negate the actual
    right residue at the output, exactly as for the original axis.
    """
    graph = greedy(axis, reverse, remark)
    seeds, nodes, outputs = graph
    depth, choices = alternatives(axis, graph)
    prune(depth, choices)
    level = dict.fromkeys(seeds, 0)

    def choose(value):
        result = min(choices[value], key=lambda terms: max(level[x] for x in terms))
        assert prod(result) == value and sum(x < 0 for x in result) == int(value < 0)
        return result

    retained = [a*b for a, b in nodes if a*b in choices]
    revised = []
    for value in sorted(retained, key=depth.get):
        a, b = choose(value)
        level[value] = 1+max(level[a], level[b])
        revised.append((a, b))
    revised.sort(key=lambda pair: level[prod(pair)])
    return seeds, revised, [choose(prod(terms)) for terms in outputs]


def counts(graph):
    seeds, nodes, outputs = graph
    level = dict.fromkeys(seeds, 0)
    for a, b in nodes:
        level[a*b] = 1+max(level[a], level[b])
    levels = Counter(level.values())
    widths = [levels[i] for i in range(1, max(level.values())+1)]
    assert len(level) == len(seeds)+len(nodes) < 1024
    assert all(2 <= len(terms) <= 3 for terms in outputs)
    extra = sum(len(terms)-2 for terms in outputs)
    calls = len(nodes)+len(outputs)+extra
    warps = sum((n+31)//32 for n in [*widths, len(outputs), extra])
    return len(seeds), widths, extra, calls, warps


def inverse_seeds(q, forward, reverse):
    """Replay the scaled roots and private quotients with exact integers."""
    shared = sorted(set(forward)-{2})
    private = sorted({abs(p) for p in reverse}-set(forward))
    cache = {2: pow(2, -POWER, q)}
    charged = 0
    for start in range(0, len(shared), 32):
        group = shared[start:start+32]
        marked = group[0] > 478
        product = prod(group)
        modulus = 16*product if marked else product
        total = (pow(product, -1, 16) << 108) if marked else 0
        for p in group:
            digit = pow(q*(modulus//p), -1, p)
            total += digit*((2**112+p-1)//p)
        assert total < 33 << 112
        high = (total+(1 << 25)-1) >> 25
        seed = q*high % RADIX
        assert 0 < 1000*seed < 1002*q and seed*modulus % q == RADIX % q
        root = pow(seed*pow(RADIX, -1, q), POWER, q)
        for p in group:
            # Use the full complement to check the tree identity independently.
            cache[-p if marked else p] = root*pow(product//p, POWER, q) % q
    for p in private:
        t = -(RADIX//16)*pow(q, -1, p) % p
        seed, remainder = divmod(RADIX//16+q*t, p)
        assert remainder == 0 and seed**2 < q*RADIX
        assert seed*16*p % q == RADIX % q
        cache[-p] = pow(seed*pow(RADIX, -1, q), POWER, q)
    scale = pow(cache[2], 4, q)
    for label in reverse:
        if label not in cache:
            assert label < 0
            cache[label] = scale*cache[-label] % q
            charged += 1
        assert cache[label] == pow(-16*label if label < 0 else label, -POWER, q)
    assert len(private) == 50 and charged == 24
    return cache


def replay(left, right, first, second):
    mask = prod(PRIMES)
    positions = []
    for bits in (73, 79, 84):
        for k, step in ((1 << (bits-25), 1), ((1 << (bits-24))-1, -1)):
            while gcd(1+(k << 24), mask) > 1:
                k += step
            positions.append(k)
    # Force a composite unit just outside the mask for a separate arithmetic check.
    k = 1 << 48
    k += (pow(-(1 << 24), -1, 8209)-k) % 8209
    while gcd(1+(k << 24), mask) > 1:
        k += 8209
    assert (1+(k << 24)) % 8209 == 0
    positions.append(k)
    for k in positions:
        q = 1+(k << 24)
        forward = {p: pow(p, POWER, q) for p in first[0]}
        reverse = inverse_seeds(q, first[0], second[0])
        for axis, graph, cache, inverse in ((left, first, forward, False),
                                            (right, second, reverse, True)):
            for a, b in graph[1]:
                cache[a*b] = cache[a]*cache[b] % q
            for value, row in zip(axis[0], graph[2], strict=True):
                actual = prod(cache[x] for x in row) % q
                expected = pow(16*value, -POWER, q) if inverse else pow(value, POWER, q)
                assert actual == expected
    print("Replay k, keys", positions, len(positions)*(len(left[0])+len(right[0])))


def study():
    left, right = trial.axes()
    assert isqrt(max(right[0])) == 478
    original = [greedy(left, False, False), greedy(right, True, False)]
    pairs = []
    for axis, graph in zip((left, right), original, strict=True):
        _, choices = alternatives(axis, graph)
        pairs.append((graph[0], graph[1], [choices[prod(row)][0] for row in graph[2]]))
    control = plan(right, True, remark=False)
    start = process_time()
    first, second = plan(left, False), plan(right, True)
    print("Plan CPU seconds", process_time()-start)
    assert counts(first) == (255, [274, 149, 27], 35, 2885, 92)
    assert counts(second) == (322, [242, 148, 29], 87, 2906, 92)
    assert counts(control) == (385, [266, 165, 84, 25, 3], 212, 3155, 102)
    for name, graphs, check in (
            ("Original", original, (6386, 206)),
            ("Output splits", pairs, (6236, 201)),
            ("Pruned, old marks", (first, control), (6040, 194)),
            ("Pruned, new marks", (first, second), (5791, 184))):
        a, b = map(counts, graphs)
        assert (a[-2]+b[-2], a[-1]+b[-1]) == check
        print(name, a, b, check)
    assert sum(p < -478 for p in second[0]) == 215
    assert sum(p < 0 and -p in second[0] for p in second[0]) == 17
    replay(left, right, first, second)
    revised = 13905-6386+5791-80+24
    assert revised == 13254
    print("Calls, saving %, ratio, fixed-depth sensitivity",
          revised, 100*(1-revised/13905), 13905/revised, 1894.998723792*(1-revised/13905))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable product and replay checks")
    study()
