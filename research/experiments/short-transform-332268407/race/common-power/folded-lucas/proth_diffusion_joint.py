"""All degrees in the leading two families, folded by the remaining edge count."""

from functools import cache
from itertools import combinations, product
from math import comb
from time import process_time

from proth_diffusion_cyclic import reduce_power

DEPTH = 332_192_807 - 6
LOW = (3, 6, 8, 11, 12, 15, 17, 20)


def merge(table, key, bits):
    if not bits:
        return
    combined = table.get(key, 0) ^ bits
    if combined:
        table[key] = combined
    else:
        del table[key]


def initial(target):
    """Key (carry, subset). Bit r requests the coefficient of r future edges."""
    order = target >> 4
    width = order.bit_length()
    edge_bound = comb(width, 2)
    states = {}
    for j in range(width + 1):
        mask = 1 << j if j else 0
        for offset in LOW:
            if (offset + j - target) % 8:
                continue
            for r in range(((target-offset-j) >> 3) & 1, edge_bound+1, 2):
                carry = (offset + j + 8*r) >> 4
                if carry + (1 << j) - 1 <= order:
                    merge(states, (carry, mask), 1 << r)
    return states


def advance(states, target, stats):
    """Section a sum of Y^carry P_r(Y) times products of distinct e_j(Y)."""
    width = target.bit_length()
    new_bound = comb(width - 1, 2)
    edge_mask = (1 << (new_bound+1)) - 1
    work = {}
    for (carry, mask), requests in states.items():
        base = carry + mask - mask.bit_count()
        for degree in range(min(width, requests.bit_length())):
            if base + degree + 2*((1 << degree) - 1) > target:
                break
            rest = (requests >> degree) & edge_mask
            merge(work, (carry + degree, mask, degree, 0), rest)
    stats["peak_work"] = max(stats["peak_work"], len(work))
    # f_i = e_i(Y^2). Use f_i^2=f_i+Y^2 f_{i-1}^2 in descending order.
    for i in range(width, 0, -1):
        new = {}
        for (shift, mask, degree, pending), requests in work.items():
            old = (mask >> i) & 1
            cleared = mask ^ (old << i)
            extra = int(i == degree)
            remaining = degree if degree < i else 0
            for drop in range(old+1):
                count = pending + extra + old - drop
                for keep, push in reduce_power(count):
                    lower = drop + 2*push
                    new_mask = cleared | (keep << i)
                    key = shift + lower, new_mask, remaining, lower
                    merge(new, key, requests)
        work = new
        stats["peak_work"] = max(stats["peak_work"], len(work))
    result = {}
    for (shift, mask, _, _), requests in work.items():
        if (shift ^ target) & 1:
            continue
        if (shift >> 1) + mask - mask.bit_count() <= target >> 1:
            merge(result, (shift >> 1, mask), requests)
    return result


def coefficient(target, stats=None):
    """Extract an arbitrary coefficient including every edge and mark choice."""
    if stats is None:
        stats = {}
    states = initial(target)
    target >>= 4
    stats.update(peak_work=0, masks=0, packed=0, individual=0, envelope=0)
    step = 0
    while target and states:
        width = target.bit_length()
        stats["masks"] += len({mask for _, mask in states})
        stats["packed"] += len(states)
        stats["individual"] += sum(b.bit_count() for b in states.values())
        stats["envelope"] += sum(comb(width, j) for j in range(min(step+1, width)+1))
        states = advance(states, target, stats)
        target >>= 1
        step += 1
    return states.get((0, 0), 0) & 1


def direct(size):
    """Literal binary multiplication of the fixed product modulo x^size."""
    bits = 1 << 3
    mask = (1 << size)-1
    for i in range(1, size.bit_length()):
        bits = (bits ^ (bits << (1 + (1 << i)))) & mask
        for j in range(4, i):
            weight = 8 + (1 << i) + (1 << j)
            bits = (bits ^ (bits << weight)) & mask
    return bits


def construction(k):
    """Small constants specifying the family of monomials at the cut."""
    a = (k*k+1).bit_length()
    free = k-a
    weight = free//2
    total = 2*k*(k+1) + weight
    adjustment = (4*k + 7 + 8*total - 64*(k+2) + 15)//16
    top = 64*(k+2) + 16*adjustment - 8*(total-adjustment.bit_count()) - 3
    assert 0 <= adjustment < 1 << a and a < k
    assert 4*k+4 <= top <= 4*k+19+8*a
    return a, weight, adjustment, top


def witness(k, positions):
    a, weight, adjustment, top = construction(k)
    assert len(positions) == weight and all(a <= i < k for i in positions)
    marks = [0]*(k+1)
    for i in positions:
        marks[i] = 1
    degrees = [4*(k-i) - ((adjustment >> i) & 1) + 2*marks[i+1] - marks[i]
               for i in range(k)]
    assert top > degrees[0] and degrees[-1] > 0
    assert all(x > y for x, y in zip(degrees, degrees[1:]))
    cost = 3+top+sum(d*(8+(16 << i)) for i, d in enumerate(degrees))
    assert cost == 8 << (k+4)
    return top, *degrees


def family():
    for k in (12, 16, 20, 24):
        a, weight, _, top = construction(k)
        seen = {witness(k, positions) for positions in combinations(range(a, k), weight)}
        assert len(seen) == comb(k-a, weight)
        print("Cut, largest index and distinct minimum terms", k, top, len(seen))
    k = 66_438_518
    a, weight, adjustment, top = construction(k)
    assert top+1 <= DEPTH-(k+4)
    free = k-a
    lower = free-(free+1).bit_length()
    print("Target cut, prefix, weight, correction, top index", k, a, weight, adjustment, top)
    print("Strict log2 lower bound from the largest binomial", lower)


def checks():
    small = direct(1024)
    for n in range(1024):
        assert coefficient(n) == (small >> n) & 1
    print("All coefficients checked", 1024, "ones", small.bit_count())
    for b in range(8, 16):
        stats = {}
        start = process_time()
        target = 1 << b
        observed = coefficient(target, stats)
        elapsed = process_time() - start
        reference = direct(target+1)
        assert observed == reference >> target
        print("Depth, bit, stats, CPU seconds", b, observed, stats, round(elapsed, 5), flush=True)


def prime_controls():
    from flint import fmpz
    from proth_diffusion_ghost import expand, weighted
    from proth_diffusion_slope import known_point
    from proth_eta_paths import substitute

    lost = positives = false_hits = tested = 0
    for m in range(11, 22, 2):
        depth = m-6
        raw = direct(128 << depth)
        part = sum(((raw >> (u << depth)) & 1) << u for u in range(1, 128))
        result = substitute(part, 128)
        for h in range(5, 128, 6):
            n = 1 + (h << m)
            prime = pow(3, (n-1)//2, n) == n-1
            assert prime == bool(fmpz(n).is_prime())
            vote = (result >> h) & 1
            positives += prime
            lost += prime and not vote
            false_hits += vote and not prime
            tested += 1
        if m in (11, 13):
            bits = [coefficient(u << depth) for u in (5, 21, 29)]
            assert sum(bits) % 2 == (result >> 29) & 1
            print("Exponent and unrestricted leading bits at 29", m, bits)
    assert known_point(11, 29) == (-127, 208)
    assert 1+(29 << 13) == 353*673
    size = (29 << 8) + 1
    series, factors = expand(size)
    full = weighted(series, size)
    assert [(full >> (u << 8)) & 1 for u in (5, 21, 29)] == [0, 0, 1]
    print("Full factors at the missed prime", factors)
    print("Controls, primes, missed and false positives", tested, positives, lost, false_hits)


def gram_matrix(costs, unit, size):
    """Sum e_j(Y)^2 (t_i t_l)^j over j>0 as one binary product per entry."""
    rows = []
    mask = (1 << (2*size)) - 1
    for left in costs:
        row = []
        for right in costs:
            entry = 1
            stride = 2*unit
            while stride < 2*size:
                entry ^= (entry << (stride+left+right)) & mask
                stride <<= 1
            row.append(entry ^ 1)
        rows.append(row)
    return rows


def tagged_determinant(rows, size):
    """Small direct determinant over F2[x,a,b]. Keys mark the powers of a,b."""
    from proth_diffusion_cartier import multiply

    states = {(0, 0, 0): 1}
    for i, row in enumerate(rows):
        new = {}
        for (chosen, a, b), poly in states.items():
            for j, value in enumerate(row):
                if (chosen >> j) & 1:
                    continue
                next_mask = chosen | (1 << j)
                weighted = multiply(poly, value, size)
                merge(new, (next_mask, a+2, b), weighted)
                if i == j:
                    merge(new, (next_mask, a, b), poly)
                else:
                    merge(new, (next_mask, a, b+1), weighted)
        states = new
    return {(a, b): value for (_, a, b), value in states.items()}


def explicit_layers(costs, unit, length):
    """Assign each row independently, including zeros and repetitions."""
    from proth_diffusion_cartier import monomials, multiply

    columns = [0] * length.bit_length()
    for n in range(length):
        columns[n.bit_count()] |= 1 << n

    @cache
    def layer(labels):
        unpaired = pairs = 0
        value = 1
        for j in range(1, len(columns)):
            count = labels.count(j)
            unpaired += count % 2
            pairs += count // 2
            for _ in range(count):
                value = multiply(value, columns[j], length)
        expanded = sum(1 << (2*unit*n) for n in monomials(value))
        return (2*unpaired, 2*pairs), expanded

    mask = (1 << (2*unit*length)) - 1
    result = {}
    for counts in product(range(len(columns)), repeat=len(costs)):
        labels = tuple(sorted(counts))
        key, value = layer(labels)
        shift = sum(c*j for c, j in zip(costs, counts))
        merge(result, key, (value << (2*shift)) & mask)
    return result


def determinant_checks():
    length = 128
    for k in (1, 2, 3, 4):
        unit = 16 << k
        size = unit*length
        costs = [1] + [8 + (16 << i) for i in range(k)]
        rows = gram_matrix(costs, unit, size)
        result = tagged_determinant(rows, 2*size)
        expected = explicit_layers(costs, unit, length)
        assert result == expected
        top = result[2*len(costs), 0]
        assert top
        print("Cut, precision, layers, top ones", k, size, len(result), top.bit_count())


if __name__ == "__main__":
    started = process_time()
    family()
    checks()
    prime_controls()
    determinant_checks()
    print("CPU seconds", round(process_time()-started, 4))
