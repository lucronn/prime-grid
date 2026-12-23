"""Independent graph tests and an unbounded regular-degree slice in characteristic two."""

from functools import cache
from itertools import combinations, product
from time import process_time


@cache
def graph(counts):
    """Parity for a fixed list of vertex degrees, ignoring isolated vertices."""
    if not any(counts):
        return 1
    degree = max(i for i, count in enumerate(counts, 1) if count)
    rest = list(counts)
    rest[degree-1] -= 1
    choices = [[i for i in range(count+1) if i & ~count == 0] for count in rest]
    parity = 0
    for neighbors in product(*choices):
        if sum(neighbors) != degree:
            continue
        child = [count-used for count, used in zip(rest, neighbors)]
        for i in range(1, len(rest)):
            child[i-1] += neighbors[i]
        parity ^= graph(tuple(child))
    return parity


@cache
def moves(counts, carry, bit):
    """For bit = -1 retain the actual low degree and defer the target check."""
    cap = len(counts)
    edges = []
    for degree in range(cap+1):
        updated = list(counts)
        if degree:
            updated[degree-1] = (updated[degree-1] + 1) % 4
        for single in range(1 + int(degree < cap)):
            occupied = degree + single
            intercept = 4*degree + single
            if bit == -1:
                edges.append(((tuple(updated), 0), occupied, intercept))
            elif (occupied + carry) % 2 == bit:
                edges.append(((tuple(updated), (occupied+carry)//2), occupied, intercept))
    return edges


def split(depth, u, cap, cut):
    """Keep a bitset in the small intercept and scan the high binary sum."""
    assert cap in (2, 3) and 4 <= cut <= depth
    width = depth + u.bit_length()
    base = 1 << 3
    for i in range(1, 4):
        base ^= base << ((1 << i) + 1)
    states = {((0,)*cap, 0): base}
    for i in range(4, cut):
        updated = {}
        for (counts, carry), poly in states.items():
            for key, occupied, cost in moves(counts, carry, -1):
                updated[key] = updated.get(key, 0) ^ (poly << ((occupied << i) + cost))
        states = updated

    bound = (3 + cap*((1 << cut)-2) + 4*cap*(width-1)) >> cut
    pieces = []
    scaled = u << (depth-cut)
    for multiple in range(1, min(bound, scaled)+1):
        high = scaled - multiple
        current = states
        for i in range(width-cut):
            bit = (high >> i) & 1
            updated = {}
            for (counts, carry), poly in current.items():
                for key, _, cost in moves(counts, carry, bit):
                    updated[key] = updated.get(key, 0) ^ (poly << cost)
            current = updated
        parity = 0
        for (counts, carry), poly in current.items():
            if carry == 0 and graph(counts):
                parity ^= (poly >> (multiple << cut)) & 1
        pieces.append(parity)
    return pieces


def direct_graphs(depth, u, cap):
    """Enumerate labelled edge sets. Sum permissible singletons by bit shifts."""
    target = u << depth
    width = (target-1).bit_length()
    edges = list(combinations(range(4, width), 2))
    answer = 0
    for subset in range(1 << len(edges)):
        degrees = [0]*width
        for k, (i, j) in enumerate(edges):
            if (subset >> k) & 1:
                degrees[i] += 1
                degrees[j] += 1
        if max(degrees) > cap:
            continue
        cost = 3 + sum(((1 << i)+4)*d for i, d in enumerate(degrees))
        if cost > target:
            continue
        poly = 1
        for i in range(1, width):
            if degrees[i] < cap:
                poly ^= poly << ((1 << i)+1)
        answer ^= (poly >> (target-cost)) & 1
    return answer


def check_split():
    for cap in (2, 3):
        checks = 0
        for depth in range(5, 10):
            for u in range(1, min(6, 1 << (10-depth))):
                assert direct_graphs(depth, u, cap) == sum(split(depth, u, cap, 4)) % 2
                checks += 1
        results = []
        for u in (5, 21, 29):
            parts = [split(87, u, cap, cut) for cut in (9, 10, 11)]
            votes = {sum(piece) % 2 for piece in parts}
            assert len(votes) == 1
            results.append(votes.pop())
            print("Cap, u, split at ten", cap, u, parts[1])
        print("Graph checks, cap, prime control bits", checks, cap, results)


def reverse_bit(bit, carry_out):
    """Return incoming carry and counts of common and occupied bits."""
    if carry_out != bit:
        yield carry_out, 0, 1
    yield bit, carry_out, carry_out


def high_bits():
    """Pack u=1,…,29 as bits 0,…,28. Read the five high bits of u-1 backwards."""
    masks = {}
    for u in range(1, 30):
        states = {(0, 0, 0)}
        for i in reversed(range(5)):
            updated = set()
            for carry, common, occupied in states:
                for incoming, dh, dz in reverse_bit(((u-1) >> i) & 1, carry):
                    updated.symmetric_difference_update([(incoming, common+dh, occupied+dz)])
            states = updated
        for state in states:
            masks[state] = masks.get(state, 0) | (1 << (u-1))
    return masks


@cache
def digits(position, k, mode):
    """Read l, s+2 and the two exclusive counts. Require bit k of l-1."""
    options = []
    for support in (0, 1):
        child = mode
        if position > k and support:
            child = "nonzero"
        if position == k:
            if not support and mode == "empty":
                continue
            child = "need one" if support else "only zeros"
        if position < k and support:
            if mode == "only zeros":
                continue
            child = "nonzero"
        if position == 0 and child == "need one":
            continue
        for singles in ((1,) if position == 0 else (0, 1)):
            for left, right in ((0, 0), (1, 0), (0, 1)):
                options.append((support, singles, left, right, child))
    return options


def regular_branch(width, start, k, lower, upper, length):
    """Scan prefixes of the arithmetic constraints, packing weights in 29-bit blocks."""
    states = start
    absorbed = width + 8
    peak = len(states)
    for p in reversed(range(width)):
        unit = 1 << p
        rest = max(p-1, 0)  # Yet unprocessed complemented support bits, including this one.
        length_bit = (length >> p) & 1
        length_tail = length % unit
        offset = k + 6 + length_tail
        lower_bit = (lower >> p) & 1
        upper_bit = (upper >> p) & 1
        updated = {}
        for (first, second, low, high, carry, common, occupied, mode), mask in states.items():
            if p < 2 and carry:
                continue
            for support, singles, left, right, child in digits(p, k, mode):
                # l + right - length must end at the outside occupancy.
                d1 = 2*first + support + right - length_bit
                minimum = d1*unit - length_tail
                if minimum > occupied+rest or minimum+2*(unit-1) < occupied:
                    continue

                # left + s+2 - length is corrected by a small population count.
                d2 = 2*second + singles + left - length_bit
                weight = singles + (support if p < 2 else 0)
                floor = occupied+offset-d2*unit-2*(unit-1)-p-min(2, p)
                ceiling = occupied+offset+rest-d2*unit
                if ceiling < 0 or floor > width+2:
                    continue
                payload = mask << (29*weight)
                if ceiling <= width+2:
                    payload &= (1 << (29*(ceiling+1))) - 1
                if floor > 0:
                    payload &= -1 << (29*floor)
                if not payload:
                    continue

                # The common count inside the long run must lie in [lower, upper].
                dl = 2*low + support - left - lower_bit
                du = 2*high + support - left - upper_bit
                left_margin = dl*unit - lower % unit
                right_margin = du*unit - upper % unit
                if left_margin+unit-1 < common or right_margin-unit+1 > common+rest:
                    continue
                if left_margin-unit+1 >= common+rest:
                    dl = absorbed
                if right_margin+unit-1 <= common:
                    du = -absorbed

                transitions = reverse_bit(1-support, carry) if p >= 2 else ((0, 0, 0),)
                for incoming, dh, dz in transitions:
                    key = d1, d2, dl, du, incoming, common+dh, occupied+dz, child
                    updated[key] = updated.get(key, 0) ^ payload
        states = {key: mask for key, mask in updated.items() if mask}
        peak = max(peak, len(states))

    result = 0
    for (_, d2, _, _, _, _, z, _), mask in states.items():
        required = z+k+6-d2
        assert mask.bit_length() <= 29*(required+1)
        result ^= mask >> (29*required)
    return result, peak


def regular(depth, k):
    """Parity of all supports of common pair degree 2^k, plus all singletons."""
    width = (depth+6).bit_length()
    run = depth-(k+4)-(width-2)
    assert k < width <= k+2 and run > 0
    high = high_bits()
    pieces = []
    peak = 0
    for cin, cout, low, upper, length in ((0, 0, 0, 0, run), (1, 1, run, run, run),
                                          (1, 0, 0, run-1, run-1)):
        start = {(0, 0, 0, 0, cin, h, z, "empty"): mask
                 for (carry, h, z), mask in high.items() if carry == cout}
        branch, size = regular_branch(width, start, k, low, upper, length)
        pieces.append(branch)
        peak = max(peak, size)
    return pieces[0] ^ pieces[1] ^ pieces[2], pieces, peak


def direct_regular(depth, k):
    """Independent full target-bit scan for each fixed pair of set sizes."""
    degree = 1 << k
    shift = k+4
    stride = depth+6

    @cache
    def assignments(target):
        even, carry = 1, 0
        while target:
            if target & 1:
                even = carry ^ (even << 1) ^ (even << stride)
                carry <<= stride+1
            else:
                carry = (even << (stride+1)) ^ (carry << 1) ^ (carry << stride)
            target >>= 1
        return even

    answer = 0
    for u in range(1, 30):
        for support in range(degree+1, depth+6-shift):
            if not (support-1) & degree:
                continue
            for singles in range(1, depth+5, 2):
                target = (u << depth)-3-singles-4*degree*support
                if target < 0:
                    continue
                forced = (target % (1 << shift)).bit_count()
                if forced > singles:
                    continue
                index = stride*support + singles-forced
                answer ^= ((assignments(target >> shift) >> index) & 1) << (u-1)
    return answer


def check_regular():
    for size in range(1, 13):
        for degree in range(1, size+1):
            assert graph((0,)*(degree-1)+(size,)) == int(degree & ~(size-1) == 0)
    cases = ((18, 3), (24, 4), (27, 4), (31, 4), (34, 4), (47, 4),
             (48, 5), (51, 5), (52, 5))
    for depth, k in cases:
        assert regular(depth, k)[0] == direct_regular(depth, k)
    print("Regular mask comparisons", len(cases)*29)
    for depth, k in ((87, 5), (87, 6), (332_192_801, 27), (332_192_801, 28)):
        start = process_time()
        mask, parts, peak = regular(depth, k)
        bits = [(mask >> (u-1)) & 1 for u in (5, 21, 29)]
        print("Depth, degree, branches, mask", depth, 1 << k, parts, mask)
        print("Control bits, parity, peak states, CPU", bits, sum(bits)%2,
              peak, round(process_time()-start, 4))
        if depth == 87:
            assert mask == direct_regular(depth, k)


if __name__ == "__main__":
    started = process_time()
    check_split()
    check_regular()
    print("CPU seconds", round(process_time()-started, 4))
