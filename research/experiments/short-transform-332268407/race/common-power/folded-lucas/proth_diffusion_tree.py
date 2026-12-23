"""Match the radix-two and radix-four sums of bounded inverse-theta digits."""

from time import process_time

from flint import ctx, fmpz

from proth_diffusion_cartier import monomials
from proth_eta import EXPONENT


def transitions(tagged):
    """States carry the two sums, the next-odd requirement and the first set bit."""
    states = [(0, 0, False, False)]
    edges = []
    for source, (four, two, need_odd, started) in enumerate(states):
        for digit in (0, 1, 3, 4, 5):
            if need_odd and digit % 2 == 0:
                continue
            x = digit + four
            y = digit + two
            signal = y % 2
            if not started and signal:
                signal = 2  # Replace the first one by zero at odd positions only.
            dest = (x//4, y//2, digit >= 4, started or bool(y % 2))
            if dest not in states:
                states.append(dest)
            increment = int(tagged and digit == 4)
            edges.append((source, signal, x % 4, states.index(dest), increment))
    even = [edge for edge in edges if edge[1] != 2]
    odd = [(s, x % 2, out, t, inc) for s, x, out, t, inc in edges]
    terminal = states.index((0, 0, False, True))
    return len(states), (even, odd), terminal


def coordinates(value, basis, pivots):
    """Express a binary vector in a growing basis of the original independent rows."""
    code = 0
    rest = value
    while rest:
        high = rest.bit_length()-1
        if high not in pivots:
            new = 1 << len(basis)
            pivots[high] = rest, new ^ code
            basis.append(value)
            return new
        pivot, row = pivots[high]
        rest ^= pivot
        code ^= row
    return code


def apply(code, rows):
    total = 0
    for i in monomials(code):
        total ^= rows[i]
    return total


def parent(high, low, edges, size, states, tags):
    """Consume two child matrices, taking the higher position first."""
    low_cols = tuple(tuple(row[j] for row in low) for j in (0, 1))
    stride = (tags+1)*size
    kernels = []
    for row in high:
        products = [apply(row[o//2], low_cols[o % 2]) for o in range(4)]
        outputs = [[0, 0] for _ in range(size)]
        for source, signal, out, dest, inc in edges:
            for node in monomials(products[out]):
                outputs[dest][signal] ^= 1 << (stride*(node*size+source)+inc)
        kernels.extend(outputs)

    # Each field stores one coefficient per tag and one extra bit to absorb overflow.
    nodes = max(max(x.bit_length(), y.bit_length()) for x, y in low)
    width = size*size*nodes
    overflow = (((1 << (width*(tags+1)))-1)//((1 << (tags+1))-1)) << tags
    basis, pivots, matrix = [], {}, []
    for state in states:
        zero = one = 0
        for index in monomials(state):
            key, shift = divmod(index, stride)
            left, right = kernels[key]
            zero ^= left << shift
            one ^= right << shift
        matrix.append((coordinates(zero & ~overflow, basis, pivots),
                       coordinates(one & ~overflow, basis, pivots)))
    return tuple(matrix), tuple(basis)


def finish(states, goal, size, tags):
    """Identify the end state of this level with the start state of its children."""
    result, pivots, codes = [], {}, []
    for state in states:
        output = 0
        for i in monomials(state):
            position, degree = divmod(i, tags+1)
            position, end = divmod(position, size)
            node, start = divmod(position, size)
            term = (goal[node] >> (end*tags)) << degree
            output ^= (term & ((1 << tags)-1)) << (start*tags)
        codes.append(coordinates(output, result, pivots))
    return result, tuple(codes)


def compress_left(matrix, codes):
    """Quotient rows having identical outputs on every possible remaining word."""
    basis, pivots, rows, next_codes = [], {}, [], []
    shift = max(code.bit_length() for code in codes)
    for zero, one in matrix:
        left, right = apply(zero, codes), apply(one, codes)
        count = len(basis)
        next_codes.append(coordinates((left << shift) | right, basis, pivots))
        if count < len(basis):
            rows.append((left, right))
    return tuple(rows), tuple(next_codes)


def emit(sequence, item, count=1):
    if not count:
        return
    if sequence and sequence[-1][0] == item:
        sequence[-1] = (item, sequence[-1][1]+count)
    else:
        sequence.append((item, count))


def pair_runs(tables):
    """Group runs of sibling pairs into quartets without expanding long strings."""
    pending = None
    for pair, count in tables:
        if pending is not None:
            yield pending, pair, 1
            count -= 1
            pending = None
        if count//2:
            yield pair, pair, count//2
        if count % 2:
            pending = pair
    assert pending is None


def contract(tables, goal, size, edges, tags, stats):
    """Replace the represented row with its parent row."""
    initial = sum(1 << ((size+1)*i*(tags+1)) for i in range(size))
    states = (initial,)
    trace = []
    for first, second, count in pair_runs(tables):
        while count:
            high, middle = parent(*first, edges[0], size, states, tags)
            low, new = parent(*second, edges[1], size, middle, tags)
            if not new:
                return [], []
            stats["before"] = max(stats["before"], len(middle), len(new))
            stats["pairs"] += 1
            copies = count if first == second and new == states else 1
            emit(trace, (high, low), copies)
            count -= copies
            states = new
    result, codes = finish(states, goal, size, tags)
    out = []
    for (high, low), count in reversed(trace):
        while count:
            left, middle = compress_left(low, codes)
            right, new = compress_left(high, middle)
            if not right:
                return [], []
            stats["after"] = max(stats["after"], len(left), len(right))
            copies = count if new == codes else 1
            emit(out, (right, left), copies)
            count -= copies
            codes = new
    return out[::-1], result


def leaves(n, shift, u):
    """The prescribed external bits are u shifted by b, in descending order."""
    zero, one = ((1, 0),), ((0, 1),)
    tables = []
    end = shift+u.bit_length()
    assert 0 <= shift and end <= n
    emit(tables, (zero, zero), (n-end)//2)
    for i in reversed(range(shift//2, (end+1)//2)):
        pair = tuple(one if j >= shift and ((u >> (j-shift)) & 1) else zero
                     for j in (2*i+1, 2*i))
        emit(tables, pair)
    emit(tables, (zero, zero), shift//2)
    return tables


def tree(m, tagged=True):
    """The h=29 projection reduces to u=5 for this restricted family."""
    b = m-3
    n = 1 << ((b+1).bit_length()-1)
    assert m % 2 and b >= 12 and b//2+3 <= n-1 and b+3 <= 2*n-1
    size, edges, terminal = transitions(tagged)
    tags = 3 if tagged else 1
    tables = leaves(n, b-n+1, 5)
    goal = [1 << (terminal*tags)]
    stats = {"before": 0, "after": 0, "pairs": 0, "runs": 0}
    while n > 2:
        assert sum(length for _, length in tables)*2 == n
        tables, goal = contract(tables, goal, size, edges, tags, stats)
        if not tables:
            return 0, stats
        stats["runs"] = max(stats["runs"], len(tables))
        n //= 2
    # Apply the root with incoming bit zero from the reset machine state.
    high, low = tables[0][0]
    result = 0
    for source, signal, out, dest, inc in edges[0]:
        if source == signal == 0:
            row = apply(high[0][out//2], [v[out % 2] for v in low])
            result ^= ((apply(row, goal) >> (dest*tags)) << inc) & ((1 << tags)-1)
    return result, stats


def reference(m, u):
    """Direct high-to-low enumeration with the original unnormalized Lucas test."""
    target = u << (m-3)
    weights = [(2 << (2*j))-(1 << j) for j in range((target.bit_length()+2)//2)]
    bounds = [5*sum(weights[:p]) for p in range(len(weights))]
    counts = [0]*len(weights)

    def descend(p, rest, v, fours):
        if p < 0:
            assert rest == 0
            counts[fours] += 1
            return
        weight = weights[p]
        start = max(0, (rest-bounds[p]+weight-1)//weight)
        for digit in range(start, min(5, rest//weight)+1):
            new = 2*v+digit
            if not digit & ~(2*new+1):
                descend(p-1, rest-digit*weight, new, fours+(digit == 4))

    for i in range(1, target.bit_length(), 2):
        descend(len(weights)-1, target-(1 << i), 0, 0)
    return counts


def jump_check(m):
    """Integer counts for the three tags, with no binary matrix computations."""
    target = 5 << (m-3)
    weights = [(2 << (2*j))-(1 << j) for j in range((m-3)//2+1)]
    bounds = []
    total = 0
    for j, w in enumerate(weights):
        total += 5*w
        bounds.append(total+(2 << j))
    counts = [0, 0, 0]

    def stretch(k):
        return (2 << (2*k))-(3 << k)

    def descend(q, rest, next_odd, fours):
        upper = (rest.bit_length()-1)//2
        if q > upper:
            q, next_odd = upper, False
        if rest > bounds[q]:
            return
        offset = rest-stretch(q+1)
        if q >= 3 and abs(offset) < 1 << (2*q) and (offset <= 0 or fours == 2):
            last = max(2, (abs(offset).bit_length()-1)//2)
            descend(last, offset+stretch(last+1), True, fours)
            return
        for d in (0, 1, 3, 4, 5):
            if d >= 4 and not next_odd:
                continue
            used = fours+(d == 4)
            remaining = rest-d*weights[q]
            if used > 2 or remaining <= 0:
                continue
            i = q+(d == 4)
            if d and i % 2 and remaining == 1 << i:
                counts[used] += 1
            if q and remaining <= bounds[q-1]:
                descend(q-1, remaining, bool(d % 2), used)

    descend(len(weights)-1, target, False, 0)
    return counts


def checks():
    tested = 0
    for m in range(15, 96, 2):
        b = m-3
        n = 1 << ((b+1).bit_length()-1)
        if b//2+3 > n-1 or b+3 > 2*n-1:
            continue
        counts = reference(m, 5)
        assert jump_check(m) == counts[:3]
        assert reference(m, 21) == reference(m, 29)
        tagged = sum((counts[i] % 2) << i for i in range(3))
        assert tree(m)[0] == tagged
        assert tree(m, False)[0] == sum(counts) % 2
        if m in (27, 93):
            print("Reference counts by number of fours", m, counts[:8], sum(counts))
        tested += 1
    print("Matched exponents against direct counts", tested)
    for m in (27, 93, 1175, 1191):
        n = 1+(29 << m)
        prime = pow(3, (n-1)//2, n) == n-1
        assert prime == bool(fmpz(n).is_prime()) == (m != 1191)
        tagged, stats = tree(m)
        counts = jump_check(m)
        assert tagged == sum((n % 2) << i for i, n in enumerate(counts))
        print("Independent tag counts", m, counts)
        unrestricted, other = tree(m, False)
        print("m, tag mask, parity at cap five, prime, final widths",
              m, tagged, unrestricted, int(prime), stats["after"], other["after"])
    print("Prime at exponent 11 is missed even by the whole capped product")
    assert fmpz(1+(29 << 11)).is_prime()
    assert sum(sum(reference(11, u)) for u in (5, 21, 29)) % 2 == 0


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    checks()
    before = process_time()
    tagged, stats = tree(EXPONENT)
    assert tagged == 0
    print("Target exponent, tag mask, stats, target CPU", EXPONENT, tagged, stats,
          round(process_time()-before, 4))
    print("Total CPU seconds", round(process_time()-start, 4))

