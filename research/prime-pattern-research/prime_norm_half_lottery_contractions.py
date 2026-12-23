"""Zero sections, order-three Euclidean sums and real calibration jumps."""

from collections import Counter
from statistics import median
from time import process_time_ns

import numpy as np

from prime_norm_half_lottery_corners import floor_parity
from prime_norm_half_lottery_lifts import simple
from prime_norm_half_lottery_primitives import split_prefix
from prime_norm_half_lottery_pull import second
from prime_norm_half_lottery_sines import prescribed
from prime_norm_half_lottery_thirds import (
    MUL, POWERS, branch_windows, colors, fast, field_rank, graph, hasse,
    measure, original, parity,
)


def fold(height, size):
    """Group inverse rows by slope and intercept before taking the upper half."""
    total = height*size
    inverse = np.empty(total, dtype=np.int64)
    inverse[graph(total)] = np.arange(total)
    rows = inverse.reshape(size, height).T
    low = rows[:, 0] % height
    slope = (rows[:, 1]-rows[:, 0])//height % size
    intercept = rows[:, 0]//height
    grid = np.arange(size)
    bins = (slope[:, None]*grid+intercept[:, None]) % size
    assert np.array_equal(rows, height*bins+low[:, None])
    assert np.all(slope % 8 == 1)
    tags = slope//8
    values = colors(low)
    coefficients = np.zeros((size//8, size), dtype=np.uint8)
    np.bitwise_xor.at(coefficients, (tags, intercept), values)
    occupied = np.count_nonzero(coefficients)
    words = np.zeros_like(coefficients)
    np.bitwise_xor.at(words, tags, MUL[values[:, None], colors(height*bins)])
    assert np.all(np.bitwise_xor.reduce(coefficients, axis=1))
    assert np.all(np.bitwise_xor.reduce(words, axis=1))
    observed = np.bitwise_xor.reduce(words[:, size//2:], axis=1)
    if height == size == 32:
        assert observed.tolist() == [2, 0, 3, 3]
    norm = MUL[3, POWERS[total % 3]]
    folded = MUL[norm, np.bitwise_xor.reduce(words, axis=0)]
    direct = measure(total)
    assert np.array_equal(hasse(folded), hasse(direct)[::height])
    assert MUL[norm, parity(observed)] == parity(direct[total//2:])
    collisions = np.bincount(tags*size+intercept)
    pairs = int((collisions*(collisions-1)).sum()//2)
    if height == size:
        assert pairs <= 13 and occupied >= height-16
    elif size == 8*height:
        assert pairs == 0 and occupied == height
    else:
        assert size == 4*height and pairs <= 1 and occupied == height-pairs
    print("fold H N", height, size, "pairs", pairs, "intercepts", occupied,
          "slopes", len(words), "nonzero halves", np.count_nonzero(observed),
          "combined", parity(direct[total//2:]))


def folded_sections():
    for n in range(4, 10):
        fold(1 << n, 1 << n)
    for h in range(5, 16, 2):
        m = 1 << (h//2)
        fold(m, 8*m)
        fold(2*m, 8*m)
    mass = measure(1 << 20)
    rows = []
    for i in range(16):
        folded = np.bitwise_xor.reduce(mass.reshape(-1, 1 << i), axis=1)
        rows.append(np.bitwise_xor.reduce(folded.reshape(-1, 32), axis=0))
    print("section rank", field_rank(np.array(rows)), "of", len(rows), "rows")


def counts(length, residue):
    """Parity of the number of integers in [0,length) in this class mod 3."""
    return ((length+2-residue % 3)//3) & 1


def moments():
    checks = Counter()
    for h in range(5, 16, 2):
        q = 1 << h
        k = (q+1)//3
        old, full, target = split_prefix(h, Counter())
        assert old == original(h) and target == original(h+2) ^ full ^ 2
        word = 0
        for pos, p in enumerate((2*q, 4*q)):
            w = graph(4*p)
            ticks = np.arange(p)
            bit = counts(q, -2*p)  # q is even
            untwisted = 1
            for start in (0, q):
                x = ticks+start
                bins = w[x]//p
                first = bins & 1
                second = parity(bins >> 1)
                assert parity(first) == (1 ^ (start & 1))
                j0 = -start % 3
                weighted = second ^ parity(first*((x+p) % 3 != 0))
                bit ^= weighted
                for j in range(3):
                    raw = w[(start+3*ticks+j) % (4*p)]//(2*p)
                    actual = parity(raw)
                    predicted = second ^ parity(first[ticks % 3 == (j-p) % 3]) ^ counts(p, j-2*p)
                    assert actual == predicted
                    checks["moments"] += 1
                    if j == j0:
                        plain = actual ^ parity(first) ^ counts(p, j-2*p)
                        assert weighted == plain
                        checks["lost correction"] += weighted != actual
                        untwisted ^= actual
            assert untwisted == bit == (target >> pos) & 1
            word |= bit << pos
        assert word == target
        checks["residuals"] += 1
    print("stride change", dict(checks))


def endpoint(h, y):
    """Original branch weights on a single input, including the parity gates."""
    size = 1 << h
    value = 0
    for branch in (0, 1):
        constant = second(y)+branch-prescribed(h)
        root = simple(6, 6*branch-1, constant, constant % 2, 8*size)
        index = (root+size//2)//size+1
        mask = sum(int(index & j == j) << (j-2) for j in range(2, 6))
        if branch == 0:
            value ^= mask
        if root % 2 == branch:
            value ^= (mask & 3) << 2
    return value


def signed_digit(d, next_d):
    if d % 4 == 3:
        return 4*((d >> 2) ^ (next_d & 1))-2
    return 1-d % 4


def centers():
    alpha = simple(18, 3, 1, 1, 1 << 260)
    assert alpha % 32 == 15
    previous = (alpha >> 4) & 1
    jumps = []
    labels = []
    for h in range(5, 256, 2):
        half = 1 << (h-1)
        jump = endpoint(h, -half) ^ endpoint(h, half)
        if h <= 15:
            windows = branch_windows(h)
            assert jump == int(windows[-1] ^ windows[0])
        d = (5-previous-(alpha >> h)) % 8
        assert jump == sum(int(d & i == i) << (i-1) for i in range(1, 5))
        labels.append((jump & 3) | ((jump >> 1) & 4))
        decoded = (1-previous-(jump & 3)) % 4
        assert decoded == (alpha >> h) & 3
        previous = decoded >> 1
        jumps.append(jump)
    for bits in range(64):
        d = (5-(bits & 1)-(bits >> 1)) % 8
        next_d = (5-((bits >> 2) & 1)-(bits >> 3)) % 8
        z = ((bits >> 1) & 3)+(bits & 1)-4*((bits >> 2) & 1)
        assert signed_digit(d, next_d) == z
    for last in (0, 1):
        shifted = labels[1:]+[last]
        digits = [signed_digit(d, other) for d, other in zip(labels, shifted)]
        reconstructed = 15+32*sum(z << (2*i) for i, z in enumerate(digits))
        assert (reconstructed-alpha) % (1 << (5+2*len(jumps))) == 0
    print("paired jumps", jumps[:12], "decoded bits", 2*len(jumps))


def shifted_periods():
    root = simple(4, -1, 8, 0, 1 << 16)
    strings = [[], []]
    changes = [0, 0]
    for n in range(6, 16):
        p = 1 << n
        q = p >> (1+n % 2)
        w = graph(4*p)
        r = root % p
        for index, start in enumerate((0, q)):
            ticks = np.arange(p)+start
            e = (ticks+p) % 3 != 0
            pair = []
            for c in (0, 1):
                height = (w[ticks]+c)//p
                pair.append(parity(((height >> 1) & 1) ^ (height & e)))
            strings[index].append(str(pair[0]))
            delta = int(r < start)
            extra = int((r+p*(delta+1)) % 3 != 0)
            assert pair[0] ^ pair[1] == 1 ^ ((root >> n) & 1) ^ delta ^ extra
            changes[index] ^= pair[0] ^ pair[1]
        assert changes[0] ^ changes[1] == int(r < q and r % 3 == 0)
        changes = [0, 0]
    print("shifted J", ["".join(s) for s in strings])


def physical():
    for k in (19, 21):
        rows = (1 << (k+1))-1
        n = (2*k+2)*rows+k+5 if k == 19 else ((k+4)*rows+1)//2+k+5
        assert 2*n+k < 110_730_999
        print("zero sections", k+1, "n", n, "input width", 2*n+k)
    for h in (110_730_997, 166_096_015):
        length = (h-3)//2
        required = (length-4+1)//2
        periods = [(h-3-10)//(2*s)+1 for s in (3, 24)]
        print("state counts", h, "centers", required, "J", periods)


# Encode a nonzero field element by its exponent modulo three in the weights.
POWER = tuple(map(int, POWERS))
TIMES = MUL.tolist()


def geometric(exponent, length):
    """Signed geometric prefix. A negative length means a reversed interval."""
    if exponent % 3 == 0:
        return length & 1
    numerator = 1 ^ POWER[exponent*length % 3]
    return TIMES[numerator][POWER[exponent % 3]]


def strip(length, q, p, x, y):
    """Sum over i of omega^(x i) times the geometric prefix at q i+p."""
    if y == 0:
        odd = TIMES[POWER[x]][geometric(2*x, length//2)]
        return ((p & 1)*geometric(x, length)) ^ ((q & 1)*odd)
    shifted = TIMES[POWER[y*p % 3]][geometric(x+y*q, length)]
    return TIMES[POWER[y]][geometric(x, length) ^ shifted]


def board(count, modulus, slope, base, x, y=0, stats=None):
    """Weighted floor board, with one Euclidean descent for both colors."""
    factor = 0
    answer = 0
    while count:
        q, slope = divmod(slope, modulus)
        p, base = divmod(base, modulus)
        piece = strip(count, q, p, x, y)
        answer ^= TIMES[POWER[factor]][piece]
        adjusted = (x+y*q) % 3
        length, base = divmod(slope*count+base, modulus)
        factor = (factor+y*p+adjusted*(count-1)+y*(length-1)) % 3
        x, y = -y % 3, -adjusted % 3
        count = length
        slope, modulus = modulus, slope
        if stats is not None:
            stats["divisions"] += 3
    return answer


def residue_sums(length, slope, base, x, stats=None):
    """Two residue sums, using the known total parity for odd slope."""
    total = (base+(slope-1)//2*(length-1)) & 1
    result = POWER[2*x % 3]*total
    for residue in (0, 1):
        count = (length+2-residue)//3
        bit = floor_parity(count, length, 3*slope, base+slope*residue, stats)
        result ^= (POWER[residue*x % 3] ^ POWER[2*x % 3])*bit
    return result


def weighted(length, slope, base, x, stats=None):
    return board(length, length, slope, base, x, stats=stats)


def board_checks():
    checks = Counter()
    for modulus in range(1, 17):
        for slope in range(-modulus, modulus+1):
            for base in (-2*modulus-1, -1, 0, 1, modulus+3):
                count = (base+slope) % (modulus+2)
                heights = [(slope*i+base)//modulus for i in range(count)]
                for x in range(3):
                    for y in range(3):
                        expected = 0
                        for i, top in enumerate(heights):
                            for j in range(min(0, top), max(0, top)):
                                expected ^= POWER[(x*i+y*j) % 3]
                        assert board(count, modulus, slope, base, x, y) == expected
                        checks["signed boards"] += 1
    print("board checks", dict(checks))


def lines(stride):
    """Generate w on classes mod stride, with precision 8*stride^2."""
    width = 8*stride*stride
    for r in range(stride):
        base = simple(48, 57, 17-r+4*r*r, 1-r % 2, width)
        derivative = (1-8*r)*pow(96*base+57, -1, 8*stride)
        slope = (derivative+4*stride) % (8*stride)
        yield r, slope, base//stride


def coefficient(n, method, stats=None):
    p = 1 << n
    stride = 1 << max(0, (n-1)//2)
    length = p//stride
    value = 0
    for r, slope, base in lines(stride):
        local = method(length, slope, base, stride % 3, stats)
        value ^= TIMES[POWER[r % 3]][local]
    eta = POWER[p % 3]
    return TIMES[eta][TIMES[3][value] ^ eta]


def omitted(length, slope, offset, stride, phase, stats):
    """Trace of the colored carry from its single omitted residue class."""
    residue = -phase*stride % 3
    count = (length+2-residue)//3
    gap = floor_parity(count, length, 3*slope, offset+slope*residue, stats)
    total = (offset+(slope-1)//2*(length-1)) & 1
    return gap ^ total


def residual(h, method, stats=None):
    """Pay both periods, both starts and all untwisted moments for R_h."""
    q = 1 << h
    stride = 2 << (h//2)
    terms = [counts(q, -2*p) for p in (2*q, 4*q)]
    for r, slope, base in lines(stride):
        for pos, p in enumerate((2*q, 4*q)):
            length = p//stride
            for start in (0, q):
                offset = base+slope*(start//stride)
                phase = (start+r+p) % 3
                if method is omitted:
                    trace = omitted(length, slope, offset, stride, phase, stats)
                else:
                    local = method(length, slope, offset, stride % 3, stats)
                    trace = TIMES[POWER[phase]][local] >> 1
                ordinary = floor_parity(length, 2*length, slope, offset, stats)
                terms[pos] ^= trace ^ ordinary
    return terms[0] | (terms[1] << 1)


def tripled(h, stats=None):
    """Two complete unweighted periods. Start at multiples of three."""
    q = 1 << h
    stride = 2 << (h//2)
    inverse = pow(3, -1, stride)
    terms = [1, 1]
    for r, slope, base in lines(stride):
        for start in (0, q+1):
            first = (r-start)*inverse % stride
            offset = base+slope*((start+3*first-r)//stride)
            for pos, p in enumerate((2*q, 4*q)):
                length = p//stride
                terms[pos] ^= floor_parity(length, 2*length, 3*slope, offset, stats)
    return terms[0] | (terms[1] << 1)


def hankel(sequence, size):
    return np.array([sequence[i:i+size] for i in range(size)], dtype=np.uint8)


def predict(sequence, order):
    matrix = np.column_stack((hankel(sequence, order), sequence[order:2*order])).astype(np.uint8)
    for i in range(order):
        pivot = next(j for j in range(i, order) if matrix[j, i])
        matrix[[i, pivot]] = matrix[[pivot, i]]
        value = matrix[i, i]
        matrix[i] = MUL[MUL[value, value], matrix[i]]
        factors = matrix[:, i].copy()
        factors[i] = 0
        matrix ^= MUL[factors[:, None], matrix[i]]
    coeffs = matrix[:, -1]
    assert all(parity(MUL[coeffs, sequence[i:i+order]]) == sequence[i+order]
               for i in range(order))
    wrong = []
    for i in range(order, len(sequence)-order):
        if parity(MUL[coeffs, sequence[i:i+order]]) != sequence[i+order]:
            wrong.append(i+order)
    return coeffs.tolist(), wrong


def scalar_checks():
    sequence = []
    costs = Counter(), Counter()
    for n in range(28):
        value = coefficient(n, weighted, costs[0])
        assert value == coefficient(n, residue_sums, costs[1])
        if n <= 16:
            p = 1 << n
            assert value == parity(measure(2*p)[p:])
        sequence.append(value)
    ranks = [field_rank(hankel(sequence, size)) for size in range(1, 15)]
    print("scalar", sequence, "ranks", ranks)
    print("recurrence, errors", predict(sequence, 10))
    print("divisions", [s["divisions"] for s in costs])


def comparisons():
    for h in range(5, 22, 2):
        old, full, target = split_prefix(h, Counter())
        if h <= 15:
            assert old == original(h) and target == original(h+2) ^ full ^ 2
        assert target == residual(h, weighted) == residual(h, residue_sums)
        assert target == residual(h, omitted) == tripled(h) == fast(h, True, False)
    for method, args in ((residual, (h, weighted)), (residual, (h, residue_sums)),
                         (residual, (h, omitted)), (tripled, (h,)),
                         (fast, (h, True, False))):
        cost = Counter()
        assert method(*args, stats=cost) == target
        times = []
        for _ in range(3):
            start = process_time_ns()
            value = method(*args)
            times.append(round((process_time_ns()-start)/1e6, 3))
            assert value == target
        label = args[1].__name__ if method is residual else method.__name__
        print("residual", h, label, "divisions", cost["divisions"],
              "median CPU ms", median(times), times)


if __name__ == "__main__":
    folded_sections()
    moments()
    centers()
    shifted_periods()
    physical()
    board_checks()
    scalar_checks()
    comparisons()
