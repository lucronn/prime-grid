"""Independent exact replay of the two-dispatch 64-column inverse handoff."""

from random import Random


B = 1 << 40
H = B//2
Q = 3_942_645_761*4_076_863_489*4_194_304_001
STRIP = 64
HEAD = 13
ZERO = (0, 0, 0, 0)


def value(coefficients):
    total = 0
    for digit in reversed(coefficients):
        total = total*B+digit
    return total


def square(row):
    # Only the short dense chains use this quadratic oracle.
    out = [0]*(2*len(row)-1)
    for i, a in enumerate(row):
        if a:
            for j, b in enumerate(row):
                out[i+j] += a*b
    assert value(out) == value(row)**2
    return out+[0]


def reference(raw, m, taps, factor, theta):
    """Scatter all contributions at their global indices before recoding."""
    n = 2*m
    blocks = [[0]*(m+2) for _ in range(4)]
    for i, x in enumerate(raw):
        block, j = divmod(i, m)
        for offset in (0, 1):
            x, digit = divmod(x, B)
            blocks[block][j+offset] += digit
        blocks[block][j+2] += x
    y = [0]*(n+10)
    for i, (w, b, c, v) in enumerate(zip(*blocks)):
        y[i] += factor*(b-v)
        y[m+i] += factor*(c-w)
        for j, u in enumerate(taps):
            y[i+j] -= factor*u*w
            y[m+i+j] -= factor*u*v

    def scatter():
        diagonal = [0]*(n+12)
        for i, x in enumerate(y):
            high, low = divmod(x+H*(B+1), B*B)
            diagonal[i] += low%B-H
            diagonal[i+1] += low//B-H
            diagonal[i+2] += high
        return diagonal

    first = scatter()
    outgoing = first[n:]
    outgoing[0] += (first[n-1]+H)//B
    for i, x in enumerate(outgoing):
        y[i] -= x
        for j, u in enumerate(taps):
            y[m+i+j] -= u*x
    diagonal = scatter()
    assert first[n-1:] == diagonal[n-1:]
    shifts = [(x+t)//B for x, t in zip(diagonal[:n], theta, strict=True)]
    digits = [diagonal[i]-B*shift+(shifts[i-1] if i else 0) for i, shift in enumerate(shifts)]
    # Direct integer congruence is cheap for the reduced geometries.
    if m <= 512:
        length = B**m
        modulus = length**2+value(taps)*length+1
        assert (value(digits)*length-factor*value(raw)) % modulus == 0
    return digits, outgoing, blocks, y, shifts


def pack(short):
    assert all(-32768 <= x <= 2*B+32765 for x in short)
    words = [x % (1 << 32) for x in short]
    codes = [(x >> 32)%1024 for x in short]
    words.extend(codes[j]+1024*codes[j+1] for j in (0, 2))
    assert all(0 <= x < 1 << 32 for x in words)
    return words


def unpack(words):
    short = []
    for j in range(4):
        code = words[4+j//2] >> (10*(j%2)) & 1023
        assert code <= 512 or code == 1023
        high = -1 if code == 1023 else code
        short.append(words[j]+high*(1 << 32))
    return short


class Roll:
    """Unpacked integer state. Each shortener holds (pending, previous high)."""

    def __init__(self):
        self.short = [(0, 0)]*4
        self.outer = [(0, 0)]*8
        self.carry = [(0, 0, 0)]*2

    def shorten(self, raw):
        result = []
        for i, x in enumerate(raw):
            pending, previous = self.short[i]
            result.append(x%B+pending)
            self.short[i] = ((x >> 40)%B+previous, x >> 80)
        return result

    def fold(self, short, taps, factor, needed=True):
        w, b, c, v = short
        self.outer.insert(0, (w, v))
        if needed:
            lower, upper = b-v, c-w
            for tap, (a, d) in zip(taps, self.outer, strict=True):
                lower -= tap*a
                upper -= tap*d
        self.outer.pop()
        if needed:
            return factor*lower, factor*upper

    def digit(self, half, x, offset):
        pending, previous, shift = self.carry[half]
        low = (x+H)%B-H
        rest = (x-low)//B
        high = (rest+H)//B
        diagonal = low+pending
        new = (diagonal+offset)//B
        self.carry[half] = (rest-high*B+previous, high, new)
        return diagonal-new*B+shift, diagonal

    def seam(self, taps, factor):
        middle = self.carry[0]
        last = self.carry[1][2]
        spill = []
        outgoing = []
        for i in range(12):
            lower, upper = self.fold(self.shorten(ZERO), taps, factor) if i < 10 else (0, 0)
            spill.append(lower)
            outgoing.append(self.digit(1, upper, H)[1])
        outgoing[0] += last
        lower = [-x for x in outgoing]+[0]*8
        upper = spill+[0]*8
        for j, u in enumerate(taps):
            for i, k in enumerate(outgoing):
                upper[i+j] -= u*k
        reset = Roll()
        reset.carry[1] = middle
        return reset, outgoing, list(zip(lower, upper))


def replay(raw, width, u, factor, theta):
    m = len(raw)//4
    assert len(raw) == 4*m and raw[-1] == 0 and max(map(abs, raw))*2 < Q
    assert width%(2*STRIP) == 0 and m%width == 0 and len(theta) == 2*m
    assert 0 < u < B**9 and u%6 == 3 and factor in (1, 3, 6)
    taps = [u >> (40*j) & (B-1) for j in range(9)]
    theta = theta[:-1]+[H]
    expected, outgoing, blocks, y, shifts = reference(raw, m, taps, factor, theta)
    digits = [None]*(2*m)
    reads = set()
    tails, heads = {}, {}
    cold12 = {}

    def read(i):
        assert i not in reads
        reads.add(i)
        return raw[i::m]

    def emit(state, i, pair, publish=True):
        for half, x in enumerate(pair):
            index = i+half*m
            digit = state.digit(half, x, theta[index])[0]
            if publish:
                assert digits[index] is None and digit == expected[index]
                digits[index] = digit
            elif half == 0 and i%STRIP == HEAD-1:
                cold12[i] = digit

    def check(state, i, full):
        assert state.outer == [(blocks[0][j], blocks[3][j]) for j in range(i, i-8, -1)]
        for half, index in enumerate((i, m+i)):
            high, rest = divmod(y[index]+H*(B+1), B*B)
            pending = rest//B-H+(y[index-1]+H*(B+1))//(B*B)
            assert state.carry[half] == (pending, high, shifts[index])
        if full:
            for j in range(4):
                pos = i+j*m
                assert state.short[j] == (raw[pos]//B%B+raw[pos-1]//(B*B), raw[pos]//(B*B))

    # Visit rows and strips in reverse so no work within a dispatch relies
    # on an earlier row completing first. The last strip is always odd.
    for start in range(m-STRIP, -1, -2*STRIP):
        state = Roll()
        head = []
        for j in range(STRIP):
            i = start+j
            short = state.shorten(read(i))
            if j < HEAD:
                head.append(pack(short))
            pair = state.fold(short, taps, factor, j >= 10)
            if j >= 10:
                emit(state, i, pair, j >= HEAD)
            if j in (HEAD-1, STRIP-1):
                check(state, i, True)
        tails[start] = state
        heads[start] = head

    for start in range(m-2*STRIP, -1, -2*STRIP):
        row, column = divmod(start, width)
        previous = start-STRIP if column else ((row-1)%(m//width)+1)*width-STRIP
        assert previous == (start-STRIP)%m
        state = tails.pop(previous)
        if start == 0:
            state, actual, edge = state.seam(taps, factor)
            assert actual == outgoing
        for j in range(STRIP):
            i = start+j
            pair = state.fold(state.shorten(read(i)), taps, factor)
            if not start and j < 20:
                pair = (pair[0]+edge[j][0], pair[1]+edge[j][1])
            emit(state, i, pair)
        check(state, start+STRIP-1, True)

        # Only the first two cold short values per block lack incoming terms.
        # Replay to j=12 without accessing any raw data from the odd strip.
        for j, words in enumerate(heads.pop(start+STRIP)):
            i = start+STRIP+j
            short = unpack(words)
            if j < 2:
                short = [x+state.short[k][j] for k, x in enumerate(short)]
            assert short == [block[i] for block in blocks]
            emit(state, i, state.fold(short, taps, factor))
        check(state, start+STRIP+HEAD-1, False)

    assert not tails and not heads and len(reads) == m and digits == expected
    return digits, cold12


def witness():
    # The preceding high changes F_9 just enough to alter shift 11.
    m = 256
    theta = (63*(1 << 24)+7)*32
    u = 718_048_409_977*B**8+5
    cap = H*(B+1)
    mid = 49*B//64
    assert (mid-1)*(u >> 320) <= cap < mid*(u >> 320)
    results = []
    for prior in (0, -1):
        row = [0]*(2*m)
        row[0], row[31], row[32], row[75] = 1, prior, 7*B//8, theta//10
        # Cancel the cross term at 31+75 so the entire odd strip agrees.
        row[106] = -prior*row[75]
        raw = square(row)
        digits, cold = replay(raw, 256, u, 1, [theta]*(2*m))
        strip = [raw[block*m+64:block*m+128] for block in range(4)]
        results.append((strip, digits[76], cold[76]))
    assert results[0][0] == results[1][0]
    assert [x[1:] for x in results] == [(-1, 0), (0, 0)]
    print("identical cold observations, true and cold digit 12", [x[1:] for x in results])


def thresholds(rng, m):
    result = []
    for _ in range(2):
        for start in range(0, m, 256):
            jitter = rng.randrange(1 << 24)
            for _ in range(min(m-start, 256)):
                result.append(((128*rng.randrange(16)+63)*(1 << 24)+2*jitter+1)*32)
    return result


def cases():
    rng = Random(166_133_760)
    for width, rows in ((128, 2), (256, 2)):
        m = width*rows
        theta = thresholds(rng, m)
        for u in (3, B**9-1, 3+6*rng.randrange(1 << 357)):
            row = [rng.randrange(-H, H) for _ in range(2*m)]
            for factor in (1, 3, 6):
                row, _ = replay(square(row), width, u, factor, theta)
                yield m
        row = [0]*(2*m)
        row[m//2] = row[3*m//2] = 1
        for sign in (-1, 1):
            row, _ = replay(square(row), width, 3, 1, theta)
            assert row[m] == sign and sum(map(abs, row)) == 1
            yield m

    # Exercise every production strip and both types of column-zero wrap.
    # Stress arbitrary centered coefficients separately from true squares.
    for width, rows in ((256, 2), (4096, 2)):
        m = width*rows
        theta = thresholds(rng, m)
        ceiling = Q//2
        extreme = (0, 1, -1, ceiling, -ceiling, B*B-1, -B*B, B-1, B)
        raw = [rng.choice(extreme) for _ in range(4*m)]
        for end in range(STRIP, 4*m+1, STRIP):
            raw[end-2:end] = [ceiling, -ceiling]
        raw[64:67] = [2*B*B, B*B-B, B-1]
        raw[67:70] = [-1, 0, 0]
        raw[-1] = 0
        replay(raw, width, B**9-1, 6, theta)
        yield m


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the handoff checks")
    sentinels = [-32768, -1, 2*B, 2*B+32765]
    assert unpack(pack(sentinels)) == sentinels
    witness()
    sizes = list(cases())+[256, 256]
    print("cases, lifts, emitted digits, saved heads and tails",
          len(sizes), 4*sum(sizes), 2*sum(sizes), sum(sizes)//(2*STRIP))
