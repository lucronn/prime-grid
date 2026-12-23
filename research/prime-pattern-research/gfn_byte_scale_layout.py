"""Pack signed MMA operands and replay the scaled three-slot carry by warp."""

from collections import Counter
from random import Random

from gfn_byte_scale import BASES, CASES, FIELDS, LARGE, N, Plan, R, ROOTS, SCALE, SMALL, TABLE
from gfn_dither import dot, shift


def table(plan):
    """Return the 18×32 B panel and the 3×4 int4 bias and field tables.

    MMA tile 2*k+half, step b, lane 4*g+t uses panel[6*k+3*half+b][4*g+t].
    Output lane 4*g+t owns field 4*k+t for each of the four digit legs.
    """
    matrix, initial = plan.matrix
    panel = []
    for tile in range(6):
        for b in range(3):
            words = []
            for lane in range(32):
                g, t = divmod(lane, 4)
                start = 16*b+4*t
                word = sum((int(matrix[tile, start+i, g]) & 255) << (8*i) for i in range(4))
                words.append(word)
            panel.append(words)
    bias, constants = [], []
    for k in range(3):
        owners, fields = [], []
        for t in range(4):
            owners.append(initial[2*k:2*k+2, 2*t:2*t+2].ravel().tolist())
            j = 4*k+t
            fields.append([FIELDS[j], plan.raw[j], plan.cancel[j], 0] if j<11 else [1, 0, 0, 0])
        bias.append(owners)
        constants.append(fields)
    return panel, bias, constants


def signed(x, bits=32):
    half = 1 << (bits-1)
    return (x+half) % (2*half)-half


def packed_row(plan, row, small):
    # DP2A.hi takes two signed halfwords and the high two signed bytes.
    partial = 128*sum(plan.e)
    words = []
    for x, e, d in zip(row[:-1], plan.e, plan.d, strict=True):
        value = x ^ 0x00808080
        words.append(value)
        pair = (e & 65535) | ((d & 65535) << 16)
        partial += signed(pair, 16)*signed(value >> 16, 8)
        partial += signed(pair >> 16, 16)*signed(value >> 24, 8)
        assert signed(partial) == partial
    # Both the correction and its subtrahend can exceed signed 32 bits.
    residual = ((small % R)-((partial % R) << 8)) & 0xffffff
    assert signed(residual, 24) == small-256*partial
    words.append((residual | ((row[-1] & 255) << 24)) ^ 0x00008080)
    return words


def check_banks(addresses, width):
    """Addresses are in elements, with width 32-bit words per element."""
    assert len(addresses)*width == 32
    banks = {(width*a+i) % 32 for a in addresses for i in range(width)}
    assert len(banks) == 32


def transpose(words):
    # Lane 4g+s stores one int4. Lane 8s+g supplies the address of the
    # same row for ldmatrix.x4. Its returned words belong to lanes 4g+t.
    stores = [8*s+(g ^ (2*s)) for g in range(8) for s in range(4)]
    loads = [8*s+(g ^ (2*s)) for s in range(4) for g in range(8)]
    for addresses in (stores, loads):
        for start in range(0, 32, 8):
            check_banks(addresses[start:start+8], 4)
    fragments = [[[] for _ in range(3)] for _ in range(4)]
    scratch = [None]*32
    for b in range(3):
        for lane, addr in enumerate(stores):
            scratch[addr] = words[lane][4*b:4*b+4]
        for s in range(4):
            for lane in range(32):
                g, t = divmod(lane, 4)
                value = scratch[loads[8*s+g]][t]
                assert value == words[4*g+s][4*b+t]
                fragments[s][b].append(value)
    return fragments


def montgomery(value, q):
    correction = signed(value*(2-q))
    assert (value-correction*q) % R == 0
    result = (value >> 32)-((correction*q) >> 32)
    assert signed(result) == result
    return result


def quotient(fragment, panel, initial, k, lane, q):
    """Simulate the four output bytes in two adjacent m8n8k16 tiles."""
    g, t = divmod(lane, 4)
    acc = initial.copy()
    for b in range(3):
        for c in range(4):
            column = 2*t+c%2
            right = panel[6*k+3*(c//2)+b]
            for j in range(4):
                x = fragment[b][4*g+j]
                y = right[4*column+j]
                acc[c] += sum(signed(x >> r, 8)*signed(y >> r, 8) for r in range(0, 32, 8))
            assert signed(acc[c]) == acc[c]
    low, high = acc[0]+256*acc[1], acc[2]+256*acc[3]
    assert 0 < low < 1 << 30 and signed(high) == high
    numerator = low+65536*high
    if q == 1:
        assert numerator == 0
    return montgomery(numerator, q)


def arithmetic(plan, rng):
    panel, bias, constants = table(plan)
    rows = []
    for i in range(32):
        values = [rng.randint(-q, q) for q in FIELDS]
        if i < 2:
            values = [(-1)**i*q for q in FIELDS]
        if 2 <= i < 4:
            values = [q if x*(-1)**i > 0 else -q for q, x in zip(FIELDS, plan.frac)]
        rows.append(plan.lift(values))
    prior = shift([dot(row, plan.slope) for row in rows])
    inputs, startup, targets, corrections = [], [], [], []
    for i, row in enumerate(rows):
        projected = dot(row, plan.frac)+rng.randrange(TABLE)*(SCALE//TABLE)
        small = (projected+prior[i])//SCALE
        corrections.append(abs(small))
        inputs.append(packed_row(plan, row, small))
        # At startup each adjacent pair uses the even lane's slope. Both
        # lanes participate in the transpose, but only odd lanes supply z.
        seed = (projected+dot(rows[i & 30], plan.slope))//SCALE
        startup.append(packed_row(plan, row, seed))
        targets.append(dot(row, plan.whole)+small)
    digits = [plan.a*dot(row, BASES)-plan.radix*z+prev
              for row, z, prev in zip(rows, targets, shift(targets), strict=True)]
    fragments = transpose(inputs)
    halo = transpose(startup)
    assert halo[1] == fragments[1] and halo[3] == fragments[3]
    peak = checked = 0
    for k in range(3):
        # Position 3 is available for the neighboring quartet before the
        # other three legs are computed. Close this test warp as a ring.
        def warp(fragment):
            return [quotient(fragment, panel, bias[k][lane%4], k, lane, constants[k][lane%4][0])
                    for lane in range(32)]

        last = warp(fragments[3])
        previous = [-x for x in last[-4:]]+last[:-4]
        for leg in range(4):
            current = last if leg == 3 else warp(fragments[leg])
            for lane, value in enumerate(current):
                g, t = divmod(lane, 4)
                q, raw, cancel, _ = constants[k][t]
                if q == 1:
                    assert k == 2 and t == 3 and value == 0
                    continue
                i, j = 4*g+leg, 4*k+t
                assert (value-R*ROOTS[j]*targets[i]) % q == 0
                x = signed(fragments[leg][k][lane] ^ 0x00808080)
                numerator = x*raw+value*cancel+previous[lane]
                assert abs(numerator) < q*(R//2)
                emitted = montgomery(numerator, q)
                assert -q < emitted < q and (emitted-ROOTS[j]*digits[i]) % q == 0
                peak = max(peak, abs(value))
                checked += 1
            previous = current
    return checked, max(corrections), peak


def z_slot(k, warp, group, owner):
    # Separate the even and odd rows to keep the two startup writes bank-free.
    row = warp//2+8*(warp%2)
    return ((16*k+row)*9+group)*4+owner


def token(i, field):
    # Nonzero distinct labels make a wrong wrap sign observable even at i=0.
    return 12*i+field+1


def schedule(first_row):
    slopes = [None]*(16*33)
    saved = [None]*(3*16*9*4)
    # Warp zero loads two halo digits per row. Only the odd legs provide
    # the last quotient and the slope for the beginning of the next row.
    check_banks([33*w+32 for w in range(16)], 2)
    halo = [((first_row+lane//2)*4096-2+lane%2) % N for lane in range(32)]
    for w in range(16):
        assert halo[2*w] == halo[2*w+1]-1
        slopes[33*w+32] = halo[2*w+1]
    for s in (1, 3):
        for k in range(3):
            writes = []
            for lane in range(32):
                g, t = divmod(lane, 4)
                w = 2*g+s//2
                i = halo[4*g+s]
                assert i == ((first_row+w)*4096-1) % N
                address = z_slot(k, w, 8, t)
                saved[address] = token(i, 4*k+t)
                writes.append(address)
            check_banks(writes, 1)

    words = wraps = 0
    for tile in range(128):
        edge = 8*(tile%2)
        prior = 8-edge
        for w in range(16):
            row = first_row+w
            start = row*4096+32*tile
            reads = [33*w+(lane if lane else 4*prior) for lane in range(32)]
            writes = [33*w+(lane+1 if lane<31 else 4*edge) for lane in range(32)]
            for offset in (0, 16):
                check_banks(reads[offset:offset+16], 2)
                check_banks(writes[offset:offset+16], 2)
            for lane, address in enumerate(writes):
                slopes[address] = start+lane
            for lane, address in enumerate(reads):
                assert slopes[address] == (start+lane-1) % N

            for k in range(3):
                reads = [z_slot(k, w, l//4 if l>=4 else prior, l%4) for l in range(32)]
                writes = [z_slot(k, w, 1+l//4 if l<28 else edge, l%4) for l in range(32)]
                check_banks(reads, 1)
                check_banks(writes, 1)
                for lane, address in enumerate(writes):
                    saved[address] = token(start+4*(lane//4)+3, 4*k+lane%4)
                sectors = Counter()
                for lane, address in enumerate(reads):
                    j = 4*k+lane%4
                    if j == 11:
                        continue
                    i = start+4*(lane//4)
                    previous = saved[address]
                    if i == 0:
                        previous = -previous
                        wraps += 1
                    dst = ((tile%3)*11+j)*16384+row*32+4*(lane//4)
                    assert dst%4 == 0
                    for leg in range(4):
                        expected = token((i+leg-1) % N, j)
                        assert previous == (expected if i+leg else -expected)
                        previous = token(i+leg, j)
                        sectors[(dst+leg)//8] += 1
                        words += 1
                assert len(sectors) == (12 if k==2 else 16) and set(sectors.values()) == {8}
    assert words == 16*4096*11 and wraps == (11 if first_row==0 else 0)
    return words, wraps


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and address checks")
    rng = Random(202612230071)
    physical = [(d << s)**4 for s, d, _ in CASES.values()]
    checks = [arithmetic(Plan(c, a), rng) for c in (SMALL, *physical, LARGE) for a in (1, 3)]
    counts, small, z = zip(*checks, strict=True)
    assert sum(counts) == 2816 and max(small) >= R//2
    print("Quotients and emissions, peak |small|, peak |z|", sum(counts), max(small), max(z))
    for first in (0, 496):
        print("First row, predecessors, negated predecessors", first, *schedule(first))
