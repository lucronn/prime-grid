"""Small signed folds, cyclic differences and recovery on one additive strip."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt

from quadratic_line_radius_bilateral import address, euler_power, positive_parity, section
from quadratic_line_radius_code import Decoder


def multiply(a, b):
    """Polynomial basis with x^4 = x+1."""
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        if a >= 16:
            a ^= 0x13
        b >>= 1
    return result


MUL = [[multiply(a, b) for b in range(16)] for a in range(16)]
POW = []
for base in range(16):
    powers = [1]
    for _ in range(15):
        powers.append(MUL[base][powers[-1]])
    POW.append(powers)
ALPHA = 8
TAGS = POW[ALPHA][:4]


def signed_tape(k, wheel, modulus, euler, stats):
    x = 1 << (2*k+1)
    top = x//8 - 1
    common = section(euler, x, x*top + 5*x//8 - 1)
    last = isqrt((x-2)//(wheel*wheel))
    assert last < modulus
    half = (last+1)//2
    tape = [0]*modulus
    for j in range(-half, half):
        y = 1 + 2*j
        tape[j % modulus] ^= (common >> (top-address(wheel*y))) & 1
    direct = [0]*modulus
    positive = [0]*modulus
    for j in range(modulus):
        y = 1 + 2*j
        if y >= modulus:
            y -= 2*modulus
        if abs(y) <= last:
            direct[j] = positive_parity((x-1)**2 - x*(wheel*y)**2)
            if y > 0:
                positive[j] = direct[j]
    assert tape == direct == tape[::-1] and not tape[modulus//2]
    stats["signed residues"] += modulus
    return tape, positive


def geometric_two(tape, shift, weight):
    size = len(tape)
    return [value ^ MUL[weight][tape[(i+shift) % size]] for i, value in enumerate(tape)]


def prefix(tape, step):
    """Solve R(a) + alpha R(a+b) = C(a) around each orbit."""
    size = len(tape)
    cycles = gcd(step, size)
    order = size//cycles
    denominator = 1 ^ POW[ALPHA][order % 5]
    if not denominator:
        return None
    result = [0]*size
    for start in range(cycles):
        value = 0
        for k in range(order):
            if tape[(start+step*k) % size]:
                value ^= POW[ALPHA][k % 5]
        result[start] = MUL[POW[denominator][14]][value]
        pos = start
        for _ in range(1, order):
            previous = (pos-step) % size
            result[previous] = tape[previous] ^ MUL[ALPHA][result[pos]]
            pos = previous
    assert geometric_two(result, step, ALPHA) == tape
    return result


def boundary(prefix_values, start, stride, beta, length):
    value = prefix_values[start]
    for v in range(1, length):
        factor = MUL[beta ^ POW[ALPHA][4]][POW[beta][v-1]]
        value ^= MUL[factor][prefix_values[(start+v*stride) % len(prefix_values)]]
    end = (start+length*stride) % len(prefix_values)
    return value ^ MUL[MUL[POW[ALPHA][4]][POW[beta][length-1]]][prefix_values[end]]


def recover(words, supports, decoder, beta, known, stats):
    left = 0
    total = words[0] ^ words[1] ^ words[2] ^ words[3]
    word = total if known else 0
    for half in (2, 1):
        child = words[left]
        if half == 2:
            child ^= words[left+1]
        if child:
            word = child
        else:
            left += half
    assert word == words[left] and (not total or word)
    if word:
        unscaled = MUL[word][POW[beta][(-left) % 15]]
        assert decoder[unscaled] == supports[left]
        stats["recovered leaves"] += 1
        stats["unknown recovered"] += not known
    stats["tree checks"] += 1


def check_queries(tape, positive, decoder, stats):
    size = len(tape)
    starts = {0, 1, size-1, size//2, size//2-1, size//2+1}
    for step in {s % size for s in (0, 1, -1, 3, 5, 17, 19)}:
        orbit = size//gcd(size, step)
        prefix_values = prefix(tape, step)
        stride = 4*step
        inner = geometric_two(geometric_two(tape, step, ALPHA), 2*step, POW[ALPHA][2])
        for beta in range(1, 16):
            double = geometric_two(inner, stride, beta)
            arrays = {1: inner, 2: double, 4: geometric_two(double, 2*stride, POW[beta][2])}
            outer_singular = POW[beta][orbit % 15] == 1
            for length, values in arrays.items():
                lhs = geometric_two(geometric_two(values, step, ALPHA), stride, beta)
                rhs = geometric_two(geometric_two(tape, stride, POW[ALPHA][4]),
                                    length*stride, POW[beta][length])
                assert lhs == rhs
                stats["difference coefficients"] += size
            for start in starts:
                supports, words, unsigned = [], [], []
                for v in range(4):
                    marked, word, wrong = [], 0, 0
                    for i, tag in enumerate(TAGS):
                        index = (start + step*(i+4*v)) % size
                        if tape[index]:
                            marked.append(i)
                            word ^= tag
                        if positive[index]:
                            wrong ^= tag
                    supports.append(tuple(marked))
                    words.append(MUL[POW[beta][v]][word])
                    unsigned.append(MUL[POW[beta][v]][wrong])
                for length, values in arrays.items():
                    for v in range(0, 4, length):
                        pos = (start+stride*v) % size
                        expected = wrong = 0
                        for j in range(v, v+length):
                            expected ^= words[j]
                            wrong ^= unsigned[j]
                        assert MUL[POW[beta][v]][values[pos]] == expected
                        if prefix_values is not None:
                            assert boundary(prefix_values, pos, stride, beta, length) == values[pos]
                            stats["prefix answers"] += 1
                        stats["queries"] += 1
                        stats["zero step"] += step == 0
                        stats["repeated slot"] += orbit < 4*length
                        stats["wrong positive-only"] += wrong != expected
                        stats["inner singular nonzero"] += prefix_values is None and bool(expected)
                        stats["outer singular nonzero"] += outer_singular and bool(expected)
                if all(len(s) <= 2 for s in supports):
                    if words[0] ^ words[1] ^ words[2] ^ words[3]:
                        recover(words, supports, decoder, beta, True, stats)
                    recover(words[:3]+[0], supports[:3]+[()], decoder, beta, False, stats)


def field_windows():
    decoder = Decoder(8, signed=True)
    field = decoder.field
    alpha = field.alpha
    assert field.power(alpha, 65536) == field.inverse(alpha)
    checks = 0
    for start in (0, 32764, 65528):
        tags = [field.power(alpha, start+i) for i in range(8)]
        for beta in (1, 2, 0x12345678, field.inverse(alpha)):
            for v, support in ((0, (0,)), (1, (0, 7)), (62, (1, 6)), (63, (7,))):
                value = 0
                for i in support:
                    value ^= tags[i]
                weighted = field.mul(field.power(beta, v), value)
                factor = field.mul(field.power(beta, -v), field.power(alpha, -start-4))
                assert decoder.decode(field.mul(weighted, factor)) == support
                checks += 1
    print("production field subset checks", checks)


if __name__ == "__main__":
    assert len(set(POW[ALPHA][:5])) == 5 and POW[ALPHA][5] == 1
    assert all(POW[b][15] == 1 for b in range(1, 16))
    pair_table = {0: ()}
    for i, tag in enumerate(TAGS):
        pair_table[tag] = (i,)
    for i, j in combinations(range(4), 2):
        pair_table[TAGS[i] ^ TAGS[j]] = (i, j)
    assert len(pair_table) == 11
    counts = Counter()
    bits = euler_power(1 << 19)
    for parameters in ((4, 1, 31), (5, 1, 61), (5, 7, 7), (4, 1, 25), (4, 1, 323)):
        full, positive_only = signed_tape(*parameters, bits, counts)
        check_queries(full, positive_only, pair_table, counts)
    assert counts["wrong positive-only"] and counts["inner singular nonzero"]
    assert counts["outer singular nonzero"] and counts["unknown recovered"]
    print("cyclic checks", dict(counts))
    field_windows()
