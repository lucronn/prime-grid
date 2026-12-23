"""Certified theta evaluations for a packed set of Gaussian search rows."""

from collections import Counter
from dataclasses import dataclass
from math import isqrt
from time import process_time

from flint import acb, arb, ctx

from prime_norm_window_turns import H, WIDTHS, constant, positive, proof, trial


@dataclass(frozen=True)
class Row:
    start: int
    step: int
    degree: int

    @property
    def width(self):
        return 2**self.degree-1

    @property
    def last(self):
        return self.start+(self.width-1)*self.step


def word(rows, bits):
    """Independent coefficient list, for small controls only."""
    result = []
    offset = 0
    for row in rows:
        for index in range(1, row.width+1):
            weight = 1
            for bit in range(row.degree):
                if index >> bit & 1:
                    weight += 1 << (bits*(1+bit))
            result.append((row.start+(index-1)*row.step, weight << offset))
        offset += bits*(row.degree+1)
    return result


def geometric(row, power, bits):
    """Sum all binary address digits at once by the product rule."""
    y = power(-row.step)
    total = acb(1)
    weighted = acb(0)
    for bit in range(row.degree):
        weighted = weighted*(1+y) + (1 << (bits*(1+bit)))*y*total
        total *= 1+y
        y *= y
    return power(row.step-row.start)*(total-1+weighted)


def packet(rows, bits, power):
    value = acb(0)
    for row in reversed(rows):
        value = value*(1 << (bits*(row.degree+1))) + geometric(row, power, bits)
    return value


def integrand(rows, bits, tau):
    theta = acb(0).modular_theta(tau)[2]
    return theta**2*packet(rows, bits, lambda n: (n*tau).exp_pi_i())


def reduce_point(real, imag, length):
    """Track theta_3 squared while reducing (real + i imag)/length exactly."""
    # Numerator and denominator are Gaussian integers, initially tau and one
    # in units of 1/length. Translation and inversion preserve the determinant.
    top, a = real, 1
    bottom, c = length, 0
    kind, phase = 3, 0
    while bottom:
        shift = (2*top+bottom)//(2*bottom)
        if (a-shift*c)**2*imag > length:
            break
        top -= shift*bottom
        a -= shift*c
        if kind == 2:
            phase += shift
        elif shift % 2:
            kind = 7-kind
        top, bottom = -bottom, top
        a, c = -c, a
        kind = 6-kind
        phase += 1
    norm = bottom**2+(c*imag)**2
    assert a*bottom-c*top == length
    assert norm < 5*length*imag
    numerator = (top*bottom+a*c*imag**2) % (4*norm)
    return numerator, length*imag, norm, bottom, c*imag, kind, phase % 4


def reduced_square(point, length):
    x, y, den, u, v, kind, phase = point
    tau = acb(arb(x)/den, arb(y)/den)
    theta = acb(0).modular_theta(tau)[kind-1]
    return acb(0, 1)**phase*length/acb(u, v)*theta**2


def fast_point(rows, bits, real, imag, length, point):
    def power(n):
        return acb(arb((n*real) % (2*length))/length, arb(n*imag)/length).exp_pi_i()

    return reduced_square(point, length)*packet(rows, bits, power)


def rounded(rows, bits, length, damping, precision):
    """Return the unique nearest integer if the ball certifies it."""
    with ctx.workprec(precision):
        height = arb(2).log()*damping/(length*arb.pi())
        total = acb(0)
        for j in range(length//2+1):
            tau = acb(arb(2*j)/length, height)
            part = integrand(rows, bits, tau)
            if j == 0 or 2*j == length:
                total += part
            else:
                total += 2*part.real
        mean = total/length
        assert mean.imag.contains(0)
        floor = (mean.real+arb(1)/2).floor().unique_fmpz()
        if floor is None or not abs(mean.real-floor) < arb(1)/4:
            return None
        return int(floor)


def count_signed(limit):
    """Full integer square histogram including the origin."""
    counts = [0]*(limit+1)
    for u in range(-isqrt(limit), isqrt(limit)+1):
        v_max = isqrt(limit-u*u)
        for v in range(-v_max, v_max+1):
            counts[u*u+v*v] += 1
    return counts


def select(rows, packed, bits):
    index = 0
    for i, row in enumerate(rows):
        flag = packed & 1
        packed >>= bits
        index = sum(((packed >> (bits*k)) & 1) << k for k in range(row.degree))
        if flag or i == len(rows)-1:
            if index:
                return i, row.start+(index-1)*row.step
            return i, None
        packed >>= bits*row.degree
    raise AssertionError("empty panel")


def contour_test():
    stats = Counter()
    for scale in (0, 1, 2):
        rows = (Row(13+24*scale, 24, 3), Row(37, 48, 2), Row(61, 24, 2))
        bits = 6
        size = bits*sum(row.degree+1 for row in rows)
        max_label = max(row.last for row in rows)
        labels = word(rows, bits)
        direct = count_signed(max_label)
        expected = sum(positive(n, 4)*w for n, w in labels)
        assert all(8*positive(n, 4) == direct[n] for n, w in labels)
        assert all(sum(positive(row.start+j*row.step, 4)
                       for j in range(row.width)) < 2**bits for row in rows)
        for length in (1, 3, 8, 13, 24, 37, 64, 131, 257):
            damping = size + max(max_label, length).bit_length() + len(labels).bit_length()+6
            precision = (damping*max_label+length-1)//length+size+112
            answer = rounded(rows, bits, length, damping, precision)
            assert answer is not None
            whole = 0
            for n, w in labels:
                for k in range(n//length+1):
                    m = n-k*length
                    whole += (w*direct[m]) << (k*damping)
                    stats["origins"] += m == 0
                    stats["nonzero lower terms"] += k > 0 and direct[m] > 0
            assert answer == whole
            extracted = answer % (1 << (size+3))
            assert extracted == 8*expected
            assert select(rows, extracted//8, bits) == select(rows, expected, bits)
            stats["nodes"] += length
            stats["theta calls"] += length//2+1
            stats["panels"] += 1
            low = rounded(rows, bits, length, damping, max(64, precision//3))
            stats["precision unresolved"] += low is None
            assert low is None or low == answer
            weak = rounded(rows, bits, length, 4, 4*max_label//length+size+140)
            stats["weak damping"] += weak is None or weak % (1 << (size+3)) != 8*expected
            stats["wrong division"] += (answer//8) % (1 << damping) != expected
    assert all(stats[k] for k in ("origins", "precision unresolved", "weak damping", "wrong division"))
    print("contour", dict(stats))


def packed_paths():
    """Full shifted rows at reduced proof depth, including rejected proposals."""
    depth = 5
    m = 56*3**depth
    c = constant(3**depth, 7)
    stats = Counter()
    for seed in range(140):
        rows = tuple(Row(c+m*((seed*mult+mult**2)%43+40), m*(1+seed%3), d)
                     for mult, d in zip((1, 5, 11), (3, 2, 2)))
        raw = []
        counts = {}
        for row in rows:
            xor_index = flag = total = 0
            for j in range(row.width):
                n = row.start+row.step*j
                count = positive(n, 4)
                counts[n] = count
                total += count
                if count % 2:
                    xor_index ^= j+1
                    flag ^= 1
                stats["slots"] += 1
            assert total < 64
            raw.append((flag, xor_index))
        chosen = next((i for i in range(2) if raw[i][0]), 2)
        pos = raw[chosen][1]
        expected = rows[chosen].start+rows[chosen].step*(pos-1) if pos else None
        for bits in (1, 6):
            code = sum(counts[n]*w for n, w in word(rows, bits))
            actual = select(rows, code, bits)
            if bits == 1:
                stats["carry errors"] += actual != (chosen, expected)
            else:
                assert actual == (chosen, expected)
        stats["chose "+str(chosen)] += 1
        if expected is not None:
            result = proof(expected, depth)
            assert result == trial(expected)
            stats["proved" if result else "rejected"] += 1
        else:
            stats["empty"] += 1
    assert all(stats[k] for k in ("carry errors", "proved", "rejected", "empty",
                                  "chose 0", "chose 1", "chose 2"))
    print("paths", dict(stats))


def modular_tests():
    stats = Counter()
    rows = (Row(13, 24, 3), Row(37, 24, 2))
    with ctx.workprec(384):
        for length in (7, 16, 25, 32, 43, 64, 128, 256):
            for imag in (1, 2, 5, 16):
                for real in range(0, 2*length, 2):
                    tau = acb(arb(real)/length, arb(imag)/length)
                    point = reduce_point(real, imag, length)
                    got = reduced_square(point, length)
                    ref = acb(0).modular_theta(tau)[2]**2
                    assert got.overlaps(ref)
                    stats["theta "+str(point[-2])] += 1
                    if point[-1]:
                        stats["phase errors"] += not (got/acb(0, 1)**point[-1]).overlaps(ref)
                    if length <= 43:
                        exact = ref*sum(w*(-n*tau).exp_pi_i() for n, w in word(rows, 6))
                        assert fast_point(rows, 6, real, imag, length, point).overlaps(exact)
                        stats["packets"] += 1
    assert all(stats[k] for k in ("theta 2", "theta 3", "theta 4", "phase errors"))
    print("modular", dict(stats))


def integer_height_panels():
    """Recover whole packets directly on rational points of the upper half-plane."""
    stats = Counter()
    bits = 6
    with ctx.workprec(384):
        for start in (13, 37, 61):
            rows = (Row(start, 24, 3), Row(37, 48, 2), Row(61, 24, 2))
            expected = sum(positive(n, 4)*weight for n, weight in word(rows, bits))
            for length in (256, 351, 512):
                total = acb(0)
                for real in range(0, 2*length, 2):
                    point = reduce_point(real, 24, length)
                    total += fast_point(rows, bits, real, 24, length, point)
                    stats["samples"] += 1
                answer = total/(8*length)
                assert answer.imag.contains(0) and abs(answer.real-expected) < arb(1)/4
                assert (answer.real+arb(1)/2).floor().unique_fmpz() == expected
                stats["panels"] += 1
    print("integer height", dict(stats))


def scaling():
    """Single modular nodes, measured without creating the long operand lists."""
    bits = 90
    size = bits*sum(n.bit_length()+1 for n in WIDTHS)
    assert size == 6030
    for height in (64, 256, 1024, 4096, 16384):
        length = 1 << height
        y = 1 << (height-18)
        imag = 8192
        real = isqrt(2*length*length) - length
        real -= real % 2
        rows = [Row(y+13, y//n, n.bit_length()) for n in WIDTHS]
        start = process_time()
        point = reduce_point(real, imag, length)
        precision = height//2+size+320
        with ctx.workprec(precision):
            result = fast_point(rows, bits, real, imag, length, point)
            assert result.real.rad() < arb(2)**-20 and result.imag.rad() < arb(2)**-20
        split = process_time()
        with ctx.workprec(3*height+size+400):
            tau = acb(arb(real)/length, arb(imag)/length)
            full = integrand(rows, bits, tau)
            assert full.overlaps(result)
            assert full.real.rad() < arb(2)**-20 and full.imag.rad() < arb(2)**-20
        print("node bits", height, "precision", precision,
              "reduced", round(split-start, 5), "direct", round(process_time()-split, 5))


def physical():
    size = sum(n.bit_length()+1 for n in WIDTHS)*90
    assert size == 6030 and sum(WIDTHS) < 2**23
    assert H+size+32 == 332_198_902
    assert (H-30)-1-67 == 332_192_742
    assert size+140+67 <= 6300
    assert 23+5-90 == -62
    assert 23+6+30+3+3-140 < -70
    assert 4*2**27 > H+size+32
    print("packed bits", size, "single-visit deterministic damping", H+size+32)


if __name__ == "__main__":
    contour_test()
    packed_paths()
    modular_tests()
    integer_height_panels()
    scaling()
    physical()
