"""Signed mixed differences and the common high-word shift certificate."""

from fractions import Fraction as F
from itertools import product
from math import comb


def horizontal(w):
    return 12*w*w+7*w


def euler(h):
    return h*(3*h+1)//2


def power_sum(indices):
    row = 0
    for i in indices:
        row ^= 1 << i
    return row


def order(row, length):
    """Multiplicity at one, capped at the cyclic length."""
    if not row:
        return length
    result = 0
    while length > 1:
        length //= 2
        low, high = row & ((1 << length)-1), row >> length
        if low == high:
            row = low
            result += length
        else:
            row = low ^ high
    return result


def shift(row, amount, length):
    amount %= length
    return (row >> amount) ^ ((row & ((1 << amount)-1)) << (length-amount))


def difference(row, degree, length):
    while degree:
        bit = degree & -degree
        row ^= shift(row, bit, length)
        degree -= bit
    return row


def signed_checks():
    permutations = broken = projections = wrong_end = 0
    for r in (4, 6, 8):
        t = 2**r
        length = 4*t*t
        origin = (1-t)//3
        ys = [euler(h) for h in range(origin, origin+t)]
        assert sorted(y % t for y in ys) == list(range(t))
        broken += len({euler(h) % t for h in range(origin+1, origin+t+1)}) != t
        assert order(power_sum(ys), length) == t-1
        assert (sum(ys)-t*(t-1)//2)//t % 2 == 1
        permutations += 1
        for move in (0, 1):
            xs = [horizontal(w) for w in range(move-t//2, move+t//2)]
            assert sorted(x % t for x in xs) == list(range(t))
            assert order(power_sum(xs), length) == t-1
            assert (sum(xs)-t*(t-1)//2)//t % 2 == 1-move
            assert min(xs+ys) >= 0 and max(xs)+max(ys) < length
            permutations += 1
            pair = 0
            column = power_sum(ys)
            for x in xs:
                pair ^= column << x
            assert order(pair, length) == 2*t-2
            for depth in range(2, r+1):
                size = 2**depth
                rows = [0]*size
                for x in xs:
                    for y in ys:
                        high, low = divmod(x+y, size)
                        rows[low] ^= 1 << high
                for c, row in enumerate(rows):
                    lead = order(row, length//size)
                    assert lead >= 2*t//size-1
                    assert (lead == 2*t//size-1) == (c % 2 == move)
                    projections += 1
                    wrong_end += (c == size//2-1 and move == 0 and lead > 2*t//size-1)
    assert broken and wrong_end
    print("permutations, broken starts, sections, wrong endpoints",
          permutations, broken, projections, wrong_end)


def paired_checks():
    t = 256
    period = t*t//512
    ys = [euler(h) for h in range((1-t)//3, (1-t)//3+t)]
    xs = [horizontal(w) for w in range(1-t//2, 1+t//2)]
    norms = [2*x*x+x+9*v*v-2*v for x in range(-t//8, t//8)
             for v in range(-t//8, t//8)]
    checked = replies = hits = carry_errors = extra = 0
    for size in (4, 8, 16):
        length = 4*t*t//size
        c = size//2-1
        base = pow(9, -1, size)*c % size
        pi = period//(2*size)
        proper = broken = 0
        for x in xs:
            for y in ys:
                if (x+y) % size != c:
                    continue
                proper ^= 1 << ((x+y)//size)
                broken ^= 1 << (x//size+y//size)
        for odd in (1, 3):
            for mask in range(1, 16):
                chosen = [i for i in range(4) if mask >> i & 1]
                row = 0
                for i in chosen:
                    for d in range(4):
                        row ^= shift(proper, 9*(odd*i+pi*d), length)
                expected = 2*t//size-1+order(mask, 4)+3*pi
                assert order(row, length) == expected
                # Mix four independently translated copies before checking order.
                offsets = (0, 1, 7, 11)
                joint = 0
                for h in offsets:
                    joint ^= shift(row, 9*odd*h, length)
                assert order(joint, length) == expected+order(power_sum(offsets), 16)
                checked += 1
                if mask == 15:
                    direct_difference = proper
                    for delta in (9*odd, 18*odd, 9*pi, 18*pi):
                        direct_difference ^= shift(direct_difference, delta, length)
                    assert direct_difference == row
                if mask in (5, 10, 3, 12, 15):
                    for bands, shifts in product((5, 10, 3, 12, 15), (1, 3, 7, 15)):
                        combined = 0
                        for i, d, u in product(chosen, range(4), range(4)):
                            if (bands >> d & 1) and (shifts >> u & 1):
                                shift_size = 9*(odd*i+pi*d+2*size*odd*u)
                                combined ^= shift(proper, shift_size, length)
                        predicted = (2*t//size-1+order(mask, 4)+pi*order(bands, 4)
                                     +2*size*order(shifts, 4))
                        assert order(combined, length) == predicted
                        extra += 1
                for h in range(4):
                    first = base+size*h
                    offset = (9*first-c)//size
                    exact = wrong = 0
                    for i in chosen:
                        for d in range(4):
                            target = 2*first+2*size*odd*i+period*d
                            assert 9*target < t*t//8
                            count = norms.count(target)
                            hits += count
                            exact ^= count % 2
                            wrong ^= broken >> ((9*target//2-c)//size) & 1
                    assert row >> offset & 1 == exact
                    replies += 1
                    carry_errors += wrong != exact
    assert carry_errors and hits
    print("mixed orders, extra masks, replies, hits, carry errors",
          checked, extra, replies, hits, carry_errors)


def cyclic_rank_checks():
    cases = 0
    for length in (2, 4, 8):
        for row in range(1 << length):
            basis = {}
            for i in range(length):
                shifted = shift(row, i, length)
                while shifted:
                    pivot = shifted.bit_length()-1
                    if pivot not in basis:
                        basis[pivot] = shifted
                        break
                    shifted ^= basis[pivot]
            assert len(basis) == length-order(row, length)
            assert shift(row, 1, length) ^ shift(row, length+1, length) == 0
            cases += 1
    print("cyclic shift ranks", cases)


def edge_checks():
    checked = masks = wraps = errors = 0
    for length in (64, 128, 256):
        n = 8
        # Deliberately nonperiodic slot data beyond the final valid start.
        data = [int((19*i*i+17*i+11) % 41 < 17) for i in range(length+n)]
        for mask in (1, 3, 7, 85, 137, 255):
            indices = {i for i in range(n) if mask >> i & 1}
            row = power_sum(z for z in range(length) if sum(data[z+i] for i in indices) % 2)
            for copies in (2, 4, 8):
                stride = length//copies
                for step in (1, 2, 4):
                    degree = length-stride+step
                    edges = indices ^ {step+i for i in indices}
                    if mask == 255:
                        assert edges == set(range(step)) | set(range(n, n+step))
                    deriv = difference(row, degree, length)
                    for z in range(length):
                        a = z % stride
                        explicit = sum((row >> ((z+j) % length)) & 1
                                       for j in range(length) if j & degree == j) % 2
                        assert explicit == (deriv >> z & 1)
                        shifted = sum(data[a+q*stride+i] for q in range(copies)
                                      for i in edges if a+q*stride+i < len(data)) % 2
                        if a+step < stride:
                            assert explicit == shifted
                            checked += 1
                        else:
                            wraps += 1
                            errors += explicit != shifted
                    low = power_sum(j for j in range(length) if comb(j, degree-1) % 2)
                    boundary = power_sum(j for j in range(length) if comb(j, degree) % 2)
                    assert not difference(low, degree, length)
                    assert difference(boundary, degree, length) == (1 << length)-1
                    masks += 1
    assert errors
    print("edge points, degree tests, wraps, failed uncorrected", checked, masks, wraps, errors)


def physical():
    r, a = 166096404, 110730963
    assert 2*r+3-a == 221461848 and 2*r-18-a == 221461827
    assert 1+r-(a-1) == 55365443
    assert 221229713-(49000000-116054) == 172345767
    mu_low, mu_high = F(".0175689"), F(".0175691")
    denominator = F(".03240017066179")*(2*r+1)
    assert mu_low*denominator*F(".693147180559945310") < 4*32768
    assert mu_high*denominator*F(".693147180559945309") > 4*32768
    for copies, step in ((4096, 8), (32768, 1)):
        assert copies*step == 32768
        assert F("12.05153")+F("7.382")/copies < F("12.054")
        x = 2*mu_low
        upper = 2*mu_high
        tolerance = F(1, 10**6) + F(1, 2**23)
        p = x*(1-tolerance)-F("12.054")*upper**2 - F(1, 2**100)
        assert upper*(1+tolerance)+F(1, 2**100) < F(1, 2)
        parity = (1-(1-2*p)**24)/2
        disagreement = parity/(2*copies)
        print("copies, step, quartet, parity, disagreement",
              copies, step, float(p), float(parity), float(disagreement))
        assert parity > F(".31")
        if copies == 4096:
            assert disagreement > F(".00003")


if __name__ == "__main__":
    signed_checks()
    paired_checks()
    cyclic_rank_checks()
    edge_checks()
    physical()
