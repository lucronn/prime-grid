"""Can a prime counter read the two ends of the raw product?"""
from collections import Counter
from hashlib import sha256
from math import prod
from time import process_time

from flint import ctx, fmpz, nmod_mat

from grid_gaussian_bitmap import inverse_window
from grid_gaussian_scalar import Layout, decode, read_count, sparse_gcd


def mask(columns, positive, negative):
    result = [0] * columns
    for i in positive:
        result[i] += 1
    for i in negative:
        result[i] -= 1
    assert sum(result) == 0 and min(result) == -1 and max(result) == 1
    return result


def weight(vector):
    return sum(x << i for i, x in enumerate(vector))


def mask_changes():
    """Yield a parity, two exchangeable masks and the opposite parity's mask."""
    for step in (2, 3):
        for i in range(232-step):
            j = i + step
            odd = mask(256, [i], [j])
            even = mask(256, [i, i+24], [j, j+24])
            # Replace 2^i by 2^(i+1)-2^i on both sides of a difference.
            yield 1, odd, mask(256, [i+1, j], [j+1, i]), even
            yield 0, even, mask(256, [i+1, j, i+24], [j+1, i, j+24]), odd
            if j < 231:
                yield 0, even, mask(256, [i, i+25, j+24], [j, j+25, i+24]), odd

    # Offset a high digit by a run of consecutive bits before multiplying by c.
    for j in range(232, 255):
        m = j-230
        low, high = list(range(m)), list(range(230, j))
        odd = mask(256, low+[j], high+[64])
        changed = mask(256, low+[j+1, 64], high+[j, 65])
        even = mask(256, [230, m, 254, m+24], [64, 0, 88, 24])
        yield 1, odd, changed, even


def full_certificate():
    shape = Layout(15, 256, 24, 328)
    s = 235_387_244
    top = 332_192_400
    w = fmpz.primorial_ui(1 << 26) // 6
    assert s + w.bit_length() == 332_192_812
    assert shape.seeds[0] > 1 << 25 and shape.width < s
    low = s + shape.count_bits + 1 + shape.digit_bits*(shape.rows-2)
    print("Trailing bits, informative window, omitted bits of original decoder",
          low, low-s, shape.width-(low-s))

    changes = [[], []]
    max_columns = 0
    for parity, initial, alternate, other in mask_changes():
        assert weight(initial) == weight(alternate)
        even, odd = (other, initial) if parity else (initial, other)
        assert weight(even) == shape.correction * weight(odd)
        support = sum(any(pair) for pair in zip(initial, alternate, other))
        max_columns = max(max_columns, support)
        changes[parity].append([a-b for a, b in zip(initial, alternate)])
    ranks = [nmod_mat(matrix, 65537).rank() for matrix in changes]
    print("Changes per parity, modular ranks, maximum columns",
          list(map(len, changes)), ranks, max_columns)
    assert ranks == [254, 254]

    # Switch a common label in each of many disjoint pairs (h,t),(h,t+1).
    # Here t is even and has even popcount. The ratio of leading terms is odd.
    steps = 950_000
    eligible = sum(t.bit_count() % 2 == 0 for t in range(0, shape.rows, 2))
    assert (shape.columns - max_columns)*eligible >= steps
    run = shape.correction * shape.multiplier(1)
    b = run.bit_length() - 1
    assert b == 352 and run % 2 == 1
    assert top + b + 1 < 332_192_830
    assert steps*(b-1) > top
    print("Leading bits and forced valuation of the first mantissa", top, steps*(b-1))
    # This pair hides a change of input flags exactly one bit before recovery.
    odd = mask(256, [232], [231])
    even = mask(256, [255, 233], [232, 231])
    assert weight(even) == shape.correction * weight(odd)
    assert weight(odd) == 1 << 231
    assert 1 + shape.count_bits + 231 == 256
    recover_inputs(shape, w)


def recover_inputs(shape, w):
    """With 232 more bits and the same margins, reconstruct the input selection."""
    j = shape.rows-2
    c = shape.correction
    base = 3 << 24
    masks = [int.from_bytes(sha256(t.to_bytes(2, "little")).digest(), "little")
             for t in range(shape.rows)]
    weighted = [shape.weight(t)*(base*b + b.bit_count()) for t, b in enumerate(masks)]
    # The signed total is a linear combination of the given column margins.
    signed = sum((-1)**t.bit_count()*v for t, v in enumerate(weighted))
    nj, nl = masks[j].bit_count(), masks[j+1].bit_count()
    parts = list(map(fmpz, weighted))
    for i in range(shape.r):
        parts = [a+b+(b << (shape.digit_bits << i)) for a, b in zip(parts[::2], parts[1::2])]
    end = shape.digit_bits*j
    width = end+257
    modulus = fmpz(1) << width
    window = (w % modulus)*parts[0] % modulus

    # From here use only the observed bits and three margin statistics.
    known = window * inverse_window(w, width) % modulus
    small = known % (fmpz(1) << end)
    digits = int(small).to_bytes(end//8, "little")
    step = shape.digit_bits//8
    for m in range(j):
        x = int.from_bytes(digits[m*step:(m+1)*step], "little")
        signed -= (-2)**m.bit_count()*x
    difference, rem = divmod(signed, (-2)**(shape.r-1))
    assert rem == 0
    delta, rem = divmod(difference - nj + c*nl, base)
    assert rem == 0
    short_sum = (int(known >> end) - nj - c*nl) >> 24
    short_sum = short_sum*pow(3, -1, 1 << 233) % (1 << 233)
    assert (short_sum+delta) % 2 == 0
    bj = ((short_sum+delta)//2) % (1 << 232)
    bj += ((delta-bj)*pow(1 << 232, -1, c) % c) << 232
    bl, rem = divmod(bj-delta, c)
    assert rem == 0 and bj.bit_count() == nj and bl.bit_count() == nl
    last = c*(base*bl+nl)
    penultimate = base*bj+nj+last
    recovered = small + (fmpz(penultimate) << end) + (fmpz(last) << (end+shape.digit_bits))
    assert decode(recovered, shape, fmpz(1)) == masks
    print("Recovered input flags, informative bits, omitted bits, supplied set bits",
          shape.rows*shape.columns, width, shape.width-width, sum(b.bit_count() for b in masks))


def experiment(change):
    """Materialize two subsets with identical observations and different counts."""
    shape = Layout(4, 12, 8, 40)
    w = fmpz.primorial_ui(19) // 6
    s = 803
    low = s + shape.count_bits + 1 + (shape.rows-2)*shape.digit_bits
    top = 800
    assert w * shape.common * shape.multiplier(shape.rows-1) < 1 << s
    even = mask(shape.columns, [0, 8], [2, 10])
    odd = mask(shape.columns, [0], [2])
    alternate = mask(shape.columns, [1, 2], [3, 0])
    assert weight(even) == shape.correction * weight(odd)
    assert weight(odd) == weight(alternate)
    sides = {1: [], -1: []}
    for t in range(shape.rows):
        sign = 1 if t % 2 == 0 else -1
        if t.bit_count() % 2:
            sign *= -1
            active = alternate if change and t in (1, 2) else odd
        else:
            active = even
        for h, digit in enumerate(active):
            if digit:
                sides[digit * sign].append((h, t))

    left, right = sides[1], sides[-1]
    assert Counter(t for h, t in left) == Counter(t for h, t in right)
    left_columns = Counter((h, t.bit_count() % 2) for h, t in left)
    assert left_columns == Counter((h, t.bit_count() % 2) for h, t in right)
    assert not set(left).intersection(right)
    labels = {(h, t): 1 + (w << s) * shape.seeds[h] * shape.weight(t) * shape.multiplier(t)
              for h, t in left + right}
    assert all(n % 12 == 5 and n < 1 << (2*s) for n in labels.values())
    hits = {idx for idx, n in labels.items() if n.is_prime()}
    assert hits == {idx for idx, n in labels.items() if pow(fmpz(3), n//2, n) == n-1}
    print("Prime positions from two checks", sorted(hits))
    assert hits == {(0, 2)}

    answers = []
    products = []
    for subset in (left, right):
        ns = [labels[idx] for idx in subset]
        products.append(prod(ns))
        d = sparse_gcd(shape, s, w, ns)
        assert d == prod(labels[idx] for idx in subset if idx in hits)
        answers.append(read_count(d >> s, w, shape.count_bits))
    a, b = products
    bits = a.bit_length()
    assert bits == b.bit_length()
    assert a >> (bits-top) == b >> (bits-top)
    assert (a-b) % (w << low) == 0
    assert answers == ([1, 0] if change else [0, 1])
    print("Labels per side, product bits, common leading bits, common trailing bits, counts",
          len(left), bits, bits-(a ^ b).bit_length(), ((a-b) & (b-a)).bit_length()-1, answers)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    ctx.threads = 1
    begin = process_time()
    experiment(False)
    experiment(True)
    full_certificate()
    print("CPU seconds", round(process_time()-begin, 4))
