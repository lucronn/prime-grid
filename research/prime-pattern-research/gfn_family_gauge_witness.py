"""Construct a signed overflow at the inverse d14 boundary from centered inputs."""
from gfn_family_gauge import LIMIT, PRIMES, R, center, finish, leaf, nonsquare


def root(q, depth, index):
    power = int(f"{index:0{depth}b}"[::-1], 2)
    return pow(nonsquare(q), (2 * power + 1) * ((q - 1) >> (depth + 2)), q)


def product(q, w, x, rounded=False):
    w = center(w, q)
    t = (R * w + q // 2) // q
    return x * w - q * ((x * t + (LIMIT if rounded else 0)) // R)


def residue_sign(q, w):
    return 1 if center(w * R, q) > 0 else -1


def endpoints(q, index, sign):
    """Return high-stripe values near the requested end and their raw finishes."""
    w = root(q, 17, index)
    end = q // 2 + 14 * (q // 2) ** 2 // R - 2
    scale = sign * residue_sign(q, w)
    values = []
    for s in range(end, end - 4096, -1):
        word = scale * s
        values.append((product(q, w, word), word))
    values.sort(reverse=sign > 0)
    return values[:72]


def attainable(q, index, sign):
    w = pow(root(q, 16, index), -1, q)
    direction = sign * residue_sign(q, w)
    left = endpoints(q, 2 * index, direction)
    right = endpoints(q, 2 * index + 1, -direction)
    pool = [(product(q, w, x - y), u, v) for x, u in left for y, v in right]
    pool.sort(reverse=sign > 0)
    return pool[:96]


def construct(q, index, wanted):
    """Choose eight products in row 7. They never touch a wrap product."""
    h = q // 2
    correction = -LIMIT if wanted > 0 else LIMIT - 2
    difference = R * wanted + q * correction
    assert finish(difference, q) == wanted and difference % 2 == 0
    total = abs(difference) // 2
    assert 6 * h * h <= total <= 7 * h * h
    a, b = divmod(total - 6 * h * h, h)
    products = [(h, h)] * 6 + [(h, a), (1, b)]
    children = [[0] * 8, [0] * 8]
    for j, (x, y) in enumerate(products):
        branch, k = divmod(j, 4)
        children[branch][k] = x
        children[branch][7 - k] = y if (branch == 0) == (difference > 0) else -y
    w = root(q, 17, index)
    low = [center((x + y) * pow(2, -1, q), q) for x, y in zip(*children, strict=True)]
    high = [center((x - y) * pow(2 * w, -1, q), q) for x, y in zip(*children, strict=True)]
    data = low + high
    actual = leaf(data, w, q)[15]
    assert actual == product(q, w, wanted)
    return data


def replay(q, group, inputs):
    deep = 8 * group
    high = [leaf(x, root(q, 17, deep + j), q)[15] for j, x in enumerate(inputs)]
    vv = []
    for j in range(4):
        w = pow(root(q, 16, 4 * group + j), -1, q)
        delta = high[2 * j] - high[2 * j + 1]
        assert -LIMIT <= delta < LIMIT
        vv.append(product(q, w, delta))
    a, b, c, d = vv
    first = c + d - q
    second = product(q, pow(root(q, 15, 2 * group), -1, q), a - b, True)
    assert max(map(abs, (a, b, c, d, first, second, a - b))) < LIMIT
    return high, vv, first, second


def witness(q, group):
    # Plain arm of the odd d15 sibling, weighted arm of the even sibling.
    j = 4 * group
    w = pow(root(q, 15, 2 * group), -1, q)
    sign = residue_sign(q, w)
    third = attainable(q, j + 2, 1)[0]
    fourth = attainable(q, j + 3, 1)[0]
    left = attainable(q, j, sign)
    right = attainable(q, j + 1, -sign)
    _, first, second = max((product(q, w, a[0] - b[0], True), a, b) for a in left for b in right)
    words = [v for item in (first, second, third, fourth) for v in item[1:]]
    inputs = [construct(q, 8 * group + i, value) for i, value in enumerate(words)]
    high, vv, x, y = replay(q, group, inputs)
    print("q, group, raw d17 finishes", q, group, words)
    print("d17, d16, d15", high, vv, x, y)
    print("sum, difference", x + y, x - y)
    assert max(x + y, x - y) >= LIMIT
    assert (max(x + y, x - y) - R) % q != max(x + y, x - y) % q
    return inputs


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    witness(PRIMES[0], 11648)

