"""Check both physical half-warps against a direct signed negacyclic square."""

from functools import cache
from itertools import combinations
from random import Random


@cache
def roots(n, q):
    z = next(x for x in range(2, q) if pow(x, n, q) == q-1)
    table = [1]
    while len(table) < n:
        factor = pow(z, n//(2*len(table)), q)
        table.extend([factor*x % q for x in table])
    return table


def convolution(x, q):
    y = [0]*len(x)
    nonzero = [(i, v) for i, v in enumerate(x) if v]
    for i, a in nonzero:
        for j, b in nonzero:
            if i+j < len(x):
                y[i+j] += a*b
            else:
                y[i+j-len(x)] -= a*b
    return [v % q for v in y]


@cache
def schedule(n, q, h, inverse, mutation):
    layers = []
    for depth in range(4):
        groups = 1 << depth
        distance = 8 >> depth
        for g in range(groups):
            index = (2+h)*groups + g
            w = roots(n, q)[index]
            swap = bool(g & 1)
            reverse = bool(g & 2)
            if inverse:
                flip = h and depth != 1
                if mutation == "phase" and depth == 2:
                    flip = False
                oriented = swap ^ bool(flip)
                weight = w if oriented else pow(w, -1, q)
                if depth >= 2 and not swap:
                    weight = -weight
            else:
                node = h*groups + g
                parent = ((node >> 1) & 1) ^ (h and depth == 3)
                weight = pow(w, -1, q) if parent else w
                if reverse:
                    weight = -weight
            for a in range(2*g*distance, (2*g+1)*distance):
                layers.append((a, a+distance, weight, reverse, swap, depth < 2))
    return layers[::-1] if inverse else layers


def square(x, q, mutation=None):
    n = len(x)
    stride = n//32
    powers = roots(n, q)
    w = powers[1]
    blocks = []
    for t in range(stride):
        registers = []
        for h in (0, 1):
            mask = 0 if mutation == "load" else 2*h
            lane = [x[(2*(i ^ mask)+h)*stride+t] for i in range(16)]
            r = w if mutation == "split" or h == 0 else -w
            for i in range(8):
                a, b = lane[i], lane[i+8]
                lane[i], lane[i+8] = a+r*b, a-r*b
            registers.append(lane)
        for h in (0, 1):
            y = [0]*16
            for k in range(8):
                y[2*k] = registers[h][k]
                peer = h if mutation == "peer" else 1-h
                y[2*k+1] = registers[peer][8+(k ^ 2)]
            for i, j, weight, reverse, _, _ in schedule(n, q, h, False, mutation):
                a, b = y[i], y[j]
                if reverse:
                    y[i], y[j] = (b-weight*a) % q, (-b-weight*a) % q
                else:
                    y[i], y[j] = (a+weight*b) % q, (a-weight*b) % q
            blocks.append(y)

    # A final parent swap requires opposite reciprocal factors on the two
    # child squares. At length 64 realize this by the next physical split.
    for g in range(32):
        h, j = divmod(g, 16)
        if n == 32:
            v = blocks[h][j]**2
            if ((g >> 1) & 1) ^ h:
                r = powers[16+g//2]
                v *= pow(-r if g & 1 else r, -1, q)
            blocks[h][j] = v % q
        else:
            assert n == 64
            r = powers[32+g]
            parent = ((g >> 1) & 1) ^ h
            address = parent if mutation != "boundary" else (g >> 1) & 1
            a, b = blocks[h+2*address][j], blocks[h+2*(1-address)][j]
            b *= pow(r, -1, q) if parent else r
            left, right = (a+b)**2, (a-b)**2
            blocks[h][j] = (left+right) % q
            blocks[h+2][j] = (left-right)*pow(r, -1, q) % q

    out = [0]*n
    for t in range(stride):
        for h in (0, 1):
            y = blocks[2*t+h]
            for i, j, weight, _, swap, direct in schedule(n, q, h, True, mutation):
                a, b = y[i], y[j]
                plain = (a+b) % q
                delta = a-b if direct or swap else b-a
                weighted = delta*weight % q
                y[i], y[j] = (weighted, plain) if swap else (plain, weighted)
        for h in (0, 1):
            mask = 0 if mutation == "store" else 5*h
            r = w if mutation == "join" or h == 0 else -w
            for k in range(8):
                a = blocks[2*t+h][2*k]
                ix = k if mutation == "return" else k ^ 5
                b = blocks[2*t+1-h][2*ix+1]
                i = (2*(k ^ mask)+h)*stride+t
                out[i] = a+b
                out[i+n//2] = (b-a)*r
    scale = pow(n, -1, q)
    return [v*scale % q for v in out]


def fixtures(n, q):
    for i in range(n):
        x = [0]*n
        x[i] = 1
        yield x
    for i, j in combinations(range(n), 2):
        x = [0]*n
        x[i] = x[j] = 1
        yield x
    rng = Random(10000*q+n)
    for _ in range(32):
        yield [rng.randrange(1-q, q) for _ in range(n)]


def check():
    for n in (32, 64):
        for q in (257, 769, 1153):
            for count, x in enumerate(fixtures(n, q), 1):
                expected = convolution(x, q)
                assert square(x, q) == expected, (n, q, count)
            changes = ["split", "join", "phase", "peer", "return", "load", "store"]
            if n == 64:
                changes.append("boundary")
            for mutation in changes:
                assert square(x, q, mutation) != expected, (n, q, mutation)
            print("n, q, squares, rejected controls", n, q, count, len(changes))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    check()
