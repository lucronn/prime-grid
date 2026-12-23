"""Common slope pairing and cyclic coordinates for one closed trace."""
from collections import Counter, defaultdict
from itertools import product

from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph, mobius, shift
from quadratic_line_radius_strip_singular_grid_cmslope import translate


def ord2(x):
    return (x & -x).bit_length()-1 if x else 100


def constants(size):
    precision = 8
    a = 2
    while precision < 128*size:
        if (a*a+5*a+10) % (2*precision):
            a += precision
        precision *= 2
    b = -5-a
    ratio = a*pow(b, -1, precision) % precision
    m = (ratio-2)//4
    linear = -4*m*pow(1+m, -1, precision) % precision
    joint = 3*linear-4
    scale = pow(b*(1+m), -1, precision)
    assert (joint-linear**2-20*scale**2) % (8*size) == 0
    return linear, joint, scale


def coordinates(size, logs):
    modulus = 8*size
    linear, joint, scale = constants(size)
    gram = [[logs[pow(1+linear*(x+y)+joint*x*y, 2, modulus)]
             for y in range(size)] for x in range(size)]
    orbit = [0]
    for _ in range(size):
        x = orbit[-1]
        orbit.append((x+1)*pow(1-20*x, -1, size) % size)
    assert orbit.pop() == 0 and sorted(orbit) == list(range(size))
    index = {x: i for i, x in enumerate(orbit)}
    mapped = [index[scale*x*pow(1+linear*x, -1, size) % size] for x in range(size)]
    assert sorted(mapped) == list(range(size))
    kernel = [logs[pow(1+20*x*x, -2, modulus)] for x in orbit]
    return gram, mapped, kernel


def fibers(kernel, h, counts):
    size = 1 << h
    places = defaultdict(set)
    for i, e in enumerate(kernel):
        places[e].add(i)
        for j, f in enumerate(kernel):
            predicted = min(h+1, 1+ord2(i-j)+ord2(i+j))
            assert min(h+1, ord2(e-f)) == predicted
            counts["pair orders"] += 1
    assert all(kernel[i] == kernel[i+size//2] for i in range(size//2))
    assert any(kernel[i] != kernel[i+size//4] for i in range(size//4))
    for e in range(2*size):
        group = places[e]
        if not e:
            assert group == set(range(0, size, 1 << ((h+1)//2)))
        else:
            s = (ord2(e)-1)//2
            possible = s >= 0 and ord2(e) == 1+2*s
            if possible:
                bits = min(3, h-2*s)
                possible = e >> (1+2*s) & ((1 << bits)-1) == (3 if s == 0 else 5) % (1 << bits)
            assert possible == bool(group)
            if group:
                if h+1 <= 4+2*s:
                    assert group == set(range(1 << s, size, 2 << s))
                    counts["whole shell"] += 1
                else:
                    step = 1 << (h-1-s)
                    representative = min(group)
                    assert group == {i for i in range(size)
                                     if i % step in (representative, step-representative)}
                    counts["opposite classes"] += 1
        counts["fibers"] += 1


def square_order(r):
    if r in (0, 1, 3, 7):
        return {0: 0, 1: 1, 3: 4, 7: 16}[r]
    if r % 2 == 0:
        return 4*square_order(r//2)
    return 2*(r+((r+1) & -(r+1))-3)


def triangular_checks():
    # Only the lowest nine exponent bits affect these first 512 digits.
    values = [translate(1 << (i*(i+1)//2 % 512)) for i in range(256)]
    for s in range(256):
        assert ord2(values[0]) == (s+((s+1) & -(s+1))-1)//2
        values = [a ^ b for a, b in zip(values, values[1:])]
    print("Triangular differences", 256)


def kernel_checks(h):
    size = 1 << h
    width = 2*size
    logs = {pow(5, i, 4*width): i for i in range(width)}
    coordinate = 0
    kernel = []
    for _ in range(size):
        kernel.append(logs[pow(1+20*coordinate**2, -2, 4*width)])
        coordinate = (coordinate+1)*pow(1-20*coordinate, -1, size) % size

    differences = [translate(1 << e) for e in kernel]
    missed = 0
    nonzero = 0
    last = 0
    for r in range(size):
        predicted = (0, 2, 8, 8)[r] if r < 4 else 16*((r+2)//4)
        combined = 1 << width
        for word in differences:
            combined |= word
        assert ord2(combined) == min(predicted, width)
        assert ord2(differences[0] | (1 << width)) == min(2*square_order(r), width)
        nonzero += bool(differences[0])
        if predicted < width:
            last = r
            missed += not (differences[0] >> predicted & 1)
        differences = [x ^ y for x, y in zip(differences, differences[1:]+differences[:1])]

    largest = 0
    for e in range(width):
        row = sum(1 << i for i, value in enumerate(kernel) if e == value)
        if not row:
            continue
        if not e:
            expected = 1 << ((h+1)//2)
        else:
            s = (ord2(e)-1)//2
            expected = 1 << (s+1)
            if h+1 > 4+2*s:
                expected = (1 << (h-1-s))-(1 << (s+1))
        pivots = {}
        for i in range(size):
            bits = shift(row, i, size)
            while bits:
                key = bits.bit_length()
                if key not in pivots:
                    pivots[key] = bits
                    break
                bits ^= pivots[key]
        assert len(pivots) == expected
        largest = max(largest, expected)
    assert largest == last+1
    print("Depth, differences, zero-origin misses, nonzero, fibers, maximum rank",
          h, size, missed, nonzero, width, largest)


def run(h):
    size = 1 << h
    width = 2*size
    logs = {pow(5, i, 4*width): i for i in range(width)}
    rows = mobius(h)
    gram, mapped, kernel = coordinates(size, logs)
    counts = Counter()
    fibers(kernel, h, counts)
    for x in range(size):
        for y in range(size):
            for sign in (0, 1):
                i, u = rows[x][sign]
                j, v = rows[y][sign]
                assert (u+gram[i][y]-gram[x][j]-v) % width == 0
                counts["intertwinings"] += 1
            diff = (mapped[x]-mapped[y]) % size
            assert (2*gram[x][y]-gram[x][x]-gram[y][y]-kernel[diff]) % width == 0
            counts["kernel"] += 1

    def walk(word, start=0):
        value = 0
        for sign in word:
            start, amount = rows[start][sign]
            value += amount
        return start, value % width

    for length in (h, h+1):
        ends = set()
        for w in product((0, 1), repeat=length):
            last, weight = walk(w)
            first, other = walk(w[::-1])
            ends.add(last)
            scalar = (weight-gram[0][first]) % width
            assert scalar == (other-gram[0][last]) % width
            for x in range(size):
                dest, value = walk(w, x)
                assert dest == last and value == (scalar+gram[x][first]) % width
                counts["wrong endpoint"] += value != (scalar+gram[x][last]) % width
                counts["sources"] += 1
        assert len(ends) == size

    def diagonal(length):
        half = length//2
        answers = set()
        for left in product((0, 1), repeat=half):
            for middle in product((0, 1), repeat=length % 2):
                word = left+middle+left[::-1]
                x, weight = walk(word)
                dest, closed = walk(word, x)
                assert x == dest
                scalar = (weight-gram[0][x]) % width
                middle_minus = int(length % 2 == 0 and not left[-1])
                assert (scalar+sum(word)-2*middle_minus) % 4 == 0
                assert closed == (scalar+gram[x][x]) % width
                answers.symmetric_difference_update([(x, closed)])
                counts["palindromes"] += 1
        if length > 2*h:
            direct = set()
            for edge in product((0, 1), repeat=h):
                for middle in product((0, 1), repeat=length-2*h):
                    w = edge+middle+edge[::-1]
                    x, _ = walk(w)
                    assert x == walk(w[::-1])[0]
                    direct.symmetric_difference_update([walk(w, x)])
                    counts["diagonal words"] += 1
                    counts["nonpalindromes"] += w != w[::-1]
            assert direct == answers
        return answers

    expected = closed_walks(graph(h), 3*h+4)
    even = h+h%2
    for p, q in ((h, h+1), (h+1, h+2), (even, 2*h+1), (even, 2*h+3)):
        first = diagonal(p)
        second = diagonal(q)
        actual = frozen = shorter = 0
        pairs = Counter()
        for x, u in first:
            for y, v in second:
                difference = (mapped[x]-mapped[y]) % size
                exponent = (u+v+kernel[difference]) % width
                assert exponent == (u+v-gram[x][x]-gram[y][y]+2*gram[x][y]) % width
                pairs[exponent % 4] += 1
                actual ^= 1 << exponent
                frozen ^= 1 << ((u+v) % width)
                shorter ^= 1 << ((u+v+kernel[difference % (size//4)]) % width)
        assert actual == expected[p+q]
        if max(p, q) <= 2*h:
            assert all(pairs[r] == 1 << ((p+q-3)//2) for r in (0, 2))
            counts["balanced pairs"] += pairs[0]
        counts["slots"] += width
        counts["freeze"] += (actual ^ frozen).bit_count()
        counts["one less bit"] += (actual ^ shorter).bit_count()
    return counts


if __name__ == "__main__":
    total = Counter()
    for depths in ((2, 3, 4, 5), (6, 7)):
        results = sum((run(h) for h in depths), Counter())
        print("Depths", depths, dict(results))
        total.update(results)
    assert all(total[k] for k in ("wrong endpoint", "freeze", "one less bit"))
    print("Total", dict(total))
    triangular_checks()
    for h in range(2, 10):
        kernel_checks(h)
