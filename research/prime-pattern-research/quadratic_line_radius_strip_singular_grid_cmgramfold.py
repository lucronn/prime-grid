"""Exact palindromic folding and first separating bit of a pair of folds."""
from collections import Counter
from itertools import product

from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph, mobius
from quadratic_line_radius_strip_singular_grid_cmgram import constants, coordinates, ord2


def palindromes(length):
    for half in product((0, 1), repeat=(length+1)//2):
        yield half+half[:length//2][::-1]


def closed(rows, word):
    h = len(rows).bit_length()-1
    x = 0
    for _ in range((h+len(word)-1)//len(word)):
        for e in word:
            x = rows[x][e][0]
    y, exponent = x, 0
    for e in word:
        y, add = rows[y][e]
        exponent += add
    assert x == y
    return x, exponent % (2*len(rows))


def angle_sum(x, y, size):
    return (x+y)*pow(1-20*x*y, -1, size) % size


def norm(x):
    return 1+20*x*x


def test_folds(h):
    size = 1 << h
    modulus = 8*size
    rows = mobius(h)
    linear, _, scale = constants(size)
    stats = Counter()

    def position(x):
        return scale*x*pow(1+linear*x, -1, size) % size

    for e in (0, 1):
        fixed, base = closed(rows, (e,))
        alpha = pow(5, base, modulus)
        eta = 2*pow(alpha, -1, modulus) % modulus
        origin = position(fixed)
        trace = (-3, 1)[e]
        for length in range(1, 14):
            for word in palindromes(length):
                x, exponent = closed(rows, word)
                t = angle_sum(position(x), -origin, size)
                s = next((j for j, bit in enumerate(reversed(word)) if bit != e), 100)
                assert min(h, ord2(t)) == min(h, s)
                assert angle_sum(position(rows[x][e][0]), -origin, size) == eta*t % size
                w = pow(5, exponent, modulus)
                delta = (1 << length)*pow(w, -1, modulus) % modulus
                k = alpha*norm(eta*t)*pow(norm(t), -1, modulus) % modulus
                mu = k
                for _ in range(h+3):
                    updated = (k+delta*(trace-k)-4*delta*pow(mu, -1, modulus)) % modulus
                    if mu == updated:
                        break
                    mu = updated
                assert (mu+4*delta*pow(mu, -1, modulus)-k-delta*(trace-k)) % modulus == 0
                lower = norm(t)*mu*pow(alpha, -1, modulus)-eta**2*(delta+20*t*t)
                r = eta*(1-delta)*t*pow(lower, -1, size) % size
                new_w = w*mu**2 % modulus
                new_x, new_exponent = closed(rows, (e,)+word+(e,))
                assert new_w == pow(5, new_exponent, modulus)
                assert angle_sum(position(new_x), -origin, size) == r
                assert min(h, ord2(r-eta*t)) == min(h, length+s+1)
                observed = min(h+3, ord2(new_w-w*k*k))
                relative = new_w*norm(t)**2-w*alpha**2*norm(r)**2
                assert observed == min(h+3, length+2*s+3)
                assert observed == min(h+3, ord2(relative))
                stats["folds"] += 1
                stats["wrong position"] += (r-eta*t) % size != 0
                stats["wrong weight"] += observed < h+3
                stats["held out"] += length >= 10
                stats["constant"] += s == 100
    return stats


def involution(rows):
    size = len(rows)
    linear, joint, _ = constants(size)
    m = rows[0][1][0]
    b = -5*pow(3+4*m, -1, 4*size) % (4*size)
    a = -5-b
    q0 = (linear*(b*m+1)+b-1)//4
    q1 = (joint*(b*m+1)+linear*(b-1))//4
    q2 = (joint*(a+2)-4*linear)//4
    assert (q1-(linear*(a+2)-4)//4) % size == 0
    assert (q0 % 2, q1 % 2, q2 % 4) == (0, 1, 0)
    result = [-(q0+q1*y)*pow(q1+q2*y, -1, size) % size for y in range(size)]
    assert all(result[result[x]] == x for x in range(size))
    return result


def test_join(h):
    rows = mobius(h)
    size = 1 << h
    width = 2*size
    logs = {pow(5, j, 4*width): j for j in range(width)}
    gram, positions, kernel = coordinates(size, logs)
    reflect = involution(rows)
    stats = Counter()

    def inputs(length):
        for word in palindromes(length):
            x, u = closed(rows, word)
            children = [closed(rows, (e,)+word+(e,)) for e in (0, 1)]
            for e, (dest, weight) in enumerate(children):
                assert dest == rows[x][e][0]
                assert (weight-u-2*rows[x][e][1]-gram[dest][dest]+gram[x][x]) % width == 0
            yield x, u, children

    p = h+h % 2
    q = p+1
    expected = closed_walks(graph(h), p+q+4)[-1]
    actual = frozen = 0
    survivors = Counter()
    for (x, u, first), (y, v, second) in product(inputs(p), inputs(q)):
        pair_residues = []
        for cross in (False, True):
            results = []
            for e in (0, 1):
                f = e ^ cross
                left, a = first[e]
                right, b = second[f]
                angle = (positions[left]-positions[right]) % size
                value = (a+b+kernel[angle]) % width
                actual ^= 1 << value
                frozen ^= 1 << ((a+b) % width)
                results.append(value)
            first_value, second_value = results
            order = min(h+1, 2+ord2(x-(y if cross else reflect[y])))
            assert order == min(h+1, ord2(first_value-second_value))
            stats["difference orders"] += 1
            stats["wrong reflection"] += order != min(h+1, 2+ord2(x-y))
            pair_residues.append(first_value % 4)
            if first_value % 4:
                continue
            for bits in range(2, h+2):
                full = 1 << bits
                bit = (first_value % full == 0) ^ (second_value % full == 0)
                prefix = 1 << order
                if bits <= order or first_value % prefix:
                    predicted = False
                elif bits == order+1:
                    predicted = True
                    stats["first split"] += 1
                else:
                    selected = second_value if first_value & prefix else first_value
                    predicted = selected % full == 0
                assert predicted == bit
                survivors[bits] ^= predicted
                stats["prefix checks"] += 1
                if bits == h+1:
                    stats["eligible pairs"] += 1
                    stats["equal"] += order >= bits
                    stats["old mismatch"] += order < bits and first_value % prefix != 0
                    stats["one full check"] += order+1 < bits and first_value % prefix == 0
                    stats["direct"] += order+1 == bits and first_value % prefix == 0
        assert (pair_residues[0]-pair_residues[1]) % 4 == 2
        assert pair_residues[0] == (u+v-gram[x][x]-gram[y][y]) % 4
    assert actual == expected
    for bits in range(2, h+2):
        parity = sum((expected >> i) & 1 for i in range(0, width, 1 << bits)) % 2
        assert survivors[bits] == parity
    stats["trace slots"] += width
    stats["freeze"] += (frozen ^ expected).bit_count()
    print("h, eligible, equal, mismatch, direct, inspect", h, stats["eligible pairs"],
          stats["equal"], stats["old mismatch"], stats["direct"], stats["one full check"])
    return stats


if __name__ == "__main__":
    print("Fold checks", dict(test_folds(14)))
    for depths in ((2, 3, 4, 5), (6, 7, 8)):
        result = sum((test_join(h) for h in depths), Counter())
        print("Join checks", depths, dict(result))
