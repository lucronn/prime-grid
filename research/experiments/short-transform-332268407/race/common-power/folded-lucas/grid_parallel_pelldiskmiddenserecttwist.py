"""Two scalar probes for the prime entries on the smooth rectangle."""

from time import process_time

from flint import arb, ctx, fmpz, nmod_mat

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B, direct


def roots(a, b):
    """Multipliers l and w have exact orders 3 and 6 at every prime divisor."""
    t = 3 ** (b // 2) << (a // 2)
    n = 1 + 3 * t * t
    assert t % 5 in (2, 3)
    l = (3 * t - 1 + n) // 2
    if t % 5 == 2:
        l = n - 1 - l
    w = 1 + l
    assert (l * l + l + 1) % n == 0 and pow(w, 3, n) == n - 1
    return n, l, w


def domain(n, step, starts):
    index = {}
    for x in starts:
        while x not in index:
            index[x] = len(index)
            x = x * step % n
    return index


def solve_twisted(a, b):
    """Build the seven-term matrix on the complete union of relevant cycles."""
    n, l, _ = roots(a, b)
    l2 = l * l % n
    v = b - 1
    assert all(p == n or (p - 1) % (3**v) for p, _ in fmpz(n).factor())
    step = pow(5, 3 ** (v - 1), n)
    index = domain(n, step, [1, l, l2])
    dim = len(index)
    matrix = nmod_mat(dim, dim, 5)
    rhs = nmod_mat(dim, 1, 5)
    for x, col in index.items():
        matrix[col, col] = 3
        for y in (step * x % n, pow(step, 2, n) * x % n):
            for z, weight in [(y, 2), (y * l % n, -1), (y * l2 % n, -1)]:
                row = index[z]
                matrix[row, col] = (int(matrix[row, col]) + weight) % 5
    rhs[index[1], 0] = -9
    rhs[index[l], 0] = 9
    solution = matrix.solve(rhs)
    assert matrix * solution == rhs
    prime = int(fmpz(n).is_prime())
    assert solution[index[l2], 0] == prime
    if prime:
        assert sum(bool(int(solution[j, 0])) for j in range(dim)) == 2 * dim // 3
    print("Twisted n, dimension, output", n, dim, prime)


def solve_unpowered(a, b):
    n, _, w = roots(a, b)
    index = domain(n, 5, [1, w])
    dim = len(index)
    vector = nmod_mat(dim, 1, 5)
    vector[index[1], 0] = 1
    for z in (1, 2):
        matrix = nmod_mat(dim, dim, 5)
        for x, col in index.items():
            matrix[col, col] = 1
            y = 5 * x % n
            if y not in (1, w):
                matrix[index[y], col] = -z
        solution = matrix.solve(vector)
        result = z * int(solution[index[w * pow(5, -1, n) % n], 0]) % 5
        assert result == int(fmpz(n).is_prime()) * pow(z, (n - 1) // 6, 5)
    print("Unpowered n, dimension, field checks", n, dim, 2)


def arrival(n, w, stride):
    step = pow(5, stride, n)
    x = step
    time = 1
    while x not in (1, w):
        x = step * x % n
        time += 1
    return time if x == w else 0


def controls():
    small = jumps = hits = 0
    packed = 0
    for a in range(4, 24, 2):
        for b in range(3, 18, 2):
            if (a // 2 + b // 2) % 2 != 1:
                continue
            n, _, w = roots(a, b)
            if n > 4_000_000:
                continue
            prime = int(fmpz(n).is_prime())
            size = (n - 1) // 6
            for stride in (1, 2, 3, 6, size):
                time = arrival(n, w, stride)
                assert time == prime * (size // stride)
                jumps += 1
                if stride == 1 and time:
                    packed += 1 + (small << 27)
            small += 1
            hits += prime
    assert packed % (1 << 27) == hits
    print("Walked labels, stride tests, primes", small, jumps, hits)
    total = primes = 0
    for i in range(32):
        for j in range(32):
            n, _, w = roots(6 + 4 * i, 5 + 4 * j)
            positive = pow(5, (n - 1) // 6, n) == w
            assert positive == bool(fmpz(n).is_prime()) == (direct([n]) == n)
            primes += positive
            total += 1
    print("One-step grid, primes", total, primes)


def hankel():
    # A real two-hit rectangle. Its common stride keeps the last delay small.
    labels = [roots(12 + 4 * i, 11 + 4 * j) for i in range(2) for j in range(2)]
    stride = (labels[0][0] - 1) // 6
    times = []
    # A composite may take many steps before it returns. No first arrival
    # later than the largest possible prime delay can contribute.
    limit = (labels[-1][0] - 1) // (6 * stride)
    sequence = [0] * (2 * limit)
    packed = 0
    for index, (n, _, w) in enumerate(labels):
        step = pow(5, stride, n)
        x = 1
        for j in range(limit):
            x = x * step % n
            if x == 1:
                break
            if x == w:
                sequence[j] += 1
                times.append(j + 1)
                packed += 1 + (index << 27)
                break
    assert times == [
        (n - 1) // (6 * stride) for n, _, _ in labels if fmpz(n).is_prime()
    ]
    size = max(times)
    matrix = nmod_mat(
        size, size, [sequence[i + j] for i in range(size) for j in range(size)], 5
    )
    assert matrix.rank() == size
    assert packed % (1 << 27) == 2
    assert (packed - 1) >> 27 == 2
    print("First arrival times and Hankel rank", times, size)


def displacement():
    n, l, w = roots(4, 3)
    y = pow(5, 3, n)
    cut = nmod_mat(n, n, 5)
    twisted = nmod_mat(n, n, 5)
    for x in range(n):
        cut[x, x] = 1
        if 5 * x % n not in (0, 1, w):
            cut[5 * x % n, x] = -1
        twisted[x, x] = 3
        for step in (y, y * y):
            for rot, weight in ((1, 2), (l, -1), (l * l, -1)):
                row = x * step * rot % n
                twisted[row, x] = (int(twisted[row, x]) + weight) % 5

    def shift(k):
        result = nmod_mat(n, n, 5)
        for i in range(n):
            result[(i + k) % n, i] = 1
        return result

    for matrix, bound in [(cut, (n - 4) / 4 - 6), (twisted, (n - 84) / 14)]:
        inverse = matrix.inv()
        ranks = []
        for a, b in [(1, 1), (5, 1), (1, 5), (1, 0), (1, -1)]:
            left, right = shift(a), shift(b)
            rank = (left * matrix - matrix * right).rank()
            assert rank == (right * inverse - inverse * left).rank() and rank >= bound
            ranks.append(rank)
        print("Displacement ranks", ranks)


def scale():
    log3 = arb(3).log() / arb(2).log()
    lo = A - 1 + (B - 1) * log3
    hi = lo + 4 * (SIDE - 1) * (1 + log3)
    for name, cost in [("bare", 0), ("ternary", 69_881_264 * log3), ("common", lo)]:
        print(name, "log2 delay", lo - cost, hi - cost)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    for pair in [(4, 3), (4, 7), (6, 9), (6, 13)]:
        solve_twisted(*pair)
    for pair in [(4, 3), (8, 3)]:
        solve_unpowered(*pair)
    controls()
    hankel()
    displacement()
    scale()
    print("CPU s", round(process_time() - start, 4))
