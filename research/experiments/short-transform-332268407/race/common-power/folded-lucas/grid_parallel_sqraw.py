"""Low 5-adic digits of the entire unscreened product in logarithmic grid depth."""
from math import comb, factorial, prod
from statistics import median
from time import process_time

from grid_parallel_sqjoint import halves
from grid_parallel_sqcross import combined, thresholds
from grid_parallel_sqprimitive import HEIGHT, LAST, LOWER


def geometric(n, a, b, x, y, modulus):
    """Sum x^r y^floor(ar/b) over 1<=r<=n by grouping horizontal and vertical runs."""
    identity = (1, 0)

    def join(left, right):
        w, s = left
        z, t = right
        return w*z % modulus, (s+w*t) % modulus

    def repeat(word, length):
        result = identity
        while length:
            if length & 1:
                result = join(result, word)
            word = join(word, word)
            length >>= 1
        return result

    def floor_word(n, a, b, horizontal, vertical):
        # H V^(floor(ia/b) - floor((i-1)a/b)), in order of i.
        whole, a = divmod(a, b)
        horizontal = join(horizontal, repeat(vertical, whole))
        count = n*a//b
        if not count:
            return repeat(horizontal, n)
        prefix = ceil_word(count, b, a, vertical, horizontal)
        tail = n-(count*b+a-1)//a
        return join(prefix, repeat(horizontal, tail))

    def ceil_word(n, a, b, horizontal, vertical):
        # V^(ceil(ia/b) - ceil((i-1)a/b)) H, in order of i.
        whole, a = divmod(a, b)
        horizontal = join(repeat(vertical, whole), horizontal)
        if not a:
            return repeat(horizontal, n)
        count = (n*a-1)//b
        prefix = floor_word(count, b, a, vertical, horizontal)
        tail = n-count*b//a
        return join(join(prefix, vertical), repeat(horizontal, tail))

    # Each H emits the weight before advancing. Replace the initial weight by the final one.
    weight, total = floor_word(n, a, b, (x, 1), (y, 0))
    return (total+weight-1) % modulus


def split_fives(j):
    scale = 1
    while not j % 5:
        j //= 5
        scale *= 5
    return scale, j


def raw_product(height, last, digits):
    assert digits >= 1
    modulus = 5**digits
    work = modulus*split_fives(factorial(digits-1))[0]
    constant = 36*pow(16, height, work) % work
    x = 81*pow(16, -1, work) % work
    y = pow(256, -1, work)
    moments = [last]
    shifted = [last]
    elementary = [1]
    for j in range(1, digits):
        phase = geometric(last, LOWER, 1 << 64, pow(x, j, work), pow(y, j, work), work)
        moments.append(pow(constant, j, work)*phase % work)
        # z_r = (N_r - 2)/2 is divisible by five at every position.
        centered = sum((-1)**(j-i)*comb(j, i)*moments[i] for i in range(j+1))
        shifted.append(centered*pow(2, -j, work) % work)
        numerator = sum((-1)**(i-1)*shifted[i]*elementary[j-i] for i in range(1, j+1))
        scale, unit = split_fives(j)
        assert numerator % scale == 0
        work //= scale
        elementary.append((numerator//scale)*pow(unit, -1, work) % work)
    assert work == modulus
    return pow(2, last, modulus)*sum(elementary) % modulus


def controls():
    count = 0
    for n in (1, 7, 13, 25, 64, 157):
        for b in range(1, 26):
            for a in range(2*b+1):
                actual = geometric(n, a, b, 13, 7, 3125)
                expected = sum(pow(13, i, 3125)*pow(7, a*i//b, 3125) for i in range(1, n+1))
                assert actual == expected % 3125
                count += 1
    print("Floor-word checks", count)
    for height in range(7, 84, 2):
        parts = halves(height)
        row = parts[2]+parts[3]
        exact = prod(int(i.n) for i in row)
        for digits in (1, 5, 13, 25):
            assert raw_product(height, len(row), digits) == exact % (5**digits)
    print("Grid products checked at four precisions", 39)


def collision():
    parts = halves(83)
    row = parts[2]+parts[3]
    a, b = thresholds(row)
    assert (a, b) == (178, 114)
    for middle in ((5,13,18,20,33,36), (4,6,21,31,33,34)):
        labels = [i for i in row if i.r in (1, *middle, 52)]
        assert len(labels) == 8 and all(i.a >= a or i.b >= b for i in labels)
        modulus = prod(int(i.n) for i in labels)
        assert modulus % 5**13 == 108317516
        low, high = combined(labels, a, b)
        positions = [i.r for i in labels if i.n.is_prime()]
        assert positions == ([6] if 6 in middle else [])
        assert high == low*prod(i.n for i in labels if i.r in positions)
        print("Equal input, prime positions, output", modulus % 5**13, positions,
              int((high//low) % 5**13))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    controls()
    collision()
    # An independent GMP loop multiplied all 52,397,582 labels modulo 5^61.
    direct = 2165612811322806316808605743258667214109979
    for digits in (13, 25, 61):
        costs = []
        for repeat in range(5):
            start = process_time()
            residue = raw_product(HEIGHT, LAST, digits)
            costs.append(1000*(process_time()-start))
            assert residue == direct % (5**digits)
        print("Digits, raw product residue, median CPU ms", digits, residue, median(costs))
