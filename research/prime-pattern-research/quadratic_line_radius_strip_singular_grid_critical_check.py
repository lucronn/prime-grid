"""Independent critical-row count in the signed base-five coordinate."""

from math import isqrt


WIDTH = 256
MODULUS = 4*WIDTH
LOG = {pow(5, j, MODULUS): j for j in range(WIDTH)}


def index(value):
    return LOG[(value if value % 4 == 1 else -value) % MODULUS]


def tag(value):
    return int(value % 12 not in (1, 11))


def rotate(bits, j):
    mask = (1 << WIDTH)-1
    return ((bits << j) & mask) ^ (bits >> (WIDTH-j))


def uncolored():
    """Track U/b and c/b with U=a/2, and a,b at three. Charge scale to b."""
    states = {(pow(3, -1, MODULUS), pow(3, -1, MODULUS), 2, 0): 1 << index(3)}
    edges = {}
    rows = [None]
    for k in range(1, WIDTH+1):
        row = [0, 0]
        future = {}
        for state, bits in states.items():
            if state not in edges:
                x, y, a, b = state
                children = []
                for sign in (-1, 1):
                    q = 3*y+2*sign*x
                    z = pow(q, -1, MODULUS)
                    child = (z, (y-2*sign*x)*z % MODULUS, 2*b % 3, sign*a % 3)
                    children.append((child, index(q), index(1+2*sign*x), (b+sign*a) % 3))
                edges[state] = children
            for child, shift, terminal, w3 in edges[state]:
                # The signed terminal w is 1 mod 4 at odd k, -1 at even k.
                row[int(w3 != 2-k % 2)] ^= rotate(bits, terminal)
                future[child] = future.get(child, 0) ^ rotate(bits, shift)
        rows.append(row)
        states = {s: word for s, word in future.items() if word}
    return rows


def direct(rows):
    """Compare unreduced paths using the actual signed w at every terminal."""
    states = [(2, 3, 1)]
    for k in range(1, 15):
        row = [0, 0]
        future = []
        for a, b, c in states:
            for sign in (1, -1):
                w = b+sign*a
                row[tag(w)] ^= 1 << index(w)
                future.append((2*b, 3*c+sign*a, c-sign*a))
        assert row == rows[k]
        states = future
    print("Unreduced paths", 2*len(states)-2)


def fold(word, width):
    span = WIDTH
    while span > width:
        span //= 2
        word = (word >> span) ^ (word & ((1 << span)-1))
    return word


def collapse(rows):
    for width in (16, 32, 64, 128, 256):
        failures = []
        for c in range(1, width//2):
            for sign in (0, 1):
                full = fold(rows[width-c][sign], width)
                half = fold(rows[width//2-c][sign], width//2)
                if full != half ^ (half << (width//2)):
                    failures.append((c, sign))
        assert all(c >= width//4 for c, _ in failures)
        print("Width, tested displacements, first disagreement", width, width//2-1,
              failures[:1])


def proper(n, modulus):
    """Trace of t^n in the ring with t^2=t-2, using right-to-left powering."""
    def multiply(u, v):
        a, b = u
        c, d = v
        return (a*c-2*b*d) % modulus, (a*d+b*c+b*d) % modulus

    result, power = (1, 0), (0, 1)
    while n:
        if n % 2:
            result = multiply(result, power)
        power = multiply(power, power)
        n //= 2
    a, b = result
    return (2*a+b) % modulus


def targets(rows):
    divisors = bytearray([1])*(isqrt(1 << 31)+2)
    for i in range(2, isqrt(len(divisors))+1):
        if divisors[i]:
            divisors[i*i::i] = bytes(len(divisors[i*i::i]))
    primes = [p for p in range(2, len(divisors)) if divisors[p]]

    def prime(n):
        for p in primes:
            if p*p > n:
                return True
            if n % p == 0:
                return False
        return True

    for bits in (29, 30):
        width = 1 << bits
        totals = [0, 0]
        toggles = [0, 0]
        heights, square_one, twins = [], [], []
        for c in range(1, 128):
            n = 2*(width-c)+1
            if not prime(n):
                continue
            heights.append(c)
            lift = proper(n, 12*width)
            assert lift*lift % 16 == 9
            assert index(lift) == index(proper(n, 12*WIDTH))
            for sign, word in enumerate(rows[WIDTH-c]):
                count = word.bit_count()*(width//WIDTH)
                if sign == tag(lift):
                    delta = 1-2*((word >> index(lift)) & 1)
                    count += delta
                    toggles[sign] += delta
                totals[sign] += count
                if word & 1:
                    pair = (c, 1-2*sign)
                    square_one.append(pair)
                    if prime(n+2):
                        twins.append(pair)
        print("Width bits, prime c, signed totals (+,-), combined, net changes",
              bits, heights, totals, sum(totals), toggles)
        print("Square one (c, chi), total, twin subset", square_one, len(square_one), twins)


if __name__ == "__main__":
    assert len(LOG) == WIDTH
    answers = uncolored()
    direct(answers)
    collapse(answers)
    targets(answers)
