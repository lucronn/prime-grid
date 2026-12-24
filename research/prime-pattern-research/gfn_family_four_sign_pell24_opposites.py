"""Find opposite Pell screens and verify the first differing digit in each pair."""

from base64 import b64decode
from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
from struct import iter_unpack

from gfn_family_four_sign_pell24_census import carry_window, valuation


ALL = (1 << 18) - 1
M = 1 << 22
PANEL = "c6d64229055c09821283618f6b3f7b8c74d98b59d00fd650d6e727f4eadd4760"


@dataclass(frozen=True)
class Board:
    index: int
    x: int
    y: int
    live: int
    common: int

    def shifts(self):
        a, b = 17*self.x - 24*self.y, 17*self.y - 12*self.x
        for _ in range(9):
            yield a, b
            a, b = a+2*b, a+b


def eligible(data):
    words = b64decode(data["words"])
    index = 0
    for a, b, first, length in iter_unpack("<4H", b64decode(data["groups"])):
        for step in range(length):
            index += 1
            scale = first + step*(1+a%2)
            if scale % 5:
                continue
            bits = int.from_bytes(words[3*index-3:3*index], "little")
            two = M*valuation(scale, 2) + (a % 2 == 0)*(M//2)
            five = M*valuation(scale, 5)
            common = min(two+24, five)
            assert common >= M//2
            yield Board(index, scale*a, scale*b, bits & ALL, common)
    assert index == 311_037 and len(words) == 3*index


def finalists(data):
    prior = defaultdict(list)
    histogram = Counter()
    best = 0
    pairs = []
    for b in eligible(data):
        for a in prior.get(ALL ^ b.live, ()):
            assert abs(a.x*a.x-2*a.y*a.y) != abs(b.x*b.x-2*b.y*b.y)
            shared = min(a.common, b.common)
            histogram[shared] += 1
            if shared > best:
                best = shared
                pairs.clear()
            if shared == best:
                pairs.append((a, b))
        prior[b.live].append(b)
    assert sum(map(len, prior.values())) == 62_332
    assert histogram == {2_097_176: 3523, 4_194_304: 2784, 4_194_328: 35,
                         6_291_480: 33, 8_388_608: 32}
    print("Complement pairs by common length", sorted(histogram.items()))
    return best, pairs


def windows(board, shared):
    # Keep 12 places immediately above the shared suffix, including any
    # extra zeros. Negating the window exchanges the two signs.
    for a, b in board.shifts():
        places, minus, plus, _ = carry_window(a, b)
        assert places >= shared and minus+plus == 10**12
        yield plus*10**min(12, places-shared) % 10**12


def rank(shared, pairs):
    scores = Counter()
    winners = []
    for a, b in pairs:
        gaps = [(y-x) % 10**12 for x, y in zip(windows(a, shared), windows(b, shared), strict=True)]
        # If all nine vanish the window must be widened to resolve the tie.
        score = min(valuation(g, 10) for g in gaps if g)
        scores[score] += 1
        winners.append((-score, a.index, b.index, a, b))
    print("Minimum extra matching places", sorted(scores.items()))
    assert scores == {0: 25, 1: 7}
    _, i, j, a, b = min(winners)
    assert (i, j) == (20843, 120560)
    return a, b


def power(x, y, modulus):
    for _ in range(22):
        x, y = (x*x+2*y*y) % modulus, 2*x*y % modulus
    return x, y


def verify(board, primes):
    """Evaluate each signed norm directly, independently of the split-root screen."""
    live = 0
    digits = []
    for column, (x, y) in enumerate(board.shifts()):
        assert x % 100 == y % 100 == 0
        _, radical = power(x//100, y//100, 10**12)
        digits.append(4*radical % 10**12)
        factors = [[], []]
        for q in primes:
            u, v = power(x, y, q)
            for side, sign in enumerate((-1, 1)):
                real = u*u+2*v*v+2*sign*v+1
                irrational = 2*u*v+sign*u
                if (real*real-2*irrational*irrational) % q == 0:
                    factors[side].append(q)
        for side, hits in enumerate(factors):
            if not hits:
                live |= 1 << (2*column + side)
        if column == 4:
            print("Center signs", board.index, factors)
    assert live == board.live
    assert digits == list(windows(board, 2*M))
    print("Group, passes, positive last two places", board.index, live.bit_count(),
          " ".join(f"{d%100:02d}" for d in digits))
    return digits


def cycle(a, b):
    def start(board):
        x, y = next(board.shifts())
        return power(x//100, y//100, 25)

    x, y = ((v-u) % 25 for u, v in zip(start(a), start(b), strict=True))
    r, s = power(1, 1, 25)
    assert (r, s) == (17, 12) and (r*r-2*s*s) % 25 == 1
    for expected in [(5, 15), (20, 15), (0, 20)]:
        assert (x, y) == expected
        x, y = (r*x+2*s*y) % 25, (r*y+s*x) % 25
    assert (x, y) == (5, 15)


def check_periods(a, b):
    """Check the wider period formula and its prime quotients through 99 digits."""
    modulus = 10**99

    def multiply(left, right):
        x, y = left
        u, v = right
        return (x*u+2*y*v) % modulus, (x*v+y*u) % modulus

    first, second = [power(g.x//100, g.y//100, modulus) for g in (a, b)]
    delta = tuple(v-u for u, v in zip(first, second, strict=True))
    unit = power(1, 1, modulus)
    assert [valuation(n, 2) for n in delta] == [29, 23]
    assert [valuation(n, 5) for n in delta] == [1, 1]
    assert [valuation(unit[0]-1, 2), valuation(unit[1], 2)] == [44, 22]
    cube = multiply(multiply(unit, unit), unit)
    assert (cube[0] % 25, cube[1] % 25) == (1, 10)

    def matches(t, width):
        advanced, step = delta, unit
        while t:
            if t & 1:
                advanced = multiply(advanced, step)
            step = multiply(step, step)
            t >>= 1
        # Two successive equal outputs suffice by the order-two recurrence.
        for start in (delta, multiply(delta, unit)):
            if 4*(advanced[1]-start[1]) % 10**width:
                return False
            advanced = multiply(advanced, unit)
        return True

    for width in range(2, 100):
        period = 3 * 5**(width-2) * 2**max(0, width-53)
        assert matches(period, width)
        for p in (2, 3, 5):
            if period % p == 0:
                assert not matches(period//p, width)
    print("Minimal periods verified through 99 places")


def main():
    raw = Path(__file__).with_name("gfn_family_four_sign_pell24_data.js").read_bytes()
    assert sha256(raw).hexdigest() == PANEL
    data = json.loads(raw.decode().removeprefix("const sieveData = ").rstrip(";\n"))
    shared, pairs = finalists(data)
    a, b = rank(shared, pairs)
    primes = [q for q, _ in data["primes"]]
    assert len(primes) == len(set(primes)) == 628
    first, second = verify(a, primes), verify(b, primes)
    assert a.live ^ b.live == ALL
    assert [(y-x) % 100 for x, y in zip(first, second, strict=True)] == [60, 60, 80]*3
    cycle(a, b)
    check_periods(a, b)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
