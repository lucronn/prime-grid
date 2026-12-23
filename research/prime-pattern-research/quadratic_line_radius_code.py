"""One twisted theta coefficient and sparse decoding on the norm-one circle."""

from collections import Counter
from functools import reduce
from itertools import combinations, product
from math import isqrt
from operator import xor
from time import process_time

from primitive import divide
from quadratic_theta_block import theta
from theta_check import shift_power
from theta_decode import Field


WIDTH = 8192
BATCHES = 2**23 // WIDTH
Q = 2**16
LOW = 0x400007


class CircleField(Field):
    """Use the shared polynomial arithmetic with a separately checked modulus."""

    def __init__(self):
        self.degree = 32
        self.order = 2**32-1
        self.modulus = 2**32+LOW
        half = self.power(2, Q)
        a, b = self.modulus, half ^ 2
        while b:
            a, b = b, divide(a, b)[1]
        # Apply the second half of Rabin's test without reducing a full exponent.
        assert a == 1 and self.power(half, Q) == 2
        assert all((Q+1) % d for d in range(2, isqrt(Q+1)+1))
        self.alpha = self.power(2, Q-1)
        assert self.alpha != 1 and self.power(self.alpha, Q+1) == 1


def artin_schreier_basis(field):
    """Store (image, root) pivots of u -> u²+u, omitting the kernel bit."""
    basis = {}
    for i in range(1, field.degree):
        root = 1 << i
        image = field.mul(root, root) ^ root
        while image.bit_length() in basis:
            row, lift = basis[image.bit_length()]
            image ^= row
            root ^= lift
        assert image
        basis[image.bit_length()] = image, root
    return basis


class Decoder:
    def __init__(self, width, *, signed=False):
        self.field = field = CircleField()
        self.basis = artin_schreier_basis(field)
        if signed:
            # Consecutive signed indices beginning at -floor(width/2).
            self.tags = [field.power(field.alpha, -(width//2))]
            ratio = field.alpha
        else:
            self.tags = [field.alpha]
            step = ratio = field.power(field.alpha, 8)
        for i in range(1, width):
            self.tags.append(field.mul(self.tags[-1], ratio))
            if not signed and i+1 < width:
                ratio = field.mul(ratio, step)
        self.index = {tag: i for i, tag in enumerate(self.tags)}
        assert len(self.index) == width and 0 not in self.index

    def encode(self, support):
        return reduce(xor, (self.tags[i] for i in support), 0)

    def decode(self, value):
        if value == 0:
            return ()
        single = self.index.get(value)
        if single is not None:
            return (single,)
        field = self.field
        conjugate = value
        for _ in range(16):
            conjugate = field.mul(conjugate, conjugate)
        rhs = field.inverse(field.mul(value, conjugate))
        root = 0
        while rhs:
            image, lift = self.basis[rhs.bit_length()]
            root ^= lift
            rhs ^= image
        first = field.mul(value, root)
        i, j = self.index.get(first), self.index.get(first ^ value)
        if i is None or j is None:
            return None
        return (min(i, j), max(i, j))

    def preferred(self, values):
        first_pair = None
        for batch, value in enumerate(values):
            found = self.decode(value)
            if found and len(found) == 1:
                return batch, found[0]
            if found and first_pair is None:
                first_pair = batch, found[0]
        return first_pair


def timing():
    start = process_time()
    decoder = Decoder(WIDTH)
    setup = process_time()-start
    pairs = [(j, WIDTH-1-j) for j in range(BATCHES)]
    reports = [decoder.encode(pair) for pair in pairs]
    start = process_time()
    recovered = [decoder.decode(value) for value in reports]
    elapsed = process_time()-start
    assert recovered == pairs
    print("Width, reports, setup CPU, pair recovery CPU, total CPU",
          WIDTH, BATCHES, setup, elapsed, setup+elapsed)
    return decoder


def tag_checks(decoder):
    field = decoder.field
    assert shift_power(32, LOW, 2**32) == 2
    assert shift_power(32, LOW, Q-1) == field.alpha
    samples = sorted({0, 1, 2, WIDTH-1, *range(0, WIDTH, 131)})
    for c in samples:
        tag = decoder.tags[c]
        assert tag == shift_power(32, LOW, (Q-1)*((2*c+1)**2 % (Q+1)))
        triangular = field.power(field.alpha, (c*(c+1)//2) % (Q+1))
        assert tag == field.mul(field.alpha, field.power(triangular, 8))
        assert field.power(tag, Q+1) == 1
    assert (2*32767+1)**2 % (Q+1) == (2*32769+1)**2 % (Q+1)
    assert all(field.mul(lift, lift) ^ lift == image
               for image, lift in decoder.basis.values())
    print("Modulus, alpha, tags, independent powers, pivots",
          hex(field.modulus), hex(field.alpha), len(decoder.tags), len(samples),
          len(decoder.basis))


def support_checks(decoder):
    stats = Counter()
    singles = set(decoder.tags)
    pairs = set()
    for i, j in combinations(range(128), 2):
        value = decoder.tags[i] ^ decoder.tags[j]
        assert value and value not in singles and value not in pairs
        pairs.add(value)
    for length in range(11):
        for support in combinations(range(10), length):
            value = decoder.encode(support)
            found = decoder.decode(value)
            if length <= 2:
                assert found == support
                stats["within capacity"] += 1
            elif length == 3:
                assert value and (found is None or len(found) == 2)
                stats["triples"] += 1
            if found is not None:
                assert decoder.encode(found) == value
                stats["above capacity reports"] += length > 2
            stats["supports"] += 1
    collisions = []
    for k in range(2, WIDTH):
        found = decoder.decode(decoder.encode((0, 1, k)))
        if found:
            assert len(found) == 2 and not set(found).intersection((0, 1, k))
            collisions.append((k, *found))
            if len(collisions) == 2:
                break
    assert len(collisions) == 2
    k, i, j = collisions[0]
    three = decoder.encode((0, 1, k))
    assert decoder.decode(three) == (i, j)
    assert decoder.decode(three ^ decoder.tags[i]) == (j,)
    assert decoder.decode(three ^ decoder.tags[i] ^ decoder.tags[j]) == ()
    six = collisions[0]+collisions[1]
    assert len(set(six)) == 6 and decoder.encode(six) == 0
    assert decoder.decode(decoder.encode(six[:4])) == tuple(sorted(six[4:]))
    assert decoder.preferred([0, three, decoder.tags[k]]) == (2, k)
    assert decoder.preferred([0, three, decoder.encode((7, 8))]) == (1, i)
    assert decoder.preferred([0, 0]) is None
    print("Distinct pair table, subset controls", len(pairs), dict(stats))
    print("Triple to pair, syndrome, six-set dependence",
          (0, 1, k), (i, j), hex(three), six)


def theta_checks(decoder):
    stats = Counter()
    for k in (2, 3, 4):
        a = 2*4**k-1
        # Bit j is [q^j]. Multiplying by the odd y series uses XOR shifts.
        delta = sum(1 << (x*x) for x in range(1, a+1, 2))
        binary = 0
        for y in range(1, isqrt(a*a//8)+1, 2):
            binary ^= delta << (8*y*y)
        for wheel, u in product((1, 7), range(1, 12, 2)):
            z = (1 << k)*wheel*u
            bound = isqrt((a*a-1)//(2*z*z))
            if bound < 1:
                continue
            total = 0
            support = []
            for c, slope in enumerate(range(1, bound+1, 2)):
                n = a*a-2*(z*slope)**2
                weight = decoder.field.power(decoder.field.alpha, slope*slope)
                if binary >> n & 1:
                    total ^= weight
                if sum(y % 2 for _, y in theta(n)) % 2:
                    support.append(c)
                stats["labels"] += 1
            assert total == decoder.encode(support)
            # Check small supports against the entire target address table.
            decoded = decoder.decode(total)
            if len(support) <= 2:
                assert decoded == tuple(support)
                stats["within capacity"] += 1
            stats["nonzero"] += bool(total)
            stats["batches"] += 1
    assert stats["nonzero"] and stats["within capacity"]
    print("Twisted positive theta", dict(stats))


if __name__ == "__main__":
    code = timing()
    tag_checks(code)
    support_checks(code)
    theta_checks(code)
