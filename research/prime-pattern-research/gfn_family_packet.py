"""Lossless space required for the eleven residues in a forward column packet."""

from fractions import Fraction
from itertools import product
from math import isqrt, log2, prod
from random import Random

from flint import fmpz_mat, fmpz
from gfn_discovery_parity_grid import PRIMES, T, VARIABLE, axis
from gfn_discovery_parity_transform import LOWEST


def bound():
    assert len(PRIMES) == 64 and tuple(sorted(PRIMES, reverse=True)) == PRIMES
    assert T == prod(PRIMES[:6])
    # A verified minimum on the 32-bit public grid applies to any subset.
    lower = (T*LOWEST-1)//638
    r = isqrt(isqrt(lower))//2
    assert (2*r)**4 <= lower < (2*r+2)**4 and 4*r < 1 << 158 < LOWEST
    count = Fraction(314, 100)**2*(r-1)**4/2
    assert count > 1 << 327
    upper = prod(PRIMES[:11])
    print("Radius, lower cardinality bits, raw joint range upper bits",
          r, log2(count), log2(upper))
    for j in (1, 2, 4, 8, 16, 32, 64, 128):
        required = (count.numerator**j//count.denominator**j).bit_length()
        print("Outputs, bits required, 32-bit words required vs ten per output",
              j, required, (required+31)//32, 10*j)
    return r


LOW = (1 << 28)-1
WORD = (1 << 32)-1


def pair(a, b, q):
    """Two canonical words in one 61-bit code."""
    if not (0 <= a < q and 0 <= b < q):
        raise ValueError("Expected canonical input")
    high = (a >> 28)+5*(b >> 28)
    return (a & LOW) | ((b & LOW) << 28) | (high << 56)


def unpack(value, q):
    high = value >> 56
    if not 0 <= high < 25:
        raise ValueError("Unused high pair")
    top = (13*high) >> 6
    a = (value & LOW) | ((high-5*top) << 28)
    b = ((value >> 28) & LOW) | (top << 28)
    if a >= q or b >= q:
        raise ValueError("Unused field value")
    return a, b


def packets():
    rng = Random(20261223021)
    assert max(PRIMES) <= 5 << 28
    assert all((13*x) >> 6 == x//5 for x in range(25))
    pairs = rejected = 0
    for q in PRIMES:
        ends = [x for h in range(5) for x in (h << 28, min((h+1) << 28, q)-1) if x < q]
        for a, b in product(ends, repeat=2):
            z = pair(a, b, q)
            assert z.bit_length() <= 61 and unpack(z, q) == (a, b)
            pairs += 1
        for z in [i << 56 for i in range(25, 32)] + [(q & LOW) | ((q >> 28) << 56)]:
            try:
                unpack(z, q)
            except ValueError:
                rejected += 1
            else:
                raise AssertionError("Invalid encoding accepted")
    for start in range(len(PRIMES)):
        fields = [PRIMES[(start+i) % len(PRIMES)] for i in range(11)]
        for trial in range(16):
            inputs = [(rng.randrange(q), rng.randrange(q)) if trial else (q-1, q-1)
                      for q in fields]
            bits = sum(pair(a, b, q) << (61*i) for i, ((a, b), q)
                       in enumerate(zip(inputs, fields, strict=True)))
            words = [(bits >> (32*j)) & WORD for j in range(21)]
            assert words[-1] < 1 << 31
            for i, q in enumerate(fields):
                index, shift = divmod(61*i, 32)
                local = sum(word << (32*j) for j, word in enumerate(words[index:index+3]))
                code = (local >> shift) & ((1 << 61)-1)
                assert unpack(code, q) == inputs[i]
        assert prod(2*q-1 for q in fields)**2 > 1 << 672
    print("Endpoint pairs, invalid codes rejected, full 21-word packet checks",
          pairs, rejected, len(PRIMES)*16)


def encode_lane(values, q):
    """Reference bit layout for one lane. An implementation can stream 32-bit pieces."""
    if len(values) != 16 or any(not 0 <= x < q for x in values):
        raise ValueError("Expected 16 canonical residues")
    if q < 1 << 30:
        code = sum(x << (30*i) for i, x in enumerate(values))
        return code.to_bytes(60, "little")
    code = sum(pair(values[i], values[i+1], q) << (61*(i//2)) for i in range(0, 16, 2))
    return code.to_bytes(61, "little")


def decode_lane(data, q):
    """Reconstruct using at most three adjacent words for any component."""
    if len(data) != 60+int(q >= 1 << 30):
        raise ValueError("Wrong lane size")
    width = 30 if len(data) == 60 else 61
    output = []
    for bit in range(0, len(data)*8, width):
        offset, shift = divmod(bit, 32)
        word = int.from_bytes(data[4*offset:4*offset+12], "little")
        value = (word >> shift) & ((1 << width)-1)
        if width == 61:
            output.extend(unpack(value, q))
        elif value < q:
            output.append(value)
        else:
            raise ValueError("Unused residue")
    return output


def warp_check():
    rng = Random(20261223022)
    counts = {60: 0, 61: 0}
    for q in PRIMES:
        data = [[rng.randrange(q) for _ in range(16)] for _ in range(32)]
        data[0], data[31] = [0]*16, [q-1]*16
        codes = [encode_lane(values, q) for values in data]
        size = len(codes[0])
        # Even an arbitrary joint code for all 32 lanes needs this many
        # 256-bit sectors in the worst case over all canonical tuples.
        assert 1 << (256*(size-1)) < q**512 <= 1 << (256*size)
        counts[size] += 1
        chunks = [(4*i, 4) for i in range(15)]
        if size == 61:
            chunks.append((60, 1))
        image = bytearray(32*size)
        used = set()
        sectors = 0
        for offset, length in chunks:
            touched = set()
            for lane, code in enumerate(codes):
                first = 32*offset+lane*length
                for j in range(length):
                    assert first+j not in used
                    used.add(first+j)
                    touched.add((first+j)//32)
                    image[first+j] = code[offset+j]
            assert len(touched) == length
            sectors += len(touched)
        assert len(used) == len(image) and sectors == size
        assert len({(i+1)//32 for i in range(len(image))}) == size+1
        for lane, expected in enumerate(data):
            recovered = bytearray()
            for offset, length in chunks:
                first = 32*offset+lane*length
                recovered.extend(image[first:first+length])
            assert decode_lane(recovered, q) == expected
        recovered[-1] ^= 128
        try:
            assert decode_lane(recovered, q) != data[-1]
        except ValueError:
            pass
    assert counts == {60: 55, 61: 9}
    print("Field warps by sectors, decoded values", counts, len(PRIMES)*512)


def ownership():
    """Check sector intersections of 512 by 16 column jobs and 4096-word rows."""
    assert all(q > 1 << 30 for q in PRIMES[:6])
    assert all(VARIABLE[i] < 1 << 30 for _, triple in axis() for i in triple)
    # Physical middle permutation. Each row reads 128 tiles of 32 words.
    rows = [(i >> 1) ^ (511 if i & 1 else 0) for i in range(512)]
    assert sorted(rows) == list(range(512))
    edges = 0
    for half in (0, 1):
        touched = {row: set() for row in rows}
        for warp in range(16):
            for register in range(16):
                addresses = set()
                for lane in range(32):
                    thread = 32*warp+lane
                    row = 32*register+thread//16
                    address = 32*row+16*half+lane%16
                    touched[row].add(address)
                    addresses.add(address//8)
                assert len(addresses) == 4
        for row in rows:
            assert touched[row] == set(range(32*row+16*half, 32*row+16*half+16))
            assert len({x//8 for x in touched[row]}) == 2
            edges += 1
    edges *= 11*128
    assert edges*16 == 11*(1 << 21)
    print("Current edges, two-sided sector lower bound, bytes", edges, 4*edges, 128*edges)
    for width in (16, 32, 64, 128, 256):
        uncompressed = width//8
        guarded = smaller = 0
        for q in PRIMES:
            guard = q**(3*width) >= 1 << (256*(3*uncompressed-1))
            # Check the direct inequality at every possible exclusive allocation.
            direct = all(q**(3*width) >= 1 << (256*(2*uncompressed+exclusive))
                         for exclusive in range(uncompressed))
            assert direct == guard
            guarded += guard
            smaller += q**width <= 1 << (256*(uncompressed-1))
        print("Values per intersection, fields protected, fields fitting fewer exclusive sectors",
              width, guarded, smaller)
        if width <= 32:
            assert (guarded, smaller) == (64, 0)
        if width == 128:
            assert smaller == 55
        if width == 256:
            assert smaller == 64


def grouped():
    """One hypothetical writer for four existing half-columns, readers still per row."""
    rng = Random(20261223023)
    saved = 0
    for q in PRIMES:
        if q >= 1 << 30:
            continue
        rows = [[rng.randrange(q) for _ in range(64)] for _ in range(2)]
        block = bytearray(480)
        reads = [set(), set()]
        for r, values in enumerate(rows):
            for lane in range(4):
                data = encode_lane(values[16*lane:16*lane+16], q)
                start = 240*r+60*lane
                block[start:start+60] = data
        for r, values in enumerate(rows):
            decoded = []
            for lane in range(4):
                start = 240*r+60*lane
                reads[r].update(x//32 for x in range(start, start+60))
                decoded.extend(decode_lane(block[start:start+60], q))
            assert decoded == values and len(reads[r]) == 8
        assert reads[0] & reads[1] == {7} and len(block) == 15*32
        saved += 32-len(block)//32-sum(map(len, reads))
    assert saved == 55
    print("One 64-value writer/reader intersection with two receivers: 15 stores + 16 reads")
    for large in (6, 7, 8):
        old = 128*11
        reduced = 2*(60*11+large)
        assert old-reduced == 8*11-2*large
        print("Large fields, same-owner and regrouped request savings percent", large,
              100*(old-reduced)/old, 100*(11-large)/(32*11))


def norm(values):
    a, b, c, d = values
    first = a*a-c*c+2*b*d
    second = 2*a*c-b*b+d*d
    result = first**2+second**2
    assert result <= sum(x*x for x in values)**2
    assert (result == 0) == (not any(values))
    return result


def determinant(values):
    a, b, c, d = values
    return int(fmpz_mat([[a, -d, -c, -b], [b, a, -d, -c],
                         [c, b, a, -d], [d, c, b, a]]).det())


def evaluate(coefficients, root, q):
    value = 0
    for x in reversed(coefficients):
        value = (value*root+x) % q
    return value


def tiny():
    roots = ((-2, 17), (-4, 257))
    assert all(pow(z, 4, q) == q-1 for z, q in roots)
    images = set()
    for x in product(range(-4, 5), repeat=4):
        assert norm(x) == determinant(x)
        if sum(t*t for t in x) <= 16:
            image = tuple(evaluate(x, z, q) for z, q in roots)
            assert image not in images
            images.add(image)
    # Outside the ball, X^2+6X+8 vanishes on both chosen roots.
    collision = (8, 6, 1, 0)
    assert norm(collision) == 17*257 and all(not evaluate(collision, z, q) for z, q in roots)
    assert all(evaluate((4, 3, 1, 0), z, q) == evaluate((-4, -3, 0, 0), z, q)
               for z, q in roots)
    assert (2*4)**4 < 17*257 < (2*5)**4
    # Invalid eighth roots violate injectivity already on the radius-one ball.
    assert all(evaluate((1, 0, 0, 0), -1, q) == evaluate((0, -1, 0, 0), -1, q)
               for _, q in roots)
    print("Independent determinants, distinct tiny tuples and controls", 9**4, len(images), 2)


def transform_check(r):
    rng = Random(20261223020)
    checked = 0
    for index, q in enumerate(PRIMES):
        assert fmpz(q).is_prime() and (q-1) % 1024 == 0
        w = next(pow(u, (q-1)//1024, q) for u in range(2, 1000)
                 if pow(u, (q-1)//2, q) == q-1)
        assert pow(w, 512, q) == q-1
        j = 1 << (index % 8)
        # A coset consisting of all j roots with the same j-th power.
        first = 2*rng.randrange(512//j)+1
        roots = [pow(w, first+i*(1024//j), q) for i in range(j)]
        assert len(set(roots)) == j and len({pow(u, j, q) for u in roots}) == 1
        z = pow(roots[0], 128, q)
        assert pow(z, 4, q) == q-1
        full = [0]*512
        short = []
        scale = rng.randrange(1, q)
        for i in range(j):
            point = tuple(rng.randint(-(r//2), r//2) for _ in range(4))
            assert sum(x*x for x in point) <= r*r
            # Include both signs at the exact ball boundary.
            if i == 0:
                point = ((-1)**index*r, 0, 0, 0)
            assert norm(point) == determinant(point)
            values = [2*(r+x) for x in point]
            full[i::128] = values
            short.append(evaluate(values, z, q))
        for u in roots:
            direct = evaluate(full, u, q)*scale % q
            assert direct == evaluate(short, u, q)*scale % q
            checked += 1
    print("Field primes, fully compared outputs", len(PRIMES), checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable cardinality checks")
    radius = bound()
    tiny()
    transform_check(radius)
    packets()
    warp_check()
    ownership()
    grouped()
