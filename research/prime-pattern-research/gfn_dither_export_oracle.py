"""Exact signed-digit oracle and damaged checkpoint controls for the wide export."""

from math import prod
from random import Random
from struct import pack, pack_into, unpack_from
import subprocess


# Keep the input basis and quartet_lazy_validate.cpp's original basis
# independent of the generated export tables.
DITHER = (2130706433, 2113929217, 1012924417, 1004535809, 998244353,
          985661441, 975175681, 962592769, 950009857, 943718401, 935329793)
WIDE = (2130706433, 2113929217, 2088763393, 2013265921, 1811939329, 1711276033)


def image(digits):
    data = bytearray()
    for q in DITHER:
        scale = pow(2, -64, q)
        data.extend(pack(f"<{len(digits)}I", *(x*scale % q for x in digits)))
    data.extend(x & 1 for x in digits)
    return data


def split(x, radix):
    quotient, digit = divmod(x, radix)
    if 2*digit >= radix:
        return quotient+1, digit-radix
    return quotient, digit


def evaluate(digits, radix):
    value = 0
    for x in reversed(digits):
        value = value*radix+x
    return value


def expected(digits, c):
    # Split both limbs before propagating the adjacent carry. The wrap
    # subtracts the last carry because C^(2n) = -1 in the target ring.
    limbs = []
    incoming = 0
    for x in digits:
        v, low = split(x, c)
        outgoing, high = split(v, c)
        limbs.extend((low+incoming, high))
        incoming = outgoing
    limbs[0] -= incoming
    difference = evaluate(digits, c*c)-evaluate(limbs, c)
    if difference != incoming*(c**len(limbs)+1):
        raise ArithmeticError("incorrect signed wrap in export oracle")
    return b"".join(pack(f"<{len(limbs)}I", *(x % q for x in limbs)) for q in WIDE)


def valid_images(n, c, limit):
    yield "zero", [0]*n
    yield "negative unit", [-1]+[0]*(n-1)
    half = c//2
    base = c*c
    # Include both sides of every signed half tie, including simultaneous
    # ties at the low limb and the high limb.
    edges = [sign*(center+delta) for sign in (-1, 1)
             for center in (0, half, c, base//2, base, limit-1)
             for delta in (-1, 0, 1)]
    edges.extend(v*c+u for v in (-c, -half-1, -half, -half+1, -1,
                                 0, 1, half-1, half, half+1, c)
                 for u in (-half, -half+1, -1, 0, 1, half-1))
    edges.extend((base, half-1, -base, -half))
    rng = Random(2026122119)
    for sign in (-1, 1):
        digits = [rng.randint(-limit, limit) for _ in range(n)]
        digits[1:1+len(edges)] = edges
        digits[0] = -half if sign == 1 else half-1
        digits[-1] = sign*limit
        yield f"wrap {sign}", digits
    yield "alternating bounds", [limit, -limit]*(n//2)
    yield "random", [rng.randint(-limit, limit) for _ in range(n)]


def damaged_images(n, limit):
    rng = Random(2026122120)
    digits = [rng.randint(-limit, limit) for _ in range(n)]
    clean = image(digits)
    yield "truncated field", clean[:4*n*len(DITHER)-1]
    yield "truncated parity", clean[:-1]
    yield "extra byte", clean+b"\0"
    for j, q in enumerate(DITHER):
        # Hit the first and last position as well as interior positions.
        i = j*(n-1)//(len(DITHER)-1)
        offset = 4*(j*n+i)
        word, = unpack_from("<I", clean, offset)
        for issue, replacement in (("wrong", (word+1) % q), ("noncanonical", word+q)):
            broken = clean.copy()
            pack_into("<I", broken, offset, replacement)
            yield f"{issue} field {j}", broken
    for index, mask in ((0, 1), (n-1, 1), (n//2, 2), (n//2+1, 128)):
        broken = clean.copy()
        broken[4*n*len(DITHER)+index] ^= mask
        yield f"parity {index}", broken
    # A doubled CRT product aliases zero in six fields and in parity.
    # All eleven words are individually canonical on these invalid images.
    for magnitude in (limit+1, 2*prod(DITHER[:6]), 2*prod(DITHER[2:8])):
        for sign in (-1, 1):
            broken = digits.copy()
            broken[-1] = sign*magnitude
            yield f"out of range {broken[-1]}", image(broken)


def run(binary, d, n, *, shift=8):
    """Exercise one n=256 export program compiled for the supplied D."""
    if n != 256:
        raise ValueError("the export fixtures use 256 signed digits")
    c = (d << shift)**2
    base = c*c
    limit = base+(base >> 19)+46000

    def check(label, data, status, output):
        result = subprocess.run([binary], input=data, capture_output=True, timeout=5)
        if result.returncode != status:
            raise AssertionError(f"{label}: status {result.returncode}, expected {status}, "
                                 f"stderr {result.stderr[:240]!r}")
        if result.stdout != output:
            i = next((i for i, (x, y) in enumerate(zip(result.stdout, output)) if x != y),
                     min(len(result.stdout), len(output)))
            raise AssertionError(f"{label}: output mismatch at byte {i}, "
                                 f"received {len(result.stdout)}, expected {len(output)}")

    valid = rejected = 0
    for label, digits in valid_images(n, c, limit):
        if len(digits) != n or max(map(abs, digits)) > limit:
            raise ArithmeticError(f"invalid fixture {label}")
        check(label, image(digits), 0, expected(digits, c))
        valid += 1
    for label, data in damaged_images(n, limit):
        check(label, data, 2, b"")
        rejected += 1
    print("D, exact exports, wide words, rejected images", d, valid, 2*n*len(WIDE)*valid, rejected)
    return valid, rejected
