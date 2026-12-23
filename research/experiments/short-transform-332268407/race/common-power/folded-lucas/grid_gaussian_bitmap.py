"""Decode a complete prime mask from one shifted window of a real gcd."""
from hashlib import sha256
from math import lcm, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_gaussian_shared import recurrence, start

BITS = 33
RADIX = 1 << BITS
BETA = [(30 << h, (30 << h)+1) for h in range(8)]
NORMS = [a*a+b*b for a, b in BETA]


def rotate(a, b, j, sign):
    shift = BITS << j
    return a-((15*sign*b) << shift), b+((15*sign*a) << shift)


def orientation(r, h, t):
    a, b = BETA[h]
    for j in range(r):
        a, b = rotate(a, b, j, 1 if t & (1 << j) else -1)
    return a, b


def rotation_norm(r):
    return prod(1+(225 << (2*BITS << j)) for j in range(r))


def inverse_window(w, width):
    """Lift W's reciprocal, doubling precision as in grid_sphere_bandrotate."""
    widths = [width]
    while widths[-1] > 64:
        widths.append((widths[-1]+1)//2)
    bits = widths.pop()
    inv = fmpz(pow(int(w % (1 << bits)), -1, 1 << bits))
    while widths:
        width = widths.pop()
        mask = (fmpz(1) << (width-bits))-1
        low_w = w & ((fmpz(1) << width)-1)
        error = (low_w*inv >> bits) & mask
        inv += ((-error*inv) & mask) << bits
        bits = width
    return inv


def decode(window, r, w):
    """Undo W, signed radix carries, and the Walsh transform."""
    size = 1 << r
    modulus = fmpz(1) << (BITS*size)
    word = int(window*inverse_window(w, BITS*size) % modulus)
    data = word.to_bytes((BITS*size+7)//8, "little")
    multipliers = [(-1)**(k//2)*15**k for k in range(r+1)]
    inverses = [pow(m, -1, RADIX) for m in multipliers]
    values = np.empty(size, dtype=np.int64)
    carry = 0
    for block in range(0, size, 8):
        offset = block//8*BITS
        packed = int.from_bytes(data[offset:offset+BITS], "little")
        for mask in range(block, min(block+8, size)):
            bits = mask.bit_count()
            current = (packed & (RADIX-1))+carry
            packed >>= BITS
            value = current*inverses[bits] % RADIX
            if mask and value >= RADIX//2:
                value -= RADIX
            values[mask] = value
            carry = (current-value*multipliers[bits]) >> BITS

    for j in range(r):
        half = 1 << j
        blocks = values.reshape((-1, 2*half))
        left, right = blocks[:, :half], blocks[:, half:]
        diff = left-right
        left += right
        right[:] = diff
    letters = (values+15*size)//(30*size)
    assert letters.min() >= 0 and letters.max() <= 255
    flags = letters.astype(np.uint8)
    pop = np.bitwise_count(flags).astype(np.int64)
    assert np.array_equal(2*values, size*(60*letters+pop-pop[::-1]))
    return flags


def readout(g, r, s, w):
    width = BITS << r
    assert s > width and (g-1) % (1 << (s+1)) == 0
    window = (g >> (s+1)) % (1 << width)
    code = weighted_sum(window, w)
    flags = decode(window, r, w)
    assert code == int(flags.sum())
    return flags


def weighted_sum(window, w):
    modulus = 1 << 28
    bits = int((window >> 1) % modulus)
    return bits*pow(15*int(w % modulus), -1, modulus) % modulus


def control_offset(a, b, scale, q, root):
    """Preserve a and change b by a small positive multiple of 30."""
    rhs = (root*(a+pow(scale, -1, q))-b) % q
    return 30*(1+((rhs*pow(30, -1, q)-1) % q))


def full_controls(r, s, w):
    q = 33_554_509
    root = 10_659_830
    assert fmpz(q).is_prime() and (root*root+1) % q == 0
    assert q > 1 << 25 and 30*q < 1 << 30
    scale = pow(2, s, q)*int(w % q) % q
    size = 1 << r
    # Compute a+ib at both square roots of -1 by complementing t.
    z = np.ones(size, dtype=np.int64)
    for j in range(r):
        half = 1 << j
        shift = root*15*pow(2, BITS << j, q) % q
        z[half:2*half] = z[:half]*(1+shift) % q
        z[:half] = z[:half]*(1-shift) % q
    examined = 0
    hits = []
    for h, (x, y) in enumerate(BETA):
        for offset in range(0, size, 1 << 16):
            end = offset+(1 << 16)
            plus = z[offset:end]*((x+root*y) % q) % q
            minus = z[::-1][offset:end]*((x-root*y) % q) % q
            a = (plus+minus)*pow(2, -1, q) % q
            b = (plus-minus)*pow(2*root, -1, q) % q
            change = control_offset(a, b, scale, q, root)
            assert change.min() > 0 and change.max() <= 30*q
            real = (1+scale*a) % q
            for delta in (change, change-30*q):
                imag = scale*(b+delta) % q
                assert not np.any((real**2+imag**2) % q)
            matches = np.flatnonzero((real**2+(scale*b % q)**2) % q == 0)
            hits.extend((h, offset+int(idx)) for idx in matches)
            examined += len(a)
    assert examined == 8 << r
    assert hits == [(1, 194367)]
    print("Control positions and original hits", examined, hits)


def reduced():
    w = 323323
    verified = []
    joint_time = 0
    for r, shifts in ((1, (71, 73, 79)), (2, (141, 143, 149))):
        c = rotation_norm(r)
        scalar = w*c*lcm(*NORMS)
        for s in shifts:
            scale = w << s
            assert scale**2 % 15 == 1
            labels = []
            controls = []
            flags = np.zeros(1 << r, dtype=np.uint8)
            for h in range(8):
                for t in range(1 << r):
                    a, b = orientation(r, h, t)
                    n = fmpz((1+scale*a)**2+(scale*b)**2)
                    assert n == 1+2*scale*a+scale**2*NORMS[h]*c
                    assert n % 15 == 2 and n < ((1 << (s-1))-1)**4
                    labels.append(n)
                    delta = control_offset(a, b, scale, 29, 12)
                    control = fmpz((1+scale*a)**2+(scale*(b+delta))**2)
                    assert control % 29 == 0 and control < ((1 << (s-1))-1)**4
                    assert (control-n) % (120*scale**2) == 0
                    controls.append(control)
                    if n.is_prime():
                        flags[t] |= 1 << h
                        verified.append((r, s, h, t))
            assert len(set(labels)) == len(labels)
            m = prod(labels)
            begin = process_time()
            x, z = start(scalar, m)
            g = recurrence(x, z, s, m).gcd(m)
            joint_time += process_time()-begin
            expected = prod(n for index, n in enumerate(labels)
                            if flags[index % len(flags)] & (1 << (index//len(flags))))
            assert g == expected
            assert np.array_equal(readout(g, r, s, w), flags)
            other = prod(controls)
            assert (m-other) % (120*scale**2) == 0
            x, z = start(scalar, other)
            assert recurrence(x, z, s, other).gcd(other) == 1
            print("Reduced r, s, prime count, bitmap", r, s, int(np.bitwise_count(flags).sum()),
                  flags.tolist())
    assert verified == [(1, 73, 1, 0), (1, 79, 4, 1), (1, 79, 7, 0),
                        (2, 143, 0, 0), (2, 149, 1, 3), (2, 149, 2, 0), (2, 149, 2, 1)]
    print("Verified positions", verified)
    print("Joint CPU s", joint_time)


def dense_control(r, w):
    """Form the supplied hit sum by factoring the sign pattern into pairs."""
    assert r % 2 == 0
    size = 1 << r
    total = fmpz(0)
    positions = np.arange(size, dtype=np.uint32)
    pairs = np.bitwise_count(positions & (positions >> 1) & 0x55555555)
    expected = np.zeros(size, dtype=np.uint8)
    for h, (a0, b0) in enumerate(BETA):
        mask = ((h+1)*0x9E3779B1) % size
        hits = (pairs+np.bitwise_count(positions & mask)+h) & 1
        expected |= hits << h
        a, b = fmpz(a0), fmpz(b0)
        for j in range(0, r, 2):
            # Sum the four weighted rotations directly for this bit pair.
            u, v = fmpz(0), fmpz(0)
            for t in range(4):
                sign = (-1)**((t == 3)+((mask >> j) & t).bit_count())
                p, q = rotate(a, b, j, 1 if t & 1 else -1)
                p, q = rotate(p, q, j+1, 1 if t & 2 else -1)
                u += sign*p
                v += sign*q
            a, b = u, v
        total += (size*a0-(-1)**h*a)//2
    modulus = fmpz(1) << (BITS*size)
    window = (total % modulus)*(w % modulus) % modulus
    begin = process_time()
    actual = decode(window, r, w)
    elapsed = process_time()-begin
    assert np.array_equal(expected, actual)
    assert weighted_sum(window, w) == int(expected.sum())
    digest = sha256(actual.tobytes()).hexdigest()
    assert digest == "ea363dc532893df4cfff50fe9a7568d1fde2b2eecf5be291a454cba60bbed6c7"
    print("Synthetic bits, set bits, weighted sum, SHA-256, decoder CPU s", 8*size,
          int(np.bitwise_count(actual).sum()), int(actual.sum()), digest, elapsed)


def target():
    s = 83_090_433
    r = 20
    w = fmpz.primorial_ui(1 << 25)//30
    assert w.bit_length() == 48_402_915 and (w % 15)*pow(2, s, 15) % 15 == 4
    assert s > (BITS << r)
    assert 7658*(1 << r) < RADIX and 255*(1 << r) < 1 << 28
    log_two = arb(2).log()
    log_c = sum((1+arb(225)*arb(2)**(2*BITS << j)).log() for j in range(r))
    log_scale = s*log_two+arb(w).log()
    leading = [2*log_scale+log_c+arb(n).log() for n in NORMS]
    digits = [(x/arb(10).log()).floor().unique_fmpz()+1 for x in leading]
    for x, d in zip(leading, digits):
        assert d-1 < x/arb(10).log()-arb(2)**-90
        assert x/arb(10).log()+arb(2)**-90 < d
    assert min(digits) == 100_000_001 and max(digits) == 100_000_006
    assert max(leading)/log_two+arb(2)**-90 < 4*(s-2)
    assert (log_c+arb(min(NORMS)).log())/(2*log_two) > 34_603_058
    scalar_bits = (arb(w).log()+log_c+arb(lcm(*NORMS)).log())/log_two
    print("Target digits, log2 scalar, recurrence steps", digits, scalar_bits, 2*s-4)
    dense_control(r, w)
    full_controls(r, s, w)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    ctx.prec = 144
    ctx.threads = 1
    reduced()
    target()
