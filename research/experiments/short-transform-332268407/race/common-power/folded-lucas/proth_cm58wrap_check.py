"""Independent long-period check of a collision in thirty exact end bits."""

from functools import lru_cache
from math import isqrt, lcm
from time import process_time

from proth_diffusion_fareyboxzeros import primes
from proth_diffusion_model import ctx, fmpz, np


@lru_cache(None)
def restricted(b):
    """One full period from the binary multiplicities of every part."""
    odd = lcm(*(j//(j & -j) for j in range(1, b+1)))
    height = sum(j & -j for j in range(1, b+1))
    period = odd << (height-1).bit_length()
    mask = (1 << period)-1
    bits = 1
    for j in range(1, b+1):
        step = j
        while step < period:
            bits ^= (bits << step) & mask
            step *= 2
    raw = bits.to_bytes((period+7)//8, "little")
    return np.unpackbits(np.frombuffer(raw, dtype=np.uint8), bitorder="little")[:period]


def coefficient(t, b):
    root = isqrt(24*t+1)
    if b == 0:
        return int(root**2 == 24*t+1)
    row = restricted(b)
    period = len(row)
    first, stop = -((root-1)//6), (root+1)//6+1
    length = (stop-first) % (4*period)
    start = first % (2*period)
    bit = 0
    for offset in range(0, length, 65536):
        j = start+np.arange(offset, min(offset+65536, length))
        bit ^= int(np.bitwise_xor.reduce(row[(t % period-j*(3*j-1)//2) % period]))
    return bit


def endpoints(n):
    values = np.zeros((15, 2), dtype=np.uint8)
    for b in range(15):
        for a in range(15-b):
            for m in range(15-b-a):
                for r in [1, 2]:
                    values[m+b+a, r-1] ^= coefficient(m*n+3*a+r, b)
    return np.packbits(values).tobytes().hex()


def check_rough(multipliers):
    limit = 1 << 25
    start = 1 << 16
    primorial = fmpz.primorial_ui(start)
    assert all(primorial.gcd(1+(k << 295)) == 1 for k in multipliers)
    count = 0
    while start < limit:
        stop = min(start+(1 << 20), limit)
        p = primes(start, stop)
        count += len(p)
        scale = np.ones_like(p)
        for bit in bin(295)[2:]:
            scale = scale*scale % p
            if bit == "1":
                scale = 2*scale % p
        for k in multipliers:
            assert not ((1+(k % p)*scale) % p == 0).any()
        start = stop
    print("Prime divisors tested above 65536 per candidate", count)


if __name__ == "__main__":
    start = process_time()
    ctx.threads = 1
    indices = (8_397_179, 8_411_088)
    multipliers = [29*(3073+6*i)**2 for i in indices]
    check_rough(multipliers)
    for i, k, expected in zip(indices, multipliers, (False, True), strict=True):
        n = 1+(k << 295)
        assert k < 1 << 295 and n % 24 == 17
        proth = pow(3, (n-1)//2, n) == n-1
        assert expected == proth == bool(fmpz(n).is_prime())
        word = endpoints(n)
        assert word == "c14d2650"
        print("Index, bits, prime, end word", i, n.bit_length(), proth, word)
    print("Maximum period, CPU seconds", max(len(restricted(b)) for b in range(1, 15)),
          process_time()-start)
