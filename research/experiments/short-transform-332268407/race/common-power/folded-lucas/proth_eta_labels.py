"""Decode the eligible-label screen from independent fixed-width binomial blocks."""

from hashlib import sha256
from math import ceil, exp, gcd, log, log1p, prod
import subprocess
import sys
from time import perf_counter, process_time

from proth_eta_decode import decode


EXPONENT = 332_192_807
COUNT = 1 << 26
SPAN = 2048
BLOCKS = COUNT//SPAN
HEIGHT = 1088
WIDTH = 2*HEIGHT//8
MASK_BYTES = COUNT//8
STREAM_SHA = "3f100ad00d86b034d6b09f8e43be38fa51ef110ca1a926fa57fd94ca2bdee3be"


def encode(mask):
    """Form the canonical input from registered witnesses, in the parent only."""
    from proth_eta_band34 import residues

    terms = [(0, 1)]*BLOCKS
    for t, p, residue in residues(mask):
        block = t//SPAN
        u, v = terms[block]
        terms[block] = (u*p+residue*v, v*p)
    bits = max(v.bit_length() for _, v in terms)
    assert bits == 1073 and bits <= HEIGHT and 2*HEIGHT <= EXPONENT
    modulus = 1 << (2*HEIGHT)
    stream = bytearray()
    for u, v in terms:
        packed = (1+(u % v)*pow(v, -1, modulus)) % modulus
        stream.extend(packed.to_bytes(WIDTH, "little"))
    assert sha256(stream).hexdigest() == STREAM_SHA
    print("Blocks, maximum height, bytes, digest", BLOCKS, bits, len(stream), STREAM_SHA,
          flush=True)
    return stream


def positions(mask, start):
    """Emit the offsets of set bits in a little-endian slice."""
    for i, byte in enumerate(mask[start//8:(start+SPAN)//8]):
        while byte:
            bit = byte & -byte
            yield 8*i+bit.bit_length()-1
            byte -= bit


def distribute(labels, z, v, hits):
    """Split v among exactly the labels whose offset equals z at a divisor."""
    if v == 1:
        return
    if len(labels) <= 18:
        for j in labels:
            part = gcd(z-j, v)
            if part > 1:
                hits[j] = part
                v //= part
                if v == 1:
                    return
                z %= v
        raise ValueError("denominator has a factor outside the supplied block")

    mid = len(labels)//2
    left, right = labels[:mid], labels[mid:]
    value = 1
    for j in left:
        value = value*(z-j) % v
    a = gcd(value, v)
    b = v//a
    distribute(left, z % a, a, hits)
    distribute(right, z % b, b, hits)


def recover(mask, stream):
    """Only the candidate mask, exponent and coefficient bits are needed."""
    if len(mask) != MASK_BYTES or len(stream) != BLOCKS*WIDTH:
        raise ValueError("incorrect mask or coefficient stream size")
    for block in range(BLOCKS):
        start = SPAN*block
        raw = stream[block*WIDTH:(block+1)*WIDTH]
        _, v = decode(raw, HEIGHT)
        if v == 1:
            continue
        z = ((-2-pow(2, -EXPONENT, v))*pow(3, -1, v)-start) % v
        hits = {}
        distribute(list(positions(mask, start)), z, v, hits)
        if prod(hits.values()) != v:
            raise ArithmeticError("incomplete group decomposition")
        for offset, part in hits.items():
            yield start+offset, part


def stream_labels():
    mask = sys.stdin.buffer.read(MASK_BYTES)
    raw = sys.stdin.buffer.read(BLOCKS*WIDTH+1)
    elapsed = perf_counter()
    cpu = process_time()
    output = bytearray()
    for t, part in recover(mask, raw):
        size = (part.bit_length()+7)//8
        output.extend(t.to_bytes(4, "little"))
        output.extend(size.to_bytes(2, "little"))
        output.extend(part.to_bytes(size, "little"))
    print("Decode and assign CPU, elapsed seconds", round(process_time()-cpu, 4),
          round(perf_counter()-elapsed, 4), file=sys.stderr)
    sys.stdout.buffer.write(output)


def sieve_limit():
    from proth_eta_band34 import STATS
    from proth_eta_stages import GAMMA, TEST

    seconds = 365*86_400
    yearly = seconds*STATS[0]/25.612

    def years(bits):
        probability = exp(float(GAMMA))*bits/EXPONENT
        count = ceil(log(0.5)/log1p(-probability))
        return count*TEST/seconds

    def prime_floor(bits):
        return 2**bits/(bits*log(2))

    for speed in (1, 1000, 10**6):
        # Grant the entire prior interval for free and ignore implementation limits.
        latest = max(b for b in range(34, 140) if prime_floor(b)-2**34 < yearly*speed)
        assert latest < 139
        print("Speed factor, maximum full depth, modeled direct GPU-years at that depth",
              speed, latest, round(years(latest)))
    assert years(83) > 110_663 > years(84)
    print("Minimum rate multiplier for 84 bits within a year", (prime_floor(84)-2**34)/yearly)


def replay():
    from proth_eta_band34 import LIVE, MASK_SHA, current_mask, records, selected

    mask = current_mask()
    stream = encode(mask)
    reply = subprocess.run([sys.executable, "-B", __file__, "--stream"], input=mask+stream,
                           stdout=subprocess.PIPE, check=True).stdout
    # Independent product per label from the original list of individual primes.
    expected = {}
    for t, p in records():
        if selected(mask, t):
            expected[t] = expected.get(t, 1)*p
    assert len(expected) == 463_838
    offset = 0
    for label, factor in sorted(expected.items()):
        t = int.from_bytes(reply[offset:offset+4], "little")
        size = int.from_bytes(reply[offset+4:offset+6], "little")
        offset += 6
        part = int.from_bytes(reply[offset:offset+size], "little")
        offset += size
        assert (t, part) == (label, factor)
        mask[t//8] &= ~(1 << (t % 8))
    assert offset == len(reply)
    assert sha256(mask).hexdigest() == MASK_SHA
    assert int.from_bytes(mask, "little").bit_count() == LIVE
    print("Recovered hits, live, survivor digest", len(expected), LIVE, MASK_SHA)
    sieve_limit()


if __name__ == "__main__":
    if sys.argv[1:] == ["--stream"]:
        stream_labels()
    elif not sys.argv[1:]:
        replay()
    else:
        raise SystemExit("expected no arguments or --stream")
