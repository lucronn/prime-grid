"""A dense 2^23-position interval for 100-million-digit Proth candidates."""
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_radial_common_budget import BANDWIDTH, YEAR
from grid_radial_common_density import N
from principal_factorial_screen import remainder_tree

DEPTH = 23
B = 1 << DEPTH
CUTOFF = 2*B
MASK = Path(__file__).with_suffix(".mask")
# From an independent GMP replay using products of sibling subtrees.
AT_B = "6c593b7474bc3e3290419f640ec3a948682b16dfebe808d064682b1e02f026fa"
AT_CUTOFF = "f1e7049e64fceba21aca4cf545bf6d549711c5c7e79ee88c22958f64b99663d7"
BASE_DIGEST = "ac1904bb92ec8eab9765376831afa08eb1ec2ccdf9d7d7fcdc428468f74c458b"


def odd_primes(limit):
    flags = np.ones((limit+1)//2, dtype=bool)
    flags[0] = False
    for p in range(3, isqrt(limit)+1, 2):
        if flags[p//2]:
            flags[p*p//2::p] = False
    return 2*np.flatnonzero(flags)+1


def parameters():
    """L has the largest power of each prime that fits in 1..B."""
    primes = odd_primes(CUTOFF)
    powers = np.where(primes <= B, primes, 1)
    extra = 1
    for index in range(primes.searchsorted(isqrt(B)+1)):
        p = int(primes[index])
        while powers[index]*p <= B:
            powers[index] *= p
            extra *= p
    assert np.all((powers <= B) & (powers*primes > B))
    multiple = fmpz.primorial_ui(B) * (1 << (DEPTH-1)) * extra
    shift = N + DEPTH - (multiple.bit_length()-1)
    center = multiple << shift
    assert (multiple.bit_length(), shift) == (12_101_880, 320_090_954)
    assert center.bit_length() == N+DEPTH+1 and 2*shift > center.bit_length()
    assert N*arb(2).log() > 100_000_000*arb(10).log()
    assert (N+DEPTH+1)*arb(2).log() < 100_000_008*arb(10).log()
    print("Bits in L, shift, bits in T", multiple.bit_length(), shift, center.bit_length())
    return primes, powers, center


def reduce_blocks(center, moduli):
    """Compute T mod p^(e+1) at once. Limit the number of live tree nodes."""
    size = 2048
    blocks = [moduli[i:i+size] for i in range(0, len(moduli), size)]
    level = [prod(map(int, block), start=fmpz(1)) for block in blocks]
    tree = []
    while len(level) > 1:
        if len(level) % 2:
            level.append(fmpz(1))
        tree.append(level)
        level = [a*b for a, b in zip(level[::2], level[1::2])]
    values = [center % level[0]]
    while tree:
        values = [values[i//2] % m for i, m in enumerate(tree.pop())]
    result = np.empty(len(moduli), dtype=np.int64)
    for index, block in enumerate(blocks):
        result[index*size:(index+1)*size] = remainder_tree(block, values[index])
    return result


def screen(primes, powers, center):
    remainders = reduce_blocks(center, primes*powers)
    assert np.all(remainders % powers == 0)
    units = primes - remainders//powers
    assert np.all((units > 0) & (units < primes))
    indices = units*powers
    keep = np.ones(B, dtype=bool)
    boundary = primes.searchsorted(B)
    for end, expected in [(boundary, AT_B), (len(primes), AT_CUTOFF)]:
        hits = indices[:end]
        hits = hits[hits <= B]
        keep[hits-1] = False
        packed = np.packbits(keep, bitorder="little").tobytes()
        assert sha256(packed).hexdigest() == expected
        print("Odd primes, hits, distinct removed, remaining",
              end, len(hits), B - keep.sum(), keep.sum())
    return keep, indices


def bases(keep, primes, center):
    """First negative Jacobi sign for each survivor, from small primes above B."""
    selected = np.zeros(B, dtype=np.uint8)
    # For r>B, d<r and (r/n)=(n/r)=(d/r)((d+T)/r).
    trials = primes[primes.searchsorted(B):][:64]
    modulus = prod(map(int, trials), start=fmpz(1))
    reduced = center % modulus
    pending = []
    for i, prime in enumerate(trials, 1):
        p = int(prime)
        offset = int(reduced % p)
        if i <= 8:
            signs = np.full(p, -1, dtype=np.int8)
            signs[0] = 0
            roots = np.arange(1, (p+1)//2, dtype=np.int64)
            roots *= roots
            roots %= p
            signs[roots] = 1
            del roots
            symbols = signs[1:B+1] * np.roll(signs, -offset)[1:B+1]
            assert np.all(symbols[keep] != 0)
            selected[keep & (selected == 0) & (symbols < 0)] = i
            del symbols, signs
            if i == 8:
                pending = (np.flatnonzero(keep & (selected == 0))+1).tolist()
        else:
            pending_next = []
            for d in pending:
                sign = fmpz(d*(d+offset)).jacobi(p)
                assert sign != 0
                if sign == -1:
                    selected[d-1] = i
                else:
                    pending_next.append(d)
            pending = pending_next
            if not pending:
                break
    assert np.array_equal(selected != 0, keep)
    counts = np.bincount(selected, minlength=i+1)[1:].tolist()
    print("Proth bases and counts", list(zip(trials[:i].tolist(), counts, strict=True)))
    assert sha256(selected).hexdigest() == BASE_DIGEST
    print("SHA256 of 1-based uint8 base indices, zero for exclusions", BASE_DIGEST)
    return trials[:i], selected


def verify(center, primes, indices, keep, trials, selected):
    """Full-width arithmetic at boundary positions and at actual exclusions."""
    for region in (primes < B, primes > B):
        hits = np.flatnonzero(region & (indices <= B))
        for i in (hits[0], hits[-1]):
            d = int(indices[i])
            n = 1 + center//d
            assert center % d == 0 and not keep[d-1] and n % int(primes[i]) == 0
            print("Excluded d, divisor", d, int(primes[i]))
    live = np.flatnonzero(keep)
    for i in (live[0], live[-1], selected.argmax()):
        d = int(i)+1
        p = int(trials[selected[i]-1])
        n = 1 + center//d
        assert center % d == 0 and fmpz(p).jacobi(n) == -1
        print("Survivor d, bits, base", d, n.bit_length(), p)
    bins = [int(keep[2**j-1::2**(j+1)].sum()) for j in range(DEPTH+1)]
    assert sum(bins) == keep.sum()
    print("Counts by v2(d)", bins)
    # Each residue of a product of k labels has at least k*N bits of capacity.
    traffic = 2*((N*sum(bins))//8)*(N-1)
    print("Dense uncompressed, read/write bytes, years at 320 GB/s",
          traffic, traffic/(BANDWIDTH*YEAR))


def main():
    start = process_time()
    primes, powers, center = parameters()
    generated = process_time()
    keep, indices = screen(primes, powers, center)
    screened = process_time()
    trials, selected = bases(keep, primes, center)
    chosen = process_time()
    verify(center, primes, indices, keep, trials, selected)
    packed = np.packbits(keep, bitorder="little").tobytes()
    if MASK.exists():
        assert MASK.read_bytes() == packed
    else:
        with MASK.open("xb") as stream:
            stream.write(packed)
    print("Generation, screen, bases, checks CPU seconds",
          generated-start, screened-generated, chosen-screened, process_time()-chosen)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for verification")
    ctx.threads = 1
    main()
