"""Scan two interleaved viewer diagonals and verify the shared 34-bit sieve."""
from argparse import ArgumentParser
from hashlib import sha256
from math import isqrt
from pathlib import Path
from statistics import median
from struct import iter_unpack
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter, process_time
import zlib

from flint import ctx, fmpz
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_joint_witness import small, square_filter, unresolved, verify
from grid_scalar_double import FIRST, SIZE, compile_native, masks
from grid_strip_holdout import Score, small_primes
from mersenne_grid_selection import GRID, WIDTH
from proth_eta import EXPONENT, LIMIT
from sieve import prime_stats


LENGTH = 5461
OFFSET = 298
UPPER = 1 << 34
CACHE = Path(__file__).with_suffix(".bits.z")
PAIRS = Path(__file__).with_suffix(".u64le")
HIT_HASH = "20ebfb5d31bef79bea18fc1c51037de1ee5c841215366fc195db98b0561ca525"
PAIR_HASH = "1ba8e9e2fac4be002ff345347af2a37509600985fcda1f8b9f6b0fd19c8c00a6"
SWEEP_HASH = "f3e7c2e6b89e96fef85f2cf336353cd2f47c47d32545bffbf85f6330f3c6d34a"
LEFT_HASH = "026d57239807cb5131f3590de265b1e6296b9e4b412db130b4e7d027f619499d"


def tracks(start, count):
    """Row zero gives E(t), row one O(t), at the same t on both tracks."""
    t = np.arange(start, start+count)
    even = 1 + ((6*t+1) << 14)
    numbers = np.stack((even, even+49152))
    high = int(numbers[1, -1])
    assert high < 2**32
    raw = viewer_sieve(high, f"""
    for (const top of [last-49152, last]) {{
        process.stdout.write(primeProgression(top, {count}, 98304).reverse());
    }}""")
    prime = np.frombuffer(raw, np.uint8).reshape(2, count)
    assert all(bool(fmpz(int(n)).is_prime()) == bit for n, bit in zip(numbers.flat, prime.flat))
    return numbers, prime


def check_pixels(numbers):
    """Check both reflected positions with the actual viewer coordinate map."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    script = f"""
    const both=true, W={WIDTH}, C=(W-1)/2;
    {mapping}
    for (let t=0; t<{LENGTH}; ++t) {{
        const y=C-1-3*t;
        const even=numberAt(2*C-3*t,y);
        const odd=numberAt(y-1,y-1);
        if (even!==numberAt(3*t,2*C-y) || odd!==numberAt(2*C-y+1,2*C-y+1))
            throw new Error("Reflected value mismatch");
        console.log(even,odd);
    }}"""
    data = run(["rtk", "proxy", "node", "-"], input=script, text=True,
               check=True, capture_output=True).stdout
    assert np.array_equal(np.fromstring(data, dtype=np.int64, sep=" ").reshape(-1, 2).T, numbers)


def scan(prime):
    """Include every valid pair, without wrapping or counting the lower reflection."""
    shifts = np.arange(-500, 501)
    even, odd = prime.astype(np.int32)
    scores = np.correlate(odd, even, "full")[len(even)-1+shifts]
    ranking = np.argsort(-scores, kind="stable")
    assert shifts[ranking[0]] == -OFFSET and scores[ranking[0]] == 209
    assert all((2*shifts[i]+1) % 35 == 0 for i in ranking[:8])
    return shifts, scores


def compare(numbers, prime):
    """The overlap at shift -298 and matched selections in blocks of 256."""
    a, b = numbers[0, OFFSET:], numbers[1, :-OFFSET]
    x, y = prime[0, OFFSET:], prime[1, :-OFFSET]
    assert np.all(a-b == (3*5*7*17 << 14))
    indices = np.arange(0, len(a), 256)

    def blocks(flags):
        return np.add.reduceat(flags, indices, dtype=np.int64)

    valid = np.ones(len(a), bool)
    results = []
    for cutoff in (0, 251):
        for q in small_primes(cutoff):
            valid &= (a % q != 0) & (b % q != 0)
        score = Score()
        score.add(blocks(valid), blocks(valid & x), blocks(valid & y), blocks(valid & x & y))
        results.append(score)
    assert results[0].hits == results[1].hits
    return results


def benchmark(numbers, prime):
    """Match the same grid with two direct roots or one translated root."""
    primes = list(small_primes(isqrt(int(numbers.max()))))[2:]
    assert primes[0] == 5

    def screen(shared):
        result = np.ones_like(prime)
        for q in primes:
            odd = (-pow(2, -15, q)-2)*pow(3, -1, q) % q
            if shared:
                even = (odd+(q+1)//2) % q
            else:
                even = (-pow(2, -14, q)-1)*pow(6, -1, q) % q
            # No grid entry is itself a sieving prime. The only entry
            # below the sieve bound is 16,385, a multiple of five.
            result[0, even::q] = 0
            result[1, odd::q] = 0
        return result

    times = [[], []]
    for i in range(12):
        order = (False, True) if i % 2 == 0 else (True, False)
        for shared in order:
            start = process_time()
            result = screen(shared)
            times[shared].append((process_time()-start)*1000)
            assert np.array_equal(result, prime)
    print("Viewer median CPU ms, separate and shared", *(round(median(t), 3) for t in times))


def viewer():
    numbers, prime = tracks(0, LENGTH)
    check_pixels(numbers)
    assert tuple(prime.sum(axis=1)) == (841, 829)
    shifts, scores = scan(prime)
    print("Leading shifts and overlaps", [(int(shifts[i]), int(scores[i]))
                                          for i in np.argsort(-scores, kind="stable")[:8]])
    benchmark(numbers, prime)
    outside = tracks(LENGTH, LENGTH)
    more = tracks(2*LENGTH, 32768)
    # A narrower slice of the second extension. Do not add its count to the total.
    section = tuple(row[:, 7334:7334+24576] for row in more)
    for sample, expected in zip(((numbers, prime), outside, more, section), (209, 174, 991, 724)):
        raw, screened = compare(*sample)
        assert raw.hits == expected
        raw.report("Raw")
        screened.report("Through 251")


def exclusion_bits():
    """Packed low-bit-first mask of positions certified zero in this sweep."""
    data = zlib.decompress(CACHE.read_bytes())
    assert len(data) == SIZE//8 and sha256(data).hexdigest() == HIT_HASH
    return np.frombuffer(data, np.uint8)


def verify_pairs(data):
    """Independently check primality, valuation and nonsquare residuals."""
    last = LIMIT
    symbols = largest = 0
    for word, in iter_unpack("<Q", data):
        q, u = divmod(word, SIZE)
        assert last < q <= UPPER
        last = q
        witness = verify(u, q)
        if witness:
            symbols += 1
            largest = max(largest, witness)
    print("Records, supplementary nonsquares, largest witness", memoryview(data).nbytes//8,
          symbols, largest)
    return symbols, largest


def first_labels():
    """Return sorted remaining labels for the original read and its trial mask."""
    previous, trial = unresolved(with_trial=True)
    data = PAIRS.read_bytes()
    assert sha256(data).hexdigest() == PAIR_HASH
    assert verify_pairs(data) == (4304, 53)
    for word, in iter_unpack("<Q", data):
        q, u = divmod(word, SIZE)
        odd = (-pow(2, -EXPONENT, q)-2)*pow(3, -1, q) % q
        even = (odd+(q+1)//2) % q
        assert (even, odd)[u % 2] == u//2
    words = np.frombuffer(data, "<u8")
    tags = (words % SIZE).astype(np.int32)
    removed = np.unique(tags)
    flags = exclusion_bits()
    hits = (flags[previous >> 3] >> (previous & 7) & 1).astype(bool)
    assert np.array_equal(previous[hits], removed)
    assert (len(words), len(removed), int((removed % 2).sum())) == (33920, 30892, 2175)
    assert int(trial[removed].sum()) == 26208
    remaining = previous[~hits]
    bits = np.zeros(FIRST+1, np.uint8)
    bits[remaining] = 1
    assert sha256(np.packbits(bits, bitorder="little")).hexdigest() == LEFT_HASH
    assert (len(remaining), int((remaining % 2).sum())) == (254672, 117997)
    print("Original first read, removed, remaining", len(previous), len(removed), len(remaining))
    return remaining, trial


def full():
    """Rebuild both 28-bit masks and the independent 28-to-34-bit extension."""
    with TemporaryDirectory() as folder:
        clean, possible = masks(folder)
        exe = compile_native(folder, "proth_eta_band34")
        start = perf_counter()
        result = run(["rtk", "proxy", exe, "--double"], input=possible.tobytes(),
                     check=True, capture_output=True)
        print("34-bit pass seconds", round(perf_counter()-start, 3))
    expected = tuple(a-b for a, b in zip(prime_stats(UPPER), prime_stats(LIMIT)))
    assert tuple(map(int, result.stderr.split())) == expected
    print("Primes and sum", expected)
    raw = np.frombuffer(result.stdout, "=u8").astype("<u8", copy=False)
    assert len(raw) == 2480702 and sha256(raw).hexdigest() == SWEEP_HASH
    assert verify_pairs(raw) == (311104, 89)
    u = (raw % SIZE).astype(np.int32)
    bits = np.zeros_like(possible)
    np.bitwise_or.at(bits, u >> 3, (1 << (u & 7)).astype(np.uint8))
    assert np.array_equal(bits, exclusion_bits())
    assert int(np.bitwise_count(bits).sum()) == 2254006
    assert int(np.bitwise_count(clean & bits).sum()) == 2054926
    assert np.all((bits & possible) == bits)
    possible &= ~bits
    clean &= ~bits
    assert sha256(possible).hexdigest() == "77f8835cd14039ab151b37edb230035f43d5eacfb82d1de8f88ff65aa0b2a577"
    assert sha256(clean).hexdigest() == "3cffdfff2fe5bca2dc04b26469b616759b4f8d98055052dba9ecf2bbd83a632f"
    print("After 34 bits, possible, eligible", int(np.bitwise_count(possible).sum()),
          int(np.bitwise_count(clean).sum()))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Rebuild and verify every divisor")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    viewer()
    labels, trial = first_labels()
    retained, extra = square_filter(labels)
    assert np.array_equal(retained, labels[trial[labels]])
    assert (len(retained), len(extra)) == (232138, 266)
    small(extra)
    if args.full:
        full()


if __name__ == "__main__":
    main()
