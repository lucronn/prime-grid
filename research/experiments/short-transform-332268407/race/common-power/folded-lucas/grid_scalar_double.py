"""Decode a proposal from 29 or fewer scalar tree values on the doubled grid."""
from functools import lru_cache
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import arb, ctx, fmpz, nmod_poly
import numpy as np

from grid_read_repair import correction, pixels
from grid_read_square import WITNESSES
from grid_run_inverse import theta
from grid_run_theta import odd_pairs
from proth_eta import COUNT, DIGEST, EXPONENT, HERE, LIMIT, POWER_DIGEST
from proth_eta_band import BAND, LE, RECORD_DIGEST
from proth_eta_band31 import FILE as BAND31, DIGEST as SHA31
from proth_eta_band34 import records
from proth_eta_products import even_parity
from proth_interval_budget import TEST, YEAR


SIZE = 2*COUNT
UNIT = 1 << 22
STRIDE = 3*UNIT
STEP = 1 << 15
POWER = 1375
FIRST = (5*UNIT-2)//3-POWER
STAGES = 11
WINDOW = 5
FOLLOW = 26
MAX_READS = 29
SPAN = WINDOW*STRIDE
PAIR = (55_005_283, 77_357_349)
PAIR_STAGE = 6
SIEVE_HASH = "9a3f1ad906a5d12ec31576be324a1e15e4c7913d043f2e8624f4693536d8e183"
PARITY_HASH = "a7b94e3aaa67947f775689d84d1f6a008293539abf4b2779d6a44408cfa8c30f"
WAVE_HASH = "86b708cd5e745e2c5ff5a93cc11bd2528e6ee965f7c332332f90cc7cc8922fe1"


def index(stage):
    return FIRST + stage*STRIDE


def probe(read, tables):
    """Read exact a_h(n) values by n. Return a label for independent testing."""
    for stage in range(STAGES):
        n = index(stage)
        if not read(n):
            continue
        distances, codes = tables[stage]
        width = min(FOLLOW, MAX_READS-stage-1)
        prefix = 0
        for j in range(1, width):
            prefix = (prefix << 1) | read(n+j*STEP)
        pool = np.flatnonzero(codes >> (FOLLOW-width+1) == prefix)
        if not len(pool):
            return None
        varying = int(np.bitwise_or.reduce(codes[pool] ^ codes[pool[0]]))
        if varying:
            j = FOLLOW+1-varying.bit_length()
            bit = read(n+j*STEP)
            pool = pool[((codes[pool] >> (FOLLOW-j)) & 1) == bit]
        return n-int(distances[pool[0]])
    return None


def compile_native(folder, source, *flags):
    target = Path(folder)/source
    run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-Wall", "-Wextra",
         *flags, str(HERE/(source+".cpp")), "-o", str(target)], check=True)
    return str(target)


def masks(folder):
    exe = compile_native(folder, "proth_eta", "-DDOUBLE_GRID")
    result = run(["rtk", "proxy", exe, "--powers"], check=True, capture_output=True)
    assert list(map(int, result.stderr.split())) == [
        14_630_843, 1_906_816_620_981_654, 321_299_411, 69_570]
    rows = np.frombuffer(result.stdout, np.uint8).reshape(2, SIZE//8)
    for data, digest, previous in zip(rows, (SIEVE_HASH, PARITY_HASH), (DIGEST, POWER_DIGEST)):
        assert sha256(data).hexdigest() == digest
        original = np.packbits(np.unpackbits(data, bitorder="little")[1::2], bitorder="little")
        assert sha256(original).hexdigest() == previous
    assert tuple(np.bitwise_count(rows).sum(axis=1)) == (11_651_483, 12_777_167)
    clean = rows[0].copy()
    # Set aside every u where 2^(m-1)*(3u+1) is a proper power.
    for a in range(29):
        for p, _ in fmpz(EXPONENT-1+a).factor():
            if p > 28:
                continue
            v = 1
            while (h := (v**int(p)) << a) < 3*SIZE:
                if h % 3 == 1:
                    u = (h-1)//3
                    clean[u//8] &= 255 ^ (1 << (u % 8))
                v += 2
    assert int(np.bitwise_count(clean).sum()) == 11_650_396 and not (clean[0] & 1)
    assert 99_999_999 < (EXPONENT+1)*arb(2).log()/arb(10).log()
    assert pow(2, EXPONENT-1, 24) == 16 and SIZE < LIMIT
    return clean, rows[1].copy()


def wave(folder, possible):
    exe = compile_native(folder, "grid_scalar_wave")
    bits = run(["rtk", "proxy", exe, str(SPAN), str(POWER)], check=True, capture_output=True).stdout
    assert len(bits) == SPAN//8 and sha256(bits).hexdigest() == WAVE_HASH
    # The 6 mod 8 section comes from a series one sixteenth as long.
    assert (POWER+1) == 16*86 and STRIDE % STEP == 0
    small = run(["rtk", "proxy", exe, str(SIZE//16), "86"], check=True, capture_output=True).stdout
    lower = np.unpackbits(np.frombuffer(small, np.uint8), bitorder="little")
    data = np.frombuffer(bits, np.uint8)
    direct = np.unpackbits(data, bitorder="little")
    assert not direct[14::16].any() and np.array_equal(direct[6::16], lower[:SPAN//16])
    residues = np.arange(STEP)
    present = residues % 8 != 6
    present[6::16] = lower.reshape(-1, STEP//16).any(axis=0)
    assert np.array_equal(direct.reshape(-1, STEP).any(axis=0), present)
    visible = present[(FIRST-residues) % STEP]
    assert int((~visible).sum()) == 2222
    possible.reshape(-1, STEP//8)[:] &= np.packbits(visible, bitorder="little")
    assert int(np.bitwise_count(possible).sum()) == 11_911_618
    return data


def first_probe(data, possible):
    """Reuse later divisor records on the original half, outside the probability model."""
    def earlier():
        for file, digest in ((BAND, RECORD_DIGEST), (BAND31, SHA31)):
            raw = file.read_bytes()
            assert sha256(raw).hexdigest() == digest
            yield from LE.iter_unpack(raw)
        yield from records()
        for t, _, prime in WITNESSES:
            yield t, prime

    support = np.unpackbits(data[:FIRST//8+1], bitorder="little")[:FIRST+1][::-1]
    left = support & np.unpackbits(possible[:FIRST//8+1], bitorder="little")[:FIRST+1]
    initial = int(left.sum())
    for t, prime in earlier():
        u = 2*t+1
        if u <= FIRST and left[u]:
            even_parity(t, prime)
            left[u] = 0
    assert (int(support.sum()), initial, int(left.sum())) == (3_250_980, 309_023, 286_169)
    print("First probe support, after 28 bits, after archived witnesses",
          int(support.sum()), initial, int(left.sum()))


def offsets(data, clean):
    """Only the first nonzero unshifted response can trigger for an isolated hit."""
    lag = np.full(STRIDE, WINDOW, np.uint8)
    for i in reversed(range(WINDOW)):
        row = data[i*STRIDE//8:(i+1)*STRIDE//8]
        lag[np.unpackbits(row, bitorder="little") > 0] = i
    print("First positive by delay, then unseen", np.bincount(lag).tolist())
    result = []
    for stage in range(STAGES):
        n = index(stage)
        parts = []
        for delay in range(min(stage+1, WINDOW)):
            d = np.flatnonzero(lag == delay).astype(np.int32) + delay*STRIDE
            d = d[:d.searchsorted(min(n+1, SPAN-FOLLOW*STEP))]
            u = n-d
            keep = (clean[u >> 3] >> (u & 7) & 1).astype(bool)
            parts.append(d[keep])
        distances = np.concatenate(parts)
        assert np.all(np.diff(distances) > 0)
        assert not ((n-distances) % 16 == 13).any()
        result.append(distances)
    return result


def responses(data, distances):
    """One packed series shared by the eleven stages at each follow-up."""
    row = data.copy()
    words = [np.zeros(len(d), np.uint32) for d in distances]
    masks = [(-(5+9*p)*pow(3, -1, 8)) % 8 for p in range(STAGES)]
    size = SPAN//STEP
    shifts = [a*a-1 for a in range(2, int(size**.5)+1) if a % 3]
    # Solve row_new * (W(z^STEP)/z^STEP) = row_old in place.
    blocks = row.reshape(size, -1)
    for j in range(1, FOLLOW+1):
        for k in range(0, size, 3):
            for shift in shifts:
                if shift > k:
                    break
                blocks[k:k+3] ^= blocks[k-shift:k+3-shift]
        unpacked = np.unpackbits(row, bitorder="little")
        for p, d in enumerate(distances):
            hit = unpacked[d+j*STEP]
            for i in range(1, WINDOW):
                if i & masks[p] == i:
                    pos = d.searchsorted(i*STRIDE-j*STEP)
                    hit[pos:] ^= unpacked[d[pos:]+j*STEP-i*STRIDE]
            words[p] <<= 1
            words[p] |= hit
        del unpacked
    return list(zip(distances, words))


def counts(tables, possible):
    """Each prefix permits one representative, or two if the final query splits it."""
    rows = []
    for p, (_, words) in enumerate(tables):
        width = min(FOLLOW, MAX_READS-p-1)
        keys = np.sort(words)
        diff = keys[1:] ^ keys[:-1]
        prefixes = np.r_[0, np.flatnonzero(diff >> (FOLLOW-width+1))+1]
        varied = keys[prefixes] != keys[np.r_[prefixes[1:]-1, len(keys)-1]]
        winners = len(prefixes)+int(varied.sum())
        end = index(p)+FOLLOW*STEP
        assert end < SIZE
        # Include the entire last byte for a conservative interference count.
        total = int(np.bitwise_count(possible[:end//8+1]).sum())
        rows.append((winners, total))
    return rows


def probability(rows):
    low, high = arb(149)/10**9, arb(151)/10**9
    main = sum(w*low*(1-high)**(u-1) for w, u in rows)
    total = rows[-1][1]
    mu = total*high
    loss = mu**13/factorial(12)
    for d in range(0, 12, 2):
        loss += mu**(d+1)*comb(d+1, 2)/(factorial(d)*(LIMIT-d-2))
    risk = arb(total)/(7*LIMIT)
    lower = main-loss-risk
    print("Comparison, joint allowance, square risk, conditional floor",
          *(float(v) for v in (main, loss, risk, lower)))
    print("Budget per scalar in T4 seconds", (YEAR-1000-TEST-564000)/MAX_READS)
    assert lower > arb(".50945")


def small_checks():
    """Evaluate the tree without the response formula. Compare with actual viewer pixels."""
    for m, size in ((5, 512), (7, 256), (9, 256), (11, 256), (13, 128), (15, 128)):
        h = (m-5)//2
        poly = correction(1, 2*size*4**h//3)
        tree = np.array([int(poly[2*n//3]) for n in range(size*4**h)], np.uint8)
        for _ in range(h):
            tree = tree[::4] ^ tree[1::4] ^ np.r_[np.uint8(0), tree[3::4][:-1]]
        numbers = 1+((3*np.arange(size)+1) << (m-1))
        if m == 15:
            # pixels() uses stride 3*32768. The two parities are parallel rays.
            raw = np.zeros(size, np.uint8)
            for parity in (0, 1):
                prime, raw[parity::2] = pixels(numbers[parity::2])
                print("Visible parity, primes, hits", parity, int(prime.sum()), int(raw[parity::2].sum()))
        else:
            raw = np.array([odd_pairs(int(n)) for n in numbers], np.uint8)
        r = ratio(size)
        s = theta(size).right_shift(1)
        weights = r.mul_low(s.pow_trunc((-2*pow(3, -1, size)) % size, size), size)
        inverse = s.inverse_series_trunc(size)
        for n in range(size):
            assert tree[n] == sum(int(weights[n-u])*int(raw[u]) for u in range(n+1)) % 2
            weights = weights.mul_low(inverse, size)
        print("Tree vs raw m, values, ones", m, size, int(tree.sum()))


def ratio(size):
    return nmod_poly([int(v) for v in theta(3*size).right_shift(1).coeffs()[::3]], 2)


def checks(data):
    size = 65536
    r = ratio(size)
    s = theta(size).right_shift(1)
    wave = r.mul_low(s.pow_trunc(POWER, size), size)
    expected = np.unpackbits(data[:size//8], bitorder="little")
    assert all(int(wave[i]) == expected[i] for i in range(size))
    quotient = r.mul_low(s.inverse_series_trunc(size), size)
    for i in range(6, size, 8):
        assert quotient[i] == (r[(i-6)//16] if i % 16 == 6 else 0)


@lru_cache(None)
def mixing(stage, j):
    """Independent full mixing polynomial for an arbitrary test query."""
    size = SPAN//STEP
    modulus = 1 << size.bit_length()
    power = (-(5+9*stage)*(UNIT//STEP)*pow(3, -1, modulus)-j) % modulus
    row = theta(size).right_shift(1).pow_trunc(power, size)
    return np.array([i for i, bit in enumerate(row) if bit], np.int32)


def plant(data, tables):
    """Test the decoder with single-hit oracles independent of the packed word code."""
    samples = []
    for stage, (distances, codes) in enumerate(tables):
        width = min(FOLLOW, MAX_READS-stage-1)
        prefix = codes >> (FOLLOW-width+1)
        order = np.argsort(prefix, kind="stable")
        same = np.flatnonzero((prefix[order[1:]] == prefix[order[:-1]])
                              & (codes[order[1:]] != codes[order[:-1]]))
        examples = [0, len(codes)//2, len(codes)-1]
        if len(same):
            examples.extend((order[same[0]], order[same[0]+1]))
        if stage == PAIR_STAGE:
            positions = distances.searchsorted(index(stage)-np.asarray(PAIR))
            assert tuple(index(stage)-distances[positions]) == PAIR
            assert tuple(codes[positions] & 2) == (0, 2)
            assert codes[positions[0]] ^ codes[positions[1]] == 2
            assert np.count_nonzero(prefix == prefix[positions[0]]) == 2
            examples.extend(positions)
        for at in examples:
            u = index(stage)-int(distances[at])
            group = np.flatnonzero(prefix == prefix[at])
            varied = int(np.bitwise_or.reduce(codes[group] ^ codes[at]))
            if varied:
                bit = 1 << (varied.bit_length()-1)
                group = group[(codes[group] & bit) == (codes[at] & bit)]
            expected = index(stage)-int(distances[group[0]])
            calls = []

            def read(n):
                p, offset = divmod(n-FIRST, STRIDE)
                j, rem = divmod(offset, STEP)
                assert rem == 0 and j <= FOLLOW and p <= stage
                calls.append(n)
                d = n-u
                if d < 0:
                    return 0
                assert d < SPAN
                positions = d-STEP*mixing(p, j)
                positions = positions[positions >= 0]
                return int((data[positions >> 3] >> (positions & 7) & 1).sum()) & 1

            assert probe(read, tables) == expected
            if stage == PAIR_STAGE and u in PAIR:
                assert expected == u and calls[-1] == index(stage)+25*STEP
                assert len(calls) == MAX_READS
            assert len(calls) <= MAX_READS
            samples.append(len(calls))
    assert max(samples) == MAX_READS and probe(lambda n: 0, tables) is None
    print("Planted controls, maximum observed calls", len(samples), max(samples))


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = perf_counter()
    small_checks()
    with TemporaryDirectory() as folder:
        clean, possible = masks(folder)
        data = wave(folder, possible)
    checks(data)
    first_probe(data, possible)
    distances = offsets(data, clean)
    tables = responses(data, distances)
    rows = counts(tables, possible)
    assert sum(c for c, _ in rows) == 7_932_697
    print("Detected, distinct designated labels", sum(map(len, distances)), sum(c for c, _ in rows))
    print("Winners and interfering prefix sizes", rows)
    plant(data, tables)
    probability(rows)
    print("Elapsed including sieve and checks", round(perf_counter()-start, 3))


if __name__ == "__main__":
    main()
