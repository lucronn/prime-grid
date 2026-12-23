"""Test fivefold expansions in a fresh interval and verify new Proth exclusions."""
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from pathlib import Path
from struct import iter_unpack, pack
from subprocess import run
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_record_pixels import GRID, LAST
from grid_scalar_double import compile_native
from grid_straight_transfer import ELIGIBLE as BEFORE, STOP as LOWER, remaining_mask as previous
from grid_strip_holdout import PRIMES, Score
from proth_eta import COUNT, EXPONENT
from proth_eta_artin import clear

LENGTH = 1 << 19
STEP = 2*5**3
STOP = LOWER+STEP*LENGTH
START = (LOWER-1)//STEP+1
ELIGIBLE = 4_788_964
PAIR_FILE = Path(__file__).with_suffix(".pairs")
PAIR_HASH = "0424c3a5056bc133aad37f8c4d415a49833abc9ff066f2b5967516a857781321"
MASK_HASH = "62dde671362fdadee3a496472182eedf831b7d88dc11b29218722d4b6700894f"


def earlier():
    with redirect_stdout(StringIO()):
        return previous()


def rows():
    # The three earlier labels fit the viewer's 16-bit stride inverse table.
    assert 1+2*(START+LENGTH-1) < LAST
    largest = 1+50*(START+LENGTH-1)
    assert largest < 2**32
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    sieve = source[source.index("function sieveRow("):source.index("const centerComposite")]
    data = viewer_sieve(largest, sieve+f"""
        for (const stride of [2,10,50]) {{
            const high=1+stride*{START+LENGTH-1};
            process.stdout.write(primeProgression(high,{LENGTH},stride).reverse());
        }}
    """)
    flags = np.frombuffer(data, np.uint8).reshape(3, LENGTH)
    for stride, row in zip((2, 10, 50), flags, strict=True):
        for i in range(0, LENGTH, 127):
            assert row[i] == fmpz(1+stride*(START+i)).is_prime()
    return flags


def predict(flags, actual):
    """Condition on the previous three prime pixels. Match by block of 4096 starts."""
    eligible = np.ones(LENGTH, bool)
    blocks = np.arange(0, LENGTH, 4096)
    for cut in (5, 251, 4096):
        for p in PRIMES:
            if p > cut:
                break
            if STEP % p:
                eligible[(-pow(STEP, -1, p)-START) % p::p] = False
        assert not (actual & ~eligible).any()
        for depth in (1, 2, 3):
            selected = eligible & flags[-depth:].all(axis=0)
            score = Score()
            score.add(*(np.add.reduceat(bits, blocks, dtype=np.int64)
                        for bits in (eligible, selected, actual, actual & selected)))
            score.report((cut, depth))


def extension():
    """Use the plain row sieve at stride one for primes larger than 32 bits."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    sieve = source[source.index("function sieveRow("):source.index("const centerComposite")]
    block = 1 << 22
    for low in range(LOWER+1, STOP+1, block):
        high = min(low+block-1, STOP)
        raw = viewer_sieve(STOP, sieve+f"""
            process.stdout.write(primeProgression({high},{high-low+1},1));
        """)
        flags = np.frombuffer(raw, np.uint8)[::-1]
        assert len(flags) == high-low+1
        yield (low+np.flatnonzero(flags)).astype(np.uint64)


def find_pairs(before, exe, flags):
    actual = np.zeros(LENGTH, bool)
    pairs = []
    count = total = 0
    modeled = 0.0
    for primes in extension():
        count += len(primes)
        total += int(primes.sum())
        modeled += (BEFORE/primes).sum()
        central = primes[primes % STEP == 1]
        indices = (central-1)//STEP-START
        actual[indices] = True
        result = run(["rtk", "proxy", exe, "--grid"], input=before+primes.tobytes(),
                     capture_output=True, check=True)
        words = np.frombuffer(result.stdout, np.uint64)
        assert np.array_equal(primes[np.searchsorted(primes, words >> 26)], words >> 26)
        pairs.extend((int(word) % COUNT, int(word) // COUNT) for word in words)
    assert (count, total) == (5_551_872, 99_597_952_216_665_148)
    print("New primes and expected exclusions under uniform multipliers", count, modeled)
    predict(flags, actual)
    direct = [(t, (q-1)//STEP-START) for t, q in pairs if q % STEP == 1]
    print("Exclusions at q = 1 mod 250", len(direct))
    assert len(direct) == 20 and not any(flags[:, i].all() for t, i in direct)
    for t, i in direct:
        if flags[0, i]:
            print(t, [1+(START+i)*2*5**j for j in range(4)], flags[:, i].tolist())
    return b"".join(pack("<IQ", t, q) for t, q in pairs)


def verify(before, data):
    if sha256(data).hexdigest() != PAIR_HASH:
        raise ValueError("Divisor list differs from independent traversal")
    pairs = list(iter_unpack("<IQ", data))
    last = LOWER
    for t, q in pairs:
        assert last < q <= STOP and fmpz(q).is_prime()
        assert t < COUNT and before[t//8] & (1 << (t % 8))
        assert (1+(2+3*t)*pow(2, EXPONENT, q)) % q == 0
        last = q
    after = clear(before, pairs)
    if sha256(after).hexdigest() != MASK_HASH:
        raise ValueError("Updated mask differs from independent traversal")
    assert int.from_bytes(after, "little").bit_count() == BEFORE-len(pairs) == ELIGIBLE
    print("Verified exclusions, survivors, new upper bound", len(pairs), ELIGIBLE, STOP)
    return after


def remaining_mask():
    return verify(earlier(), PAIR_FILE.read_bytes())


def replay():
    assert LOWER == 17_873_999_521 and BEFORE == 4_790_479
    assert EXPONENT == 332_192_807 and COUNT == 2**26
    before = earlier()
    flags = rows()
    with TemporaryDirectory() as folder:
        data = find_pairs(before, compile_native(folder, "proth_eta_band34"), flags)
        verify(before, data)
        direct = compile_native(folder, "grid_circle_verify", "-DRADIAL_GRID")
        result = run(["rtk", "proxy", direct], input=before, check=True, capture_output=True)
        assert result.stdout == data
        print(result.stderr.decode())
    if PAIR_FILE.exists():
        assert PAIR_FILE.read_bytes() == data
    else:
        PAIR_FILE.write_bytes(data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    replay()
