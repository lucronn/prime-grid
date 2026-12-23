"""Extend the 16-prime grid pattern, hold out one corner, and check real exclusions."""
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
from struct import iter_unpack, pack
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_radial_box import divisors
from grid_radial_transfer import COUNT, ELIGIBLE as BEFORE, EXPONENT, STOP, remaining_mask as previous
from grid_record_pixels import LAST
from grid_scalar_double import compile_native
from grid_strip_holdout import PRIMES, Score, small_primes
from proth_eta_artin import clear

STRIDES = tuple(30*d for d in divisors(2*11*67))
TARGET = 660
FIRST = (STOP-1)//TARGET+1
LENGTH = 2**23
END = FIRST+LENGTH
PAIR_FILE = Path(__file__).with_suffix(".pairs")
PAIR_HASH = "a1adc7639e9145a850009c1457885dddb2656dda808ad48bdbbb3c53f1258fdc"
MASK_HASH = "a8a2cd6d7679c379522811a03e1b0a5629f05e09ae5c8d68277b2c3830a852c4"
ELIGIBLE = 4_788_632
MATCHES = [28831436, 29944539, 30176867, 31229009, 31801067, 34163728, 34758822]
LIFT = 46_751_251


def screen(first=FIRST, require_prime=False):
    """Keep starts only when every required label avoids the small divisors."""
    live = np.ones(LENGTH, bool)
    tally = distinct = 0
    for p in PRIMES:
        if p > 4096:
            break
        roots = [(-pow(a, -1, p)-first) % p for a in STRIDES if a % p]
        if require_prime:
            roots.append(-first % p)
        tally += len(roots)
        distinct += len(set(roots))
        for start in set(roots):
            live[start::p] = False
        if not require_prime and p in (7, 31, 251, 4093):
            print("Joint cut, live r, individual and merged progressions", p, live.sum(), tally, distinct)
    starts = (np.flatnonzero(live)+first).tolist()
    proofs = 0
    hits = []
    for r in starts:
        tests = [r] if require_prime else []
        tests.extend(1+a*r for a in STRIDES)
        for value in tests:
            proofs += 1
            if not fmpz(value).is_prime():
                break
        else:
            hits.append(r)
    return len(starts), proofs, hits


def certificate():
    """One common order witness proves the eight large corners at once."""
    trials = [screen(FIRST+i*LENGTH, True) for i in range(3)]
    assert trials == [(13, 47, []), (23, 87, []), (20, 83, [LIFT])]
    print("Prime multiplier search, remaining starts, proof calls, matches", trials)
    r = LIFT
    assert all(r % i for i in range(2, isqrt(r)+1))
    assert STRIDES[-1] < r and all(STRIDES[-1] % a == 0 for a in STRIDES)
    labels = [1+a*r for a in STRIDES]
    modulus = prod(labels)
    assert max(labels) < r*r
    assert pow(2, STRIDES[-1]*r, modulus) == 1
    assert gcd(pow(2, STRIDES[-1], modulus)-1, modulus) == 1
    print("Shared witness modulus, bits and certified labels", modulus, modulus.bit_length(), labels)
    # Direct trial division checks the full set, including the eight fixed labels.
    for n in labels+[1+a for a in STRIDES]:
        assert all(n % i for i in range(2, isqrt(n)+1))


def line(a, first=FIRST):
    flags = np.ones(LENGTH, bool)
    for p in small_primes(isqrt(1+(first+LENGTH-1)*a)):
        if a % p:
            flags[(-pow(a, -1, p)-first) % p::p] = False
    return flags


def compare():
    """Count companion primes without looking at the held-out target."""
    start = process_time()
    count = np.zeros(LENGTH, np.uint8)
    for a in STRIDES:
        if a != TARGET:
            count += line(a)
    actual = line(TARGET)
    complete = FIRST+np.flatnonzero((count == 7) & actual)
    print("Separate full sieves, CPU seconds", process_time()-start)
    assert complete.tolist() == MATCHES
    print("Seven companion counts", np.bincount(count))
    print("Eight-way completions by companion count", np.bincount(count[actual], minlength=8))
    shared = [p for p in PRIMES if TARGET % p and any(
        a != TARGET and (a-TARGET) % p == 0 for a in STRIDES)]
    assert shared == [7, 13]
    blocks = np.arange(0, LENGTH, 4096)
    for cutoff in (5, "shared", 251, 4096):
        eligible = np.ones(LENGTH, bool)
        factors = shared if cutoff == "shared" else [p for p in PRIMES if p <= cutoff]
        for p in factors:
            if TARGET % p:
                eligible[(-pow(TARGET, -1, p)-FIRST) % p::p] = False
        assert not (actual & ~eligible).any()
        for minimum in (1, 4, 7):
            selected = (count >= minimum) & eligible
            score = Score()
            score.add(*(np.add.reduceat(bits, blocks, dtype=np.int64)
                        for bits in (eligible, selected, actual, actual & selected)))
            score.report((cutoff, minimum))
    return count, actual


def confirm_row(actual, first=FIRST, step=1):
    """Widen the stride inverse table for primes beyond the viewer's range."""
    last = 1+TARGET*(first+step*(len(actual)-1))
    program = f"""
        const stride={TARGET*step};
        const wide=new Uint32Array(factors.length);
        for(const p of small){{
            if(stride%p===0) continue;
            let z=1, b=stride, power=p-2;
            while(power>0){{
                if(power&1) z=z*b%p;
                b=b*b%p;
                power=Math.floor(power/2);
            }}
            wide[p]=z;
        }}
        inverseByStride.set(stride,wide);
        process.stdout.write(primeProgression(last,{len(actual)},stride).reverse());
    """
    assert last < 2**36
    assert np.array_equal(actual, np.frombuffer(viewer_sieve(last, program), np.uint8))


def extension(actual, count, before):
    """Every prime q in this row has size for the existing 35-bit divisor kernel."""
    primes = (1+TARGET*(FIRST+np.flatnonzero(actual))).astype(np.uint64)
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "proth_eta_band34")
        result = run(["rtk", "proxy", exe, "--grid"], input=before+primes.tobytes(),
                     capture_output=True, check=True)
    data = bytearray()
    for word, in iter_unpack("<Q", result.stdout):
        data.extend(pack("<IQ", word % COUNT, word // COUNT))
    rows = list(iter_unpack("<IQ", data))
    # Compare every native inverse power with an independent modular-power pass.
    independent = []
    for value in primes:
        q = int(value)
        h = q-pow(2, -EXPONENT, q)
        if h < 3*COUNT and h % 3 == 2:
            t = h//3
            if before[t//8] & (1 << (t % 8)):
                independent.append((t, q))
    assert rows == independent
    print("New divisor primes, expected and found", len(primes), (BEFORE/primes).sum(), len(rows))
    print("Companions per divisor found", np.bincount([count[(q-1)//TARGET-FIRST] for t, q in rows], minlength=8))
    print("First exclusions", rows[:3])
    return bytes(data)


def verify(before, data):
    if sha256(data).hexdigest() != PAIR_HASH:
        raise ValueError("Box divisors changed")
    rows = list(iter_unpack("<IQ", data))
    last = STOP
    for t, q in rows:
        assert last < q < 1+TARGET*END and (q-1) % TARGET == 0
        assert fmpz(q).is_prime() and (1+pow(2, EXPONENT, q)*(2+3*t)) % q == 0
        assert t < COUNT and before[t//8] & (1 << (t % 8))
        last = q
    after = clear(before, rows)
    total = int.from_bytes(after, "little").bit_count()
    if sha256(after).hexdigest() != MASK_HASH:
        raise ValueError("Box eligibility mask changed")
    assert total == BEFORE-len({t for t, _ in rows}) == ELIGIBLE
    print("Verified", len(rows), "pairs,", total, "survivors")
    print("Divisor and mask SHA-256", sha256(data).hexdigest(), sha256(after).hexdigest())
    return after


def remaining_mask():
    return verify(previous(), PAIR_FILE.read_bytes())


def replay():
    assert 1+FIRST*STRIDES[0] > LAST
    assert FIRST > isqrt(1+(END-1)*STRIDES[-1])
    assert all(fmpz(a+1).is_prime() and fmpz(71*a+1).is_prime() for a in STRIDES)
    start = process_time()
    hits = screen()
    print("Joint sieve and confirmations, CPU seconds", process_time()-start)
    assert hits == (424, 1284, MATCHES)
    assert all(not fmpz(r).is_prime() for r in MATCHES)
    print("Remaining starts, final calls, eight matches", hits)
    certificate()
    count, actual = compare()
    assert int(actual.sum()) == 1_456_430
    confirm_row(actual)
    before = previous()
    data = extension(actual, count, before)
    verify(before, data)
    example = (20_213_980, 19_615_370_941)
    assert example in list(iter_unpack("<IQ", data))
    t, q = example
    label = 1+(fmpz(2+3*t) << EXPONENT)
    assert label.bit_length() == 332_192_833 and label % q == 0
    if PAIR_FILE.exists():
        assert PAIR_FILE.read_bytes() == data
    else:
        PAIR_FILE.write_bytes(data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    replay()
