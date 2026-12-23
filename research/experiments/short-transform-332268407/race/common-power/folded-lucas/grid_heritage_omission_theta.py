"""Replay the viewer spacing and price a two-bit search over shared square counts."""
from hashlib import sha256
from math import gcd, isqrt, prod, sqrt
from random import Random

import numpy as np
from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_heritage_omission import F, HEIGHT, LEAVES, MIN_L, N
from grid_radial_seed_bounds import discrepancy
from grid_radial_step import FILE, SIZE
from grid_radial_walk import saved_step
from grid_strip_holdout import Score, small_primes

COLUMNS = 32768
ROWS = 1024
CUTOFF = 4096
SCALES = (2, 2310, 6469693230)
MASKS = {
    2: (4435370, "9e9857544008ca71f41d4ea12e82fbd9d0d2be78ac1629624b74274bb45a3420"),
    2310: (10883464, "6cdb1e4a6c996a3a36317fa2f314b6bfce401f1c0dd3a36449c08a5268061791"),
    6469693230: (14317343, "78b415ef19c33e0b325977a883a20beb9c71e84ee6714dd23f8d54312f8bc303"),
}


def holdout():
    """Independently sieve the old and new extensions of the viewer's diagonal."""
    start = 458753
    rows = 131072
    stride = 32768
    limit = isqrt((start+rows)*stride)
    inverses = [(p, pow(stride, -1, p)) for p in small_primes(limit) if p > 2]

    def progression(offset):
        base = start*stride + offset
        assert base % 2 == 1 and base > limit
        live = np.ones(rows, dtype=bool)
        screens = []
        for p, inverse in inverses:
            live[(-base*inverse) % p::p] = False
            if p in (2657, 6553):
                screens.append(live.copy())
        return *screens, live

    def blocks(flags):
        return flags.reshape(-1, 256).sum(axis=1)

    scores = [Score(), Score()]
    deeper = [0, 0]
    residues = set()
    for offset in range(-886, -736):
        for sign in (-1, 1):
            a = 1 + sign*offset
            b = a + sign*2310
            residues.update((a % stride, b % stride))
            if a % 2 == 0:
                continue
            _, _, source = progression(a)
            eligible, extra, target = progression(b)
            assert np.all(target <= extra) and np.all(extra <= eligible)
            for j, score in enumerate(scores):
                half = slice(j*rows//2, (j+1)*rows//2)
                score.add(blocks(eligible[half]), blocks((source & eligible)[half]),
                          blocks(target[half]), blocks((source & target)[half]))
                deeper[j] += int(extra[half].sum())
    assert len(residues) == 600
    for score, kept in zip(scores, deeper, strict=True):
        score.report("Destination screened through 2657")
        print("Through 6553, remaining and rate", kept, score.positives/kept)
    old, new = scores
    assert (old.eligible, old.picks, old.positives, old.hits) == (1405869, 280895, 836431, 167103)
    assert (new.eligible, new.picks, new.positives, new.hits) == (1406078, 280073, 832260, 165614)
    assert abs(new.expected - 165790.22672) < 0.00001
    assert abs(sqrt(new.variance) - 229.73984) < 0.00001
    assert deeper == [1265110, 1266401]


def fixed_grid(*, stop_at=None):
    """Replay the nested screens, optionally returning a specified verified grid."""
    q = saved_step()
    raw = np.frombuffer(FILE.read_bytes(), np.uint8).reshape(LEAVES, SIZE)
    columns = raw[raw[:, -1] % 8 == 5, -64:][:COLUMNS].copy()
    primes = [int.from_bytes(record, "big") for record in columns]
    length = N - (q // max(primes)).bit_length()
    assert len(set(primes)) == COLUMNS and length >= MIN_L
    wheel = int(fmpz.primorial_ui(CUTOFF))//2
    assert wheel.bit_length()+512 < length
    residue = int(q % wheel)
    period = pow(2, length, wheel)
    rng = Random(2310)
    starts = [rng.randrange(wheel) for _ in range(ROWS)]
    assert len(set(starts)) == ROWS
    # For h not dividing m, require m*(2x_m+1) = 2*(2x_2+1) mod h.
    # Every grid therefore uses the same forbidden residues outside its scale.
    forbidden = [-4*residue*(2*x+1) % wheel for x in starts]
    alive = np.full((COLUMNS, ROWS//8), 255, dtype=np.uint8)
    limbs = columns.view(">u4").astype(np.float64)
    assert 16*2**32*CUTOFF < 2**53 and ROWS % 8 == 0
    row_index = np.arange(ROWS)
    for h in reversed(list(small_primes(CUTOFF))):
        if h in (2, 11, 29):
            m = int(fmpz.primorial_ui(h))
            assert m in SCALES
            tail = wheel//(m//2)
            factor = pow(m//2, -1, tail)
            # Pick the least x >= K with the required residues modulo tail.
            half = pow(2, -1, tail)
            shifted = [((factor*(2*s+1)-1)*half-period) % tail for s in starts]
            assert len(set(shifted)) == ROWS
            base = 2*m*residue
            for row in (0, 1, ROWS//2, ROWS-1):
                a = base*(2*(period+shifted[row])+1) % wheel
                assert (a+forbidden[row]) % tail == 0
                for col in range(0, COLUMNS, 101):
                    label = (1 + a*pow(primes[col], -1, wheel)) % wheel
                    passed = int(alive[col, row//8]) >> (row % 8) & 1
                    assert passed == (gcd(label, wheel) == 1)
            survivors = int(np.bitwise_count(alive).sum())
            digest = sha256(alive.tobytes()).hexdigest()
            assert (survivors, digest) == MASKS[m]
            print("Scale, length, survivors, digest", m, length, survivors, digest)
            if stop_at == m:
                return q, primes, shifted, alive
        if h == 2:
            break
        weights = np.array([pow(2, 32*j, h) for j in range(15, -1, -1)], dtype=np.float64)
        residues = (limbs @ weights).astype(np.int64) % h
        masks = np.full((h, ROWS//8), 255, dtype=np.uint8)
        hits = np.array([a % h for a in forbidden])
        np.bitwise_and.at(masks, (hits, row_index//8), (255 ^ (1 << (row_index % 8))).astype(np.uint8))
        alive &= masks[residues]


def estimates():
    """Fresh draws, conditional on being able to compute all requested parities."""
    two = arb(2)
    log2 = two.log()
    assert LEAVES == F+1 == 216697 and 3*511*F > HEIGHT
    assert HEIGHT == N+44 and 16*SCALES[-1] < 2**44
    assert MIN_L == N-512*F and MIN_L > HEIGHT//2+100
    # Use uniform draws among all 512-bit primes equal to 5 modulo 8.
    assert sum(gcd(a, 120) == 1 for a in range(5, 120, 8)) == 8
    assert 1-96/(840*511*log2) > arb("0.99")
    pool = arb("0.99")*two**511/(4*512*log2)
    assert LEAVES/pool < two**(-arb("0.85")*512)
    assert LEAVES*(LEAVES-1)/(2*pool) < two**-419
    discrepancy(arb("0.85"))
    assert 2*LEAVES/(two**511-1) < two**-492
    assert 4*SCALES[-1] <= 25_878_772_920 < 2**36
    assert 12*two**-143 + 6*two**(44-100) < two**-45
    bad = 6*COLUMNS*two**-59 + two**-419
    assert bad < two**-40
    wheel = fmpz.primorial_ui(CUTOFF)
    ratio = arb(wheel)/wheel.euler_phi()
    rounding = two**(int(wheel.bit_length())-MIN_L)
    assert rounding < two**-500
    for m in SCALES:
        c = arb(m)/fmpz(m).euler_phi()
        lower = c*(1-two**-45)/(HEIGHT*log2)
        upper = c*(1+two**-45)*(1+two**-492)/((N-1)*log2)
        survival = c/ratio
        lo = lower/(survival+rounding)
        hi = upper/(survival-rounding)
        print("Scale, C, survival, prime per survivor, reciprocal limits",
              m, c, survival, lo, hi, 1/hi, 1/lo)
        assert hi/lo-1 < arb("1.36e-7")
        assert 1/hi > 15_509_460 and 1/lo < 15_509_463
        if m == SCALES[-1]:
            pilots(m, c, lower, upper, bad)


def pilots(m, c, lower, upper, bad):
    two = arb(2)
    log2 = two.log()

    # Joint prime upper bound at the largest scale.
    radical = 1
    weight = arb(1)
    for h in small_primes(512):
        if m % h == 0:
            continue
        if radical*h >= 1 << 511:
            break
        radical *= h
        weight *= arb(h)/(h-1)
    assert h == 409 and weight < arb("1.701174")
    sieve = 110_600_000
    log_z = sieve*log2
    pair = 2*c**2*weight*(1+two**-492)**2/log_z**2
    pair += (1+log_z)**2*two**(2*sieve-MIN_L)
    odd = COLUMNS*lower - COLUMNS*(COLUMNS-1)*pair
    assert 0 < odd < COLUMNS*upper < arb("0.5")
    pilot = 1-((1+(1-2*odd)**(ROWS//2))/2)**2
    # A composite odd-count survivor is prime times a nontrivial square.
    stray = 2*c*(1+two**-492)/(CUTOFF*(MIN_L-200)*log2)
    stray += two**-100 + two**(HEIGHT//2-MIN_L)
    proof_loss = F*two**-511
    result = pilot - bad - COLUMNS*ROWS*stray - proof_loss
    print("Pair bound, row odd lower, pilot lower, stray upper, net lower",
          pair, odd, pilot, COLUMNS*ROWS*stray, result)
    assert result > arb("0.50411")
    assert COLUMNS*ROWS == 2**25
    # At a true prime, at least 1/5 of residues lift at every small odd prime.
    # The fraction approaches one half for primes above 2^20.
    assert (two**20-3)/two**21 > two**(-arb("1.00001"))
    limit = (HEIGHT+512)//2
    loss = (2**19)*arb(5).log()/log2 + arb(limit)/20*arb("1.00001")
    assert limit == 166096683 and loss < 9523000
    assert N//2 - 4 - 9523000 > 156500000
    for h in small_primes(509):
        if h == 2:
            continue
        units = {x*x % h for x in range(1, h)}
        nonsquare = next(a for a in range(1, h) if a not in units)
        for k in (1, nonsquare):
            count = sum((k-16*y*y) % h in units for y in range(h))
            assert count*5 >= h and 2*count >= h-3
    print("Modular sweep log2 loss below", loss)


def square_row(factors, multiplier):
    """Enumerate odd X,Y once for all requested offsets from a common center."""
    center = multiplier*prod(factors)
    low, high = center+min(factors), center+max(factors)
    counts = dict.fromkeys(factors, 0)
    for y in range(1, isqrt(high//16)+1, 2):
        term = 16*y*y
        x = isqrt(high-term)
        if x % 2 == 0:
            x -= 1
        while x > 0 and x*x+term >= low:
            offset = x*x+term-center
            if offset in counts:
                counts[offset] += 1
            x -= 2
    return counts


def locate(flags):
    """Read one parity in each half, then descend in an odd half."""
    middle = len(flags)//2
    for first, last in ((0, middle), (middle, len(flags))):
        if sum(flags[first:last]) % 2 == 0:
            continue
        while last-first > 1:
            cut = (first+last)//2
            if sum(flags[first:cut]) % 2:
                last = cut
            else:
                first = cut
        return first
    return None


def controls():
    trial = tuple(small_primes(65536))
    cases = primes = extras = skipped = 0
    located = cancelled = 0
    for factors, m, rows in (((13, 29, 37), 2, 1024), ((37, 53, 61), 2310, 64)):
        labels = []
        flags = []
        for x in range(rows, 2*rows):
            scale = 2*m*(2*x+1)
            counts = square_row(factors, scale)
            for p in factors:
                remaining = tuple(h for h in factors if h != p)
                n = 1 + prod(remaining)*scale
                assert n % 8 == p % 8 == 5
                prime = bool(fmpz(n).is_prime())
                if n % p == 0:
                    skipped += 1
                    assert not prime
                    mark = False
                else:
                    cases += 1
                    mark = bool(counts[p] % 2)
                    assert mark == (fmpz(n).divisor_sigma(0) % 4 == 2)
                    assert not prime or mark
                    primes += prime
                    extras += mark and not prime
                # This reduced control uses complete square removal.
                assert n < 65536**2
                clean = mark
                if mark:
                    for divisor in trial:
                        if divisor*divisor > n:
                            break
                        if n % (divisor*divisor) == 0:
                            clean = False
                            break
                assert clean == prime
                labels.append((n, remaining))
                flags.append(clean)
        for first in range(0, len(flags), 12):
            block = flags[first:first+12]
            index = locate(block)
            if index is None:
                cancelled += any(block)
                continue
            n, parts = labels[first+index]
            assert block[index] and prod(parts)**3 > n
            assert any(verify(n, parts, base) for base in range(2, 100))
            located += 1
    print("Valid pairs, primes, extra marks, skipped, certified, cancellations",
          cases, primes, extras, skipped, located, cancelled)
    assert (cases, primes, extras, skipped) == (3120, 476, 132, 144)
    assert (located, cancelled) == (192, 45)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this replay")
    ctx.threads = 1
    ctx.prec = 160
    holdout()
    estimates()
    controls()
    fixed_grid()
