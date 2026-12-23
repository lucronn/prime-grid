"""Find all repeated divisor bands up to a given period in the split -7 grid."""
import csv
from hashlib import sha256
from io import StringIO
from math import ceil, gcd, isqrt, log, log1p, prod
from pathlib import Path
import sys
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_record_level7_predict import pixels
from grid_sphere_autoec import LEVEL, candidate, label_mod, strikes, test_label, trace_mod
from grid_sphere_ecendpoint import early_primes
from grid_sphere_ecodds import EXPECTED, target
from grid_strip_holdout import small_primes

LIMIT = 16_384
TRIAL = 16_381
TRIAL_HASH = "838f5c5f71b00a5c76a1291f42e11831be64eb8b771fa0c48f1b5147581cafb5"
FINAL = 20_640_378
FINAL_HASH = "da218fe27a319331167f28fb2e39f85e4333357a82a963fcd2e802530c859290"
DATA = Path(__file__).with_suffix(".csv")


def strip(value, excluded):
    """Remove every power of each common prime."""
    common = value.gcd(excluded)
    while common > 1:
        value //= common
        common = value.gcd(common)
    return value


def bands(period, content):
    """Split the content by the short norms Q_h = 3*2^(h-1) + S_(2h-1)."""
    trace, after, scale = 1, -5, 3
    for h in range(1, period//2+1):
        hit = gcd(trace+scale, content)
        if hit > 1:
            # This assertion checks the actual table, not a general simplicity claim.
            assert fmpz(hit).is_prime()
            yield period, h, hit
            content //= hit
            if content == 1:
                return
        trace, after = after, (-3*after-4*trace) % content
        scale = 2*scale % content
    raise AssertionError((period, content))


def table(limit):
    prime_divisors = [[] for _ in range(limit+1)]
    for p in small_primes(limit):
        for d in range(p, limit+1, p):
            prime_divisors[d].append(p)
    # lambda^d = a + b*lambda.  Need b only for proper divisors of a later d.
    a, b = fmpz(1), fmpz(0)
    short = [b]
    rows = []
    largest = 0
    for d in range(1, limit+1):
        a, b = -2*b, a+b
        if 2*d <= limit:
            short.append(b)
        sign = (-1)**d
        content = (a-sign).gcd(b)
        possible = (pow(a, LEVEL, abs(b))-sign).gcd(b)
        assert possible == content, (d, possible, content)
        largest = max(largest, content.bit_length())
        content = strip(content, 7)
        for p in prime_divisors[d]:
            if content == 1:
                break
            content = strip(content, short[d//p])
        if content > 1:
            rows.extend(bands(d, int(content)))
    assert len(set(p for _, _, p in rows)) == len(rows)
    print("Max content bits, records, large divisors", largest, len(rows),
          sum(p > TRIAL for _, _, p in rows))
    return rows


def serialize(rows):
    """The first three fields suffice to reuse the bands for any odd level."""
    text = StringIO()
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow(["period", "h", "prime", "b1_at_332192831", "b2_at_332192831"])
    for d, h, p in rows:
        writer.writerow([d, h, p, LEVEL*h % d, LEVEL*(1-h) % d])
    return text.getvalue()


def audit(rows):
    """Independent split-root tests, followed by direct integer checks on small levels."""
    assert fmpz(LEVEL).is_prime() and LEVEL > LIMIT
    assert all(pixels([p for _, _, p in rows]).values())
    controls = 0
    for d, h, p in rows:
        assert (p-1) % d == 0 and gcd(LEVEL, d) == 1
        root = (1+int(fmpz(-7).sqrtmod(p)))*pow(2, -1, p) % p
        ratio = (1-root)*pow(root, -1, p) % p
        assert pow(ratio, d, p) == 1
        for factor, _ in fmpz(d).factor():
            assert pow(ratio, d//int(factor), p) != 1
        assert sum(root*pow(ratio, a, p) % p == p-1 for a in (h, 1-h)) == 1
        for r in (h, 1-h):
            offset = LEVEL*r % d
            assert label_mod(LEVEL, offset, p) == label_mod(LEVEL, offset+d, p) == 0
        if d > 80:
            continue
        for level in (23, 47, 71, 95, 119, 143, 167, 191):
            for b in range(3, level//2+1):
                if b % 4 not in (0, 3):
                    continue
                label, _, _ = candidate(level, b)
                assert (label % p == 0) == (b % d in (level*h % d, level*(1-h) % d))
                controls += 1
    print("Independent checks at reduced labels", controls)
    print("Largest divisor and its bands", max(rows, key=lambda row: row[2]))
    periods = {p: (d, LEVEL*h % d, LEVEL*(1-h) % d) for d, h, p in rows}
    matching = 0
    for p in early_primes():
        cases = strikes(p)
        if cases:
            d, left, right = periods[p]
            assert len(cases) == 2*((p-1)//d)
            assert all(x % d in (left, right) for x in cases)
            matching += 1
    assert matching == 18
    print("Early elliptic primes with bands, all in this table", matching)


def transfer(rows):
    """Transfer the same table to the earlier density holdout and compare direct gcds."""
    levels = [n for n in range(359, 2256, 24) if fmpz(n).is_prime()]
    extra = prod(p for _, _, p in rows if p > TRIAL)
    largest = max(p for _, _, p in rows)
    wheel = fmpz.primorial_ui(TRIAL)
    tested = excluded = hits = 0
    for level in levels:
        size = level//2+1
        mask = bytearray(size)
        for d, h, p in rows:
            if p <= TRIAL:
                continue
            for r in (h, 1-h):
                start = level*r % d
                mask[start::d] = bytes([1])*len(range(start, size, d))
        for b in range(3, size):
            if b % 4 not in (0, 3):
                continue
            n = fmpz(candidate(level, b)[0])
            if n.gcd(wheel) > 1:
                continue
            assert n > largest
            assert bool(mask[b]) == (n.gcd(extra) > 1)
            tested += 1
            excluded += mask[b]
            if n.is_probable_prime():
                assert not mask[b] and test_label(level, b)
                hits += 1
    assert (len(levels), tested, excluded, hits) == (34, 2797, 196, 58)
    print("Transferred bands, inputs, exclusions, remaining and primes",
          tested, excluded, tested-excluded, hits)


def screen(rows):
    """Stream an exclusion mask in blocks. Digest includes unused b, set to zero."""
    stop = LEVEL//2+1
    block = 1 << 20
    cutoffs = [401, TRIAL, max(p for _, _, p in rows)]
    tables = []
    previous = 0
    for limit in cutoffs:
        tables.append([(d, LEVEL*r % d) for d, h, p in rows
                       if previous < p <= limit for r in (h, 1-h)])
        previous = limit
    counts = [0]*3
    digests = [sha256() for _ in counts]
    additional = None
    rate, _ = target()
    updated = rate*EXPECTED/FINAL
    half = ceil(log(0.5)/log1p(-updated))
    skip = FINAL-half
    total_b = kept = 0
    last_b = None
    for start in range(0, stop, block):
        length = min(block, stop-start)
        mask = bytearray(b"\1\0\0\1")*(length//4)
        assert len(mask) == length
        if start == 0:
            mask[0] = 0
        for i, classes in enumerate(tables):
            if i == 2 and start+length == stop:
                before = mask.copy()
            for d, offset in classes:
                first = (offset-start) % d
                mask[first::d] = bytes(len(range(first, length, d)))
            counts[i] += mask.count(1)
            digests[i].update(mask)
        if start+length == stop:
            index = next(i for i in reversed(range(length)) if before[i] and not mask[i])
            additional = start+index
        if counts[2] > skip:
            positions = np.flatnonzero(np.frombuffer(mask, dtype=np.uint8))+start
            used = positions[max(0, skip-(counts[2]-len(positions))):]
            if not kept:
                last_b = int(used[0])
            kept += len(used)
            total_b += int(used.sum())
    assert counts[:2] == [33_677_010, 22_526_459] and digests[1].hexdigest() == TRIAL_HASH
    assert counts[2] == FINAL and digests[2].hexdigest() == FINAL_HASH
    products = (3*LEVEL-7)*kept-total_b
    # Also counted by scanning the saved residue classes in descending order.
    assert kept == half == 8_447_602
    assert last_b == 98_121_500 and products == 7_302_700_215_378_107
    for limit, n, digest in zip(cutoffs, counts, digests, strict=True):
        print("Max prime in table, unresolved labels, SHA-256", limit, n, digest.hexdigest())
    print("Extra exclusions vs trial and original", counts[1]-counts[2], counts[0]-counts[2])
    print("Modeled rate, tests for half, last b, product count, seconds per trial",
          updated, half, last_b, products, 365*86400/kept)
    return additional


def expanded(b, rows):
    """Check a full-height new strike by expanding the exact trace with no modular powers."""
    factors = [(d, h, p) for d, h, p in rows if b % d in (LEVEL*h % d, LEVEL*(1-h) % d)]
    assert factors and all(p > TRIAL for d, h, p in factors)
    m = LEVEL-2*b
    assert 0 < m < 100_000
    value, next_value = 2, 1
    for _ in range(m):
        value, next_value = next_value, next_value-2*value
    n = (fmpz(1) << LEVEL)+(fmpz(value) << b)+1
    assert n.bit_length() in (LEVEL, LEVEL+1)
    assert (b, m, value) == (166_096_388, 55, -324_596_173)
    assert all(n % p == 0 and n > p for _, _, p in factors)
    assert n.gcd(fmpz.primorial_ui(TRIAL)) == 1
    print("Expanded b, m, trace, bits, witnesses", b, m, value, n.bit_length(), factors)


def relation_bound():
    """Every prime at the production level has a long ratio period."""
    L = LEVEL
    assert L % 7 == 5 and (L+1) % 128 == 64
    for shift, expected in ((2, 2), (3, L-2)):
        k = (L+1) >> shift
        assert trace_mod(2*k, L)*pow(2, -k, L) % L == expected
    threshold = (L-L//2)*L+(L//2)**2
    assert threshold == (3*L*L+1)//4
    print("Prime period lower bound", threshold)
    for d in (256, LIMIT, L-1):
        k = isqrt((4*d)//3)+1
        assert 3*k*k > 4*d
        print("Period at most, ordinary divisor below power of two", d, k+2)
    controls = 0
    for level in range(23, 336, 24):
        for b in range(3, level//2+1):
            if b % 4 not in (0, 3):
                continue
            n, real, imag = candidate(level, b)
            if not fmpz(n).is_prime():
                continue
            root = -real*pow(imag, -1, n) % n
            lam = (1+root)*pow(2, -1, n) % n
            u = (1-lam)*pow(lam, -1, n) % n
            assert pow(-lam, level, n)*pow(u, b, n) % n == 1
            bound = (level-b)*level+b*b
            modulus = gcd(level, n-1)
            x = 1
            for j in range(1, (bound+modulus-1)//modulus):
                x = x*u % n
                assert x != 1
            controls += 1
    assert controls == 22
    print("Small verified prime periods checked", controls)


def density_limit():
    """Optimistic ceilings inside the random-norm model for period sieving."""
    budget = 8*320*10**9*365*86400
    max_d = (3+isqrt(9+16*budget))//2
    assert max_d*(max_d-3) <= 4*budget < (max_d+1)*(max_d-2)
    log2 = arb(2).log()
    # Brun–Titchmarsh in dyadic intervals for primes 1 modulo 2L.
    exceptional = 8*(1+arb(LEVEL+2).log())/((LEVEL-1)*log2)
    assert exceptional < arb("0.000001")
    for d in (LEVEL-1, max_d):
        bits = isqrt((4*d)//3)+3
        log_x = bits*log2
        assert 3*(bits-2)**2 > 4*d
        assert log_x > 14_000 and arb("0.05")/log_x**2 < arb("0.001")
        s = 1+1/log_x
        # Compare the finite character product with L(s,chi), then L(1,chi).
        low_loss = 1+6/log_x
        high_loss = arb("1.001")*s*(-arb(1)).exp()/(1-arb(2)**(-bits))
        correction = s*(low_loss+high_loss+exceptional).exp()*(1+1/(5*log_x**2))
        assert correction < 4
        rate = correction*arb.const_euler().exp()*bits/(LEVEL-1)
        assert 14*rate < arb("0.047")
        print("Period cap, ordinary factor bits, correction, 5 and 14 picks percent",
              d, bits, float(correction), float(500*rate), float(1400*rate))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 144
    started = process_time()
    rows = table(LIMIT)
    tabulated = process_time()
    audit(rows)
    audited = process_time()
    b = screen(rows)
    sieved = process_time()
    expanded(b, rows)
    relation_bound()
    density_limit()
    before_transfer = process_time()
    transfer(rows)
    data = serialize(rows)
    print("Table SHA-256", sha256(data.encode()).hexdigest())
    if sys.argv[1:] == ["--record"] and not DATA.exists():
        with DATA.open("x") as output:
            output.write(data)
    assert DATA.read_text() == data
    print("CPU seconds for table, audit, mask, full example and bounds, transfer",
          tabulated-started, audited-tabulated, sieved-audited, before_transfer-sieved,
          process_time()-before_transfer)
