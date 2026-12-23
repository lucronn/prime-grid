"""Three complete factor bands and the group readout after sieving."""

from hashlib import sha256
from math import isqrt, prod
from time import process_time

from flint import arb, ctx

from proth_diffusion_fareyrounds import even, singleton, tails, np

from proth_diffusion_fareypool import FIRST, SIZE, U
from proth_diffusion_fareysharing import MASK_HASH as PRIOR, mask as prior_mask

EDGE = 21
FINAL = 24
N = 13_894_426
MASK_HASH = "45f4e3692ade890429dfb67e35f0cfd3b2895727707aae8becd22d20e1843dcb"


def primes(lo, hi):
    table = bytearray([1])*(hi+1)
    for p in range(2, isqrt(hi)+1):
        if table[p]:
            table[p*p:hi+1:p] = bytes(len(range(p*p, hi+1, p)))
    # Two reduced forms for split primes. Encode which root to test by a small fraction.
    for g in (1, 29):
        for c in range(1, isqrt(hi*g//58)+1):
            shift = 58//g*c*c
            first = isqrt(max(0, lo-shift)//g)+1
            for b in range(first | 1, isqrt((hi-shift)//g)+1, 2):
                p = shift+g*b*b
                if table[p]:
                    yield p, g*b, c


def extend(live, bits, report=False):
    lo, hi = 1 << (bits-1), 1 << bits
    before = live.count(1)
    pairs = sha256()
    rows = raw = original = 0
    repeats = []
    # Determine both progressions before mutating the starting mask.
    entries = []
    for p, b, c in primes(lo, hi):
        assert lo < p <= hi
        square = p*p
        # Invert modulo p, then Hensel lift the label to check for a repeated factor.
        scale = pow(2, U, p)
        inv = pow(6*b*scale, -1, p)
        shift = FIRST*b*scale
        starts = sorted((sign*c-shift)*inv % p for sign in (-1, 1))
        factor = 29*pow(2, 2*U+1, square) % square
        for r in starts:
            s = FIRST+6*r
            n = (1+factor*s*s) % square
            assert n % p == 0
            h = -(n//p)*pow(12*factor*s, -1, p) % p
            j = r+h*p
            if j < SIZE and live[j]:
                assert (1+factor*(FIRST+6*j)**2) % square == 0
                repeats.append((j, p))
            original += live[r::p].count(1)
            raw += len(range(r, SIZE, p))
        entries.append((p, starts[0], starts[1]))
    entries.sort()
    prev = 0
    for p, a, b in entries:
        assert p > prev
        prev = p
        for r in (a, b):
            n = len(range(r, SIZE, p))
            struck = live[r::p].count(1)
            rows += struck > 0
            live[r::p] = bytes(n)
            pairs.update(p.to_bytes(4, "little")+r.to_bytes(4, "little"))
    assert repeats == ([(40_881_534, 2_200_981)] if bits == 22 else [])
    if report:
        print("Bits, split primes, raw, hits before striking, lifts, nonempty new rows", bits,
              len(entries), raw, original, repeats, rows)
        print("Progression digest", pairs.hexdigest())
        print("New exclusions and survivors", before-live.count(1), live.count(1))
        print("Final digest", sha256(live).hexdigest())
    return live


def mask(report=False):
    start = process_time()
    live = prior_mask()
    assert sha256(live).hexdigest() == PRIOR
    if report:
        print("Setup CPU", process_time()-start)
    for bits in range(EDGE+1, FINAL+1):
        begin = process_time()
        extend(live, bits, report)
        if report:
            print("Band CPU", process_time()-begin)
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    return live


def adaptive(k, d, p):
    size = k << d
    assert size <= N and size*p <= 1
    return 1-(1-p)**k*prod(even(k << j, p) for j in range(d))


def singleton_floor(k, depth, routes, p):
    length = k << (depth-routes)
    success = joint = singleton(length, p)
    for _ in range(routes):
        e = even(length, p)
        success, joint = joint+e*success, 2*e*joint
        length *= 2
    return success


def projections():
    p = arb("1.78825")/N
    tests = (arb("0.5").log()/(1-p).log()).ceil()
    assert tests == 5_385_647
    print("Tests, years with replay, required lift for 12 guesses", tests,
          ((1000+(tests+1)*2_300_000)/31_536_000).str(13),
          ((1-arb("0.5")**(arb(1)/12))/p).str(13))
    for k, d in ((12, 18), (11, 19), (12, 19), (6, 20), (5, 20)):
        print("Optimal under equal rates", k, d, adaptive(k, d, p).str(14))
    l = tails(FINAL)
    charge = (12 << 19)*(l*l/2+l/(1 << 48)+arb("1.6e-7")*l+tails(64))
    print("Upper raw charge", charge.str(14))
    for mean in ("1.5", "1.78825", "2.2"):
        pp = arb(mean)/N
        for k, d in ((12, 19), (6, 20)):
            # Identical number of positions in either layout.
            for r in (2, 3, 4):
                lower = singleton_floor(k, d, r, pp)-charge
                print("Mean, guesses, depth, splits, floor", mean, k, d, r, lower.str(14))
    assert singleton_floor(12, 19, 3, p)-charge > arb("0.5")


def routing(bits, routes, k):
    """bits is a zero-one vector in sorted survivor order."""
    start, end = 0, len(bits)
    for _ in range(routes):
        mid = (start+end)//2
        if np.count_nonzero(bits[start:mid]) % 2:
            end = mid
        else:
            start = mid
    word = int(np.bitwise_xor.reduce(np.flatnonzero(bits[start:end])//k, initial=0))
    return start+word*k


def ordered_prefix(live):
    size = 12 << 19
    ranks = np.empty(size, dtype="<u4")
    total = 0
    for offset in range(0, SIZE, 1 << 20):
        block = np.frombuffer(live, dtype=np.uint8, count=1 << 20, offset=offset)
        part = np.flatnonzero(block)[:size-total]
        ranks[total:total+len(part)] = part+offset
        total += len(part)
        if total == size:
            break
    assert total == size
    width = size//8
    print("Eight block endpoints and digest", ranks[width-1::width].tolist(), sha256(ranks).hexdigest())
    bits = np.zeros(size, dtype=np.uint8)
    checks = 0
    for k in (6, 12):
        for group in range(8):
            for j in (0, width//2-1, width-1):
                at = group*width+j
                bits[at] = 1
                first = routing(bits, 3, k)
                assert first <= at < first+k and live[int(ranks[at])]
                bits[at] = 0
                checks += 1
    print("Planted rank checks", checks)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    ctx.prec = 160
    projections()
    ordered_prefix(mask(True))
    print("Total CPU", process_time()-start)
