"""Reusable residue mask and corrected two-square parities for fresh prime grids."""
from hashlib import sha256
from math import isqrt, lcm
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx

from grid_parallel_mirrorcheck import M, START, STOP
from grid_parallel_transfer import smooth_constant
from grid_strip_holdout import small_primes

SHIFT_BITS = 140_000_000
EXP = 186_140_406
COUNT = 662_388_488 + 6_415_817
MAX_BITS = 332_192_879


def transfer():
    """Rebuild the new coefficient modulo every prime in the archived test."""
    P = fmpz.primorial_ui(START)//6
    S = fmpz.primorial_ui(STOP)//(6*P)
    L0 = smooth_constant()
    L, K = P*L0, P*L0**2
    u = pow(fmpz(2), M, S)*L**2 % S
    old = u*(1+144*u) % S
    step = pow(fmpz(2), EXP, S)*K % S
    a = old*pow(step, -1, S) % S
    a += S*((K%6-a)*S%6)
    assert 0 < a < 6*S and K*a%6 == 1 and a*step%S == old
    # Cross-check using the two original terms and the unreduced scale.
    wheel = P*S
    old_pair = (pow(fmpz(2), M, wheel)*L**2
                +144*pow(fmpz(2), 2*M, wheel)*L**4) % wheel
    assert (pow(fmpz(2), EXP, wheel)*K*a) % wheel == old_pair
    assert (6*K*S).bit_length() == 6_052_406
    assert (3*wheel).bit_length() <= 5_766_920
    lower = EXP + SHIFT_BITS + (6*K*S).bit_length()-1
    upper = lower+2+66
    assert lower == 332_192_811 and upper == MAX_BITS < 2*EXP
    scale = arb(2).log()/arb(10).log()
    assert lower*scale > 100_000_000 and upper*scale < 100_000_021
    encoded = int(a).to_bytes((a.bit_length()+7)//8, "big")
    print("K, S, a bits and offset SHA-256", K.bit_length(), S.bit_length(),
          a.bit_length(), sha256(encoded).hexdigest())
    print("Decimal log bounds", float(lower*scale), float(upper*scale))


def error_bounds():
    """Finite products with explicit outward rounding for rough-number sums."""
    primes = list(small_primes(STOP))
    assert len(primes) == 283146
    unit = 10**80
    upper = unit
    for p in primes:
        upper += (upper+p-2)//(p-1)
    assert 10*upper < 271*unit
    print("Upper estimate for B/phi(B)", float(arb(upper)/unit))
    tail = {}
    for k in (2,4,8):
        first = (unit*arb(k).zeta()).floor().unique_fmpz()
        assert first is not None
        low, high = int(first), int(first)+1
        for p in primes:
            power = p**k
            low -= (low+power-1)//power
            high -= high//power
        assert unit < low < high
        tail[k] = arb(high-unit)/unit
        print("Rough series", k, float(arb(low-unit)/unit), float(tail[k]))
    factor = 2*arb("27.1")*COUNT/((SHIFT_BITS-512)*arb(2).log())
    single = 2*arb("27.1")/(SHIFT_BITS*arb(2).log())
    assert single*13*2**16 < arb("0.47585")
    assert single*895208 < arb("0.5")
    print("Uniform prior prime cap, 13 attempts with 16 answers", float(single),
          float(13*2**16*single))
    # Large h: count p first, then at most four roots for h modulo 2^EXP.
    assert (MAX_BITS-200_000_000)+2-SHIFT_BITS < -7_807_098
    assert SHIFT_BITS-100_000_000 > 256 and MAX_BITS < 2*EXP
    assert COUNT < 1 << 30
    for k, cap in ((2, "5.784e-6"), (4, "1.254e-19"), (8, "2.124e-46")):
        series = tail[2] if k == 2 else (1+tail[2])*tail[k]
        bound = factor*series+arb(2)**-225
        assert bound < arb(cap)
        print("Batch false-positive upper bound", k, float(bound))
    assert (1 << 24)*21 > MAX_BITS


def circles(width):
    """Pack the x exponents into bits, then shift and XOR once per positive y."""
    last = 24*(width-1)+17
    data = bytearray((width+7)//8)
    for x in range(1, isqrt(last-16)+1, 2):
        if x%3:
            i = (x*x-1)//24
            data[i//8] |= 1 << (i%8)
    left = int.from_bytes(data, "little")
    out = 0
    for y in range(4, isqrt(last-1)+1, 4):
        if y%3:
            out ^= left << ((y*y-16)//24)
    raw = (out & ((1 << width)-1)).to_bytes(len(data), "little")
    return np.unpackbits(np.frombuffer(raw, np.uint8), bitorder="little")[:width]


def lift(bits, power):
    # r=24i+17 and d^power*r=24t+17 place t in one strided array.
    out = bits.copy()
    limit = 24*(len(bits)-1)+17
    d = 5
    while 17*d**power <= limit:
        if d%3:
            step = d**power
            first = 17*(step-1)//24
            part = out[first::step]
            part ^= bits[:len(part)]
        d += 2
    return out


def reference(width):
    """Enumerate p^e h^k independently. Require h coprime to p."""
    last = 24*(width-1)+17
    masks = {k: np.zeros(width, dtype=np.uint8) for k in (2,4,8,16)}
    true = np.zeros(width, dtype=np.uint8)
    sieve = np.ones(last+1, dtype=np.bool_)
    sieve[:2] = False
    for p in range(2, isqrt(last)+1):
        if sieve[p]:
            sieve[p*p::p] = False
    true[:] = sieve[17::24]
    for p in (24*np.flatnonzero(true)+17).tolist():
        ppower, exponent = p, 1
        while ppower <= last:
            for k, mask in masks.items():
                if exponent%(2*k) >= k:
                    continue
                mask[(ppower-17)//24] = 1
                h = 5
                while ppower*h**k <= last:
                    if h%3 and h%p:
                        mask[(ppower*h**k-17)//24] = 1
                    h += 2
            exponent += 2
            ppower *= p*p
    return true, masks


def gcd_masks(width):
    """Independently count positive representations filtered by their common divisor."""
    last = 24*(width-1)+17
    bound = isqrt(last)
    xs = np.arange(1, bound+1, 2)
    xs = xs[xs%3 != 0]
    masks = {k: np.zeros(width, dtype=np.uint8) for k in (2,4,8,16)}
    valid = {}
    for k in masks:
        table = np.zeros(bound+1, dtype=np.bool_)
        v = 1
        while v**(k//2) <= bound:
            table[v**(k//2)] = True
            v += 1
        valid[k] = table
    for y in range(4, bound+1, 4):
        if y%3 == 0:
            continue
        x = xs[xs*xs <= last-y*y]
        positions = (x*x+y*y-17)//24
        common = np.gcd(x, y)
        for k in masks:
            masks[k][positions] ^= valid[k][common]
    return masks


def toy_grid(bits, true):
    """Select complete Proth grids with one exponent per group."""
    size = primes = groups = 0
    timings = [0.,0.]
    for m in (8,10,12):
        top = min((1 << m)-1, (24*(len(bits)-1)+16) >> m)
        for a in range(1, min(1 << m, 1024), 6):
            js = [j for j in range(1, isqrt(top//a)+1, 2) if j%3]
            if len(js) < 2:
                continue
            values = [1+(a*j*j << m) for j in js]
            ids = [(n-17)//24 for n in values]
            assert min(ids) >= 0 and max(ids) < len(bits)
            begin = process_time()
            base = a*lcm(*js)**2
            common = pow(fmpz(3), base << (m-1), fmpz(lcm(*values)))
            shared = [int((common+1)%n == 0) for n in values]
            timings[0] += process_time()-begin
            begin = process_time()
            direct = [int(pow(3,n//2,n)==n-1) for n in values]
            timings[1] += process_time()-begin
            assert shared == direct == true[ids].tolist() == bits[ids].tolist()
            groups += 1
            size += len(js)
            primes += sum(direct)
    print("Reduced groups, visits, prime visits, shared/separate CPU s",
          groups, size, primes, *timings)


def remove_powers(bits):
    """On this small interval all remaining extra marks are odd powers."""
    end = 24*(len(bits)-1)+17
    for a in range(17, end+1, 24):
        n = a**3
        if n > end:
            break
        while n <= end:
            bits[(n-17)//24] = 0
            n *= a*a


def direct_sieve(width):
    """Time an Eratosthenes sieve on precisely the same 24t+17 positions."""
    end = 24*(width-1)+17
    keep = bytearray([1])*width
    for p in small_primes(isqrt(end)):
        if p > 3:
            start = ((p*p-17)+23)//24
            start += (-17*pow(24,-1,p)-start)%p
            if start < width:
                keep[start::p] = bytes(1+(width-1-start)//p)
    return np.frombuffer(keep, dtype=np.uint8)


def check_queries(marked):
    """Evaluate the mask on its support to check the decoder, separately from producing it."""
    ring = fmpz_mod_poly_ctx(2)
    x = ring([0,1])
    modulus = x**64+x**4+x**3+x+1
    assert modulus.is_irreducible()
    assert COUNT <= 10*2**26
    rng = Random(18067)

    def positions(n, support):
        for tries in (1,2):
            t, v = rng.getrandbits(64), rng.getrandbits(64)
            field = ring([(t >> k)&1 for k in range(64)])
            hits = []
            for i in support:
                residue = field.pow_mod(int(i),modulus)
                word = sum(int(c)<<k for k,c in enumerate(residue.coeffs()))
                if (v&word).bit_count()%2:
                    hits.append(i)
            if len(hits)%2:
                lo,hi = 0,n
                calls = tries
                while hi-lo > 10:
                    mid = (lo+hi)//2
                    calls += 1
                    if sum(lo<=i<mid for i in hits)%2:
                        hi = mid
                    else:
                        lo = mid
                assert calls <= 28 and any(lo<=i<hi for i in support)
                return calls
        return 0

    # Small real coefficient windows and several planted large supports.
    groups = [np.flatnonzero(marked[i:i+61]).tolist() for i in range(0,6100,61)]
    small = [positions(61, hits) for hits in groups if hits]
    large = [positions(COUNT, support)
             for support in ([0],[COUNT-1],[0,COUNT-1],list(range(32)),
                             rng.sample(range(COUNT),374))
             for _ in range(16)]
    print("Selected nonempty small windows, planted large windows, peak queries",
          sum(bool(v) for v in small), len(small), sum(bool(v) for v in large),
          len(large), max(large))


def middle_band():
    """Look for cancellations in a pooled coarse two-square test at reduced size."""
    # Check the inequalities of the prize-size construction using bit bounds.
    r = 80_000_000
    assert r < EXP and r+5_766_920+166_096_440+4 < 252_000_000
    assert 332_192_811-108 > 252_000_001
    # A small odd wheel. Choose x,y residues by actual finite-field searches.
    r = 15
    block, wheel = 1 << r, 3*5*7*11*13
    modulus = block*wheel
    scale = (1 << 80)*5*7*11*13
    if scale%3 != 1:
        scale *= 5
    labels = [1+scale*j*j for j in (1,5,7)]
    top = labels[-1]
    start = isqrt(top//2)
    window = 16*modulus*isqrt(top)
    assert top-labels[-2] > 2*window and top%24 == 17
    # Build simultaneous roots in the odd wheel separately from the binary part.
    roots = {z*z%wheel: z for z in range(wheel)}
    a, b = next((z, roots[(top-z*z)%wheel]) for z in range(wheel)
                if (top-z*z)%wheel in roots)
    inverse = pow(block,-1,wheel)

    def lift_into_band(z, target):
        t = z+block*((target-z)*inverse%wheel)
        return start+(t-start)%modulus

    by_square = {x*x%block: x for x in range(1,block,2)}
    xs, ys = [], []
    for u in range(1, block//64, 2):
        y = 4*u
        x = by_square[(top-y*y)%block]
        xs.append(lift_into_band(x, a))
        ys.append(lift_into_band(y, b))
    assert len(xs) == block//128
    for i,x in enumerate(xs):
        for j,y in enumerate(ys):
            total = x*x+y*y
            assert x%2 and y%4 == 0 and (total-top)%wheel == 0
            assert abs(total-top) < window and 4*total > top+window
            count = sum(abs(total-n)<window and (total-n)%modulus==0 for n in labels)
            assert count == int(i==j)
    print("Coarse two-square matrix, wheel, entries checked, rank", wheel, len(xs)**2, len(xs))


def replay():
    width = 1 << 19
    begin = process_time()
    bits = circles(width)
    elapsed = process_time()-begin
    print("Raw theta CPU s", elapsed)
    ref_time = process_time()
    true, expected = reference(width)
    print("Independent mask CPU s", process_time()-ref_time, "primes", int(true.sum()))
    direct_masks = gcd_masks(width)
    for k in (2,4,8,16):
        start = process_time()
        if k > 2:
            bits = lift(bits, k//2)
        elapsed += process_time()-start
        assert np.array_equal(bits, expected[k])
        assert np.array_equal(bits, direct_masks[k])
        assert np.all(bits >= true)
        print("Layer, marks, extra, cumulative producer CPU s", k, int(bits.sum()),
              int(bits.sum()-true.sum()), round(elapsed,6))
        for e in (2,4,8):
            n = 17*5**e
            assert bits[(n-17)//24] == int(e%k == 0)
    toy_grid(bits, true)
    start = process_time()
    remove_powers(bits)
    elapsed += process_time()-start
    start = process_time()
    sieved = direct_sieve(width)
    direct = process_time()-start
    assert np.array_equal(bits, true) and np.array_equal(sieved, true)
    print("Complete parity vs direct sieve CPU s and ratio", elapsed, direct, elapsed/direct)
    check_queries(bits)
    middle_band()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 384
    ctx.threads = 1
    transfer()
    error_bounds()
    replay()
