"""Independent grid, terminal, word and growth checks for grid_parallel_quotient.cpp."""
from hashlib import sha256
from math import comb, gcd, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_strip_holdout import small_primes

M = 332_192_810
SIDE = 1024
ROWS = [1+6*i for i in range(SIDE)]
COLS = [1+6*((1 << 26)+i) for i in range(SIDE)]
MASK = (1 << 64)-1
MULTIPLIER = 0x9e3779b185ebca87


def direct(m, s, side, expected):
    t = fmpz(3)**(1 << s)
    following = t*t
    if m == 634:
        shifted = t + (1 << 64)
        assert (shifted >> (m-24)) == (t >> (m-24))
        shifted_square = shifted*shifted
    first = second = 0
    for u in ROWS[:side]:
        for v in COLS[:side]:
            n = (fmpz(u*v) << m)+1
            a = int((t % n) & MASK)
            b = int((following % n) & MASK)
            if m == 634:
                assert ((shifted % n) & MASK) == a
                assert ((shifted_square % n) & MASK) != b
            first = (MULTIPLIER*first+a) & MASK
            second = (MULTIPLIER*second+b) & MASK
    assert (first, second) == expected
    print("independent reductions", m, side*side, hex(first), hex(second))


def terminal():
    m = 64
    hs = [u*v for u in ROWS[:16] for v in COLS[:16]]
    assert len(set(hs)) == len(hs)
    for base in (prod(ROWS[:16])*prod(COLS[:16]), lcm(*hs)):
        hits = flags = 0
        for h in hs:
            assert h < 1 << m and base % h == 0 and (base//h) % 2
            n = (h << m)+1
            assert n % 24 == 17
            t = pow(3, base << (m-1), n)
            assert (t == n-1) == bool(fmpz(n).is_prime())
            hits += t == n-1
            flags += t & MASK == 0
        print("complete small tests, common bits, primes, zero words", len(hs),
              base.bit_length(), hits, flags)
        assert hits == flags == 16


def screen():
    """Eliminate multiples by arithmetic progressions down each grid column."""
    live = [bytearray([1])*SIDE for _ in ROWS]
    for p in small_primes(16_381):
        if p < 5:
            continue
        target = -pow(2, -M, p) % p
        inv = pow(6, -1, p)
        for x, u in enumerate(ROWS):
            if u % p == 0:
                continue
            y = (target*pow(u, -1, p)-COLS[0])*inv % p
            if y >= SIDE:
                continue
            live[x][y::p] = bytes(1+(SIDE-1-y)//p)
    # Independent residue GCD checks for a deterministic sample over the whole mask.
    wheel = prod(small_primes(16_381))
    step = pow(2, M, wheel)
    for i in range(0, SIDE**2, 1049):
        x, y = divmod(i, SIDE)
        assert live[x][y] == (gcd(1+step*ROWS[x]*COLS[y], wheel) == 1)
    count = sum(map(sum, live))
    digest = sha256(b"".join(live)).hexdigest()
    assert digest == "3c9b409b443a3be3a08809be60ff19bf4cea1f61f9ed164c5b181051143c6d69"
    print("screen through 16381, survivors, mask SHA-256", count, digest)

    # Check every surviving position directly for the next prime.
    p = 16_411
    assert [q for q in range(16_382, p+1) if fmpz(q).is_prime()] == [p]
    step = pow(2, M, p)
    extra = [(x, y) for x, u in enumerate(ROWS) for y, v in enumerate(COLS)
             if live[x][y] and (1+step*u*v) % p == 0]
    assert len(extra) == 10 and extra[0] == (77, 500)
    for multiplier in (1, prod(ROWS)*prod(COLS), lcm(*ROWS)*lcm(*COLS)):
        assert pow(3, multiplier*2, p) != 1 and p % 4 == 3
        assert pow(3, multiplier, 13) == 3
    print("extra exclusions at 16411", extra)
    return count, count-len(extra)


def representation(count):
    log_lcm = count*M-42*comb(count, 2)
    window = log_lcm.bit_length()
    assert 2**window-1 >= log_lcm > 0
    charge = arb(log_lcm)*(M-window)/(window+1)
    years = charge/(8*320_000_000_000*365*86400)
    print("labels, lcm bit floor, window, dense-write years",
          count, log_lcm, window, float(years))
    ln3 = arb(3).log()/arb(2).log()
    for j in (28, 29, 30, 40, 46, 47):
        height = (1 << j)*ln3
        if height < log_lcm:
            required = min(height, log_lcm-height-1)
            print("step, minimum common height, minimum d with m-bit coefficients",
                  j, int(required.floor().unique_fmpz()),
                  int((required/M).floor().unique_fmpz()))


def reference_odds(remaining):
    """Illustrative independent random-integer model, conditional on this sieve."""
    weight = prod(arb(p)/(p-1) for p in small_primes(16_411))
    for h in (COLS[0], ROWS[-1]*COLS[-1]):
        log_size = M*arb(2).log()+arb(h).log()
        probability = weight/log_size
        chance = 1-(1-probability)**remaining
        median = arb(0.5).log()/(1-probability).log()
        print("heuristic per survivor, batch probability, median tests",
              float(probability), float(chance), float(median))


def parameters():
    ln2 = arb(2).log()
    assert ROWS[-1]*COLS[-1] < 1 << 42
    assert ROWS[-1]*(COLS[-1]-COLS[0]) < 6*COLS[0]
    assert (1 << 28) < COLS[0] and all(p % 6 == 1 for p in ROWS+COLS)
    assert (M+28)*ln2 > 100_000_008*arb(10).log()
    assert (M+42)*ln2 < 100_000_013*arb(10).log()
    h = prod(ROWS)*prod(COLS)
    j = lcm(*ROWS)*lcm(*COLS)
    assert h.bit_length() == 40677 and j.bit_length() == 28530
    assert h % j == 0 and (h//j).bit_length() == 12148
    packet = 2*(64+h.bit_length())+64+(h*h).bit_length()+2*(64+24)
    assert (packet+7)//8 == 20385
    # The full-size run checks these top bits and a rational-separation
    # certificate on the top 100,000 bits of the next middle digit.
    assert 2**22 < 5667068 < 3*2**21
    assert (1+pow(2, M, 13)*ROWS[0]*COLS[5]) % 13 == 0
    assert pow(3, 3, 13) == 1 and pow(3, 1, 13) != 1
    assert M-1-28530-40680-1 == 332123598
    height = (1 << 28)*arb(3).log()/ln2
    assert height > M+93267321 and 2*height < 2*M+186534644
    assert 2*height-2*M+12002 < 332123598
    assert height-M-28530-1 > 93238790
    assert 2**20*2**12000*j < h*(1 << 28)
    full = 2*(M+42)*SIDE**2
    shared = sum(int((height*k).floor().unique_fmpz())+1 for k in (1, 2))
    shared += (42+84)*SIDE**2
    print("explicit versus shared bytes, ratio", full//8, (shared+7)//8, full/shared)
    print("packet bytes, nonconstant subcube contrasts", (packet+7)//8, 4**20-3**20)
    print("signed Walsh TB floors", *(bits*(SIDE**2-1)/8e12 for bits in (93238790, 332123598)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.threads = 1
    ctx.prec = 192
    parameters()
    direct(634, 9, 256, (0xafeebd15bad2d268, 0xb52f16fdbeeb26c3))
    direct(10138, 13, 128, (0x48e528a2b1c7149b, 0x3ee4ef5ffed906f2))
    direct(162204, 17, 32, (0x474531aa153ebbd7, 0xed86794558d35573))
    terminal()
    representation(SIDE**2)
    screened, remaining = screen()
    representation(screened)
    print("Conditional on a prime or another nontrivial witness in the remaining batch")
    representation(remaining)
    reference_odds(remaining)
    print("CPU seconds", round(process_time()-start, 3))
