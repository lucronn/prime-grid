"""Store the address in the label and read two unweighted products of LCM jumps."""
from functools import cache
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import is_prime
import numpy as np

from grid_affine_depth import N, TWO, W, primary
from grid_order_new_theta36_line import K_BITS
from grid_order_new_theta36_axisrounds import single_word_upper
from grid_order_new_theta36_screenyield import Y, linked, wheel_ratio
from grid_order_new_theta36_axissparse import timed
from grid_strip_holdout import small_primes


R = 1 << 22
ROWS = 32_768
WIDTHS = (128, 80)
MODULUS = 8*R
RAW_BITS = K_BITS-24
LEVEL = 110_585_000


def bounds():
    density, _, _, _, _, _, global_loss = primary()
    small, large = wheel_ratio()
    log_two = TWO.log()
    assert global_loss < TWO**-53 and 8*R*W < 1 << 60
    assert 4*W*2*R < 1 << 60 and RAW_BITS == 221_243_896
    assert RAW_BITS-216_442_000 > 1000
    h_low = density/large-TWO**-1000
    h_high = density/small+TWO**-1000
    low = density*(1-TWO**-59)/((N+2)*log_two*h_high)
    high = density*(1+TWO**-58)/(N*log_two*h_low)
    # Fixed stride. Each prime of L causes the two excluded classes to coincide.
    log_z = LEVEL*log_two
    main = 2*density*large*(1+TWO**-492)**2/log_z**2/h_low
    rest = (1+log_z)**2*TWO**(2*LEVEL-RAW_BITS)/h_low
    pair = main+rest
    assert pair < arb("18.1")*high**2
    power_loss = 2*R*(N+2)*TWO**((N+2)//2-RAW_BITS)/h_low
    assert power_loss < TWO**-55_147_400
    print("Acceptance, slot rates, pair ceiling", *(v.str(16) for v in
          (h_low, h_high, low, high, pair)))

    def group(rows, width):
        assert rows*width <= R and width < Y
        mean = width*high
        assert 2*mean < 1
        one = rows*(width*low-width*(width-1)*pair)*(1-mean)**(rows-1)
        assert one > 0
        return one, (1+(1-2*mean)**rows)/2, (1-mean)**rows

    for rows, widths, adaptive in (
            (ROWS, WIDTHS, True), (1024, (4096, 2670), True),
            (65_536, (64, 40), True),
            (ROWS, (116, 116), False)):
        assert 2*rows*(1-h_low)**512 < TWO**-120
        first, even, empty = group(rows, widths[0])
        second = group(rows, widths[1])[0]
        if not adaptive:
            assert rows*max(widths) < R
        success = first+(even if adaptive else empty)*second-TWO**-40
        assert success > arb("0.5")
        print("Adaptive, rows per group, widths, positions, success lower",
              adaptive, rows, widths, rows*sum(widths), success.str(15))
    # Any 22-bit adaptive answer can nominate at most R slots across replies.
    upper = 1-(1-WIDTHS[0]*high)**ROWS+TWO**-40
    assert upper < arb("0.46")
    print("22-bit one-nomination upper", upper.str(15))
    fixed = single_word_upper(ROWS, 116, 116*high, 116*115*pair, TWO**-40)
    assert fixed < arb("0.49")
    print("43-bit fixed abelian product upper", fixed.str(15))

    for bits, slack in ((1024, 256), (65_536, 2048)):
        # A rough d has at most bits/27 prime divisors. The harmonic sum is
        # bounded by adding a Y-smooth multiplier of at most 2^slack.
        rough = (1+(bits+slack)*log_two)/(small*(1-arb(56)/slack))
        inflation = (arb(bits)/(27*(Y-1))).exp()
        assert rest*TWO**bits < TWO**-8000
        partner = main*inflation*rough*(1+TWO**-1000)+rest*TWO**bits
        cofactor = 2*density*(1+TWO**-492)*rough*(1+TWO**-1000)
        cofactor /= (RAW_BITS-bits-1)*log_two*h_low
        any_power = 2*R*(N+2)*TWO**(bits+(N+2)//2-RAW_BITS)/h_low
        assert any_power < TWO**-55_000_000
        nonempty = max(WIDTHS)*cofactor+any_power
        assert nonempty < arb("0.081")
        mixed = ROWS*sum(w*(w-1) for w in WIDTHS)*partner
        ceiling = mixed + 731*high/(1-nonempty) + any_power + TWO**-40
        assert ceiling < (arb("0.00971") if bits == 1024 else arb("0.40680"))
        print("Dilation cutoff bits, rough sum, nonempty row, mixed event, 731 upper",
              bits, *(v.str(12) for v in (rough, nonempty, mixed, ceiling)))
        shorter = 65_536*(64*63+40*39)*partner
        shorter += 731*high/(1-nonempty/2-any_power)+any_power+TWO**-40
        assert shorter < (arb("0.00487") if bits == 1024 else arb("0.20158"))
        print("64 and 40 columns, 731 upper", shorter.str(12))


# Products of the first m odd integers. A block translation is linear modulo
# 2^25 since (2*4096)^2 is a multiple of 2^25.
BLOCK = 4096
PRODUCT = [1]
INVERSES = [0]
for j in range(BLOCK):
    odd = 2*j+1
    PRODUCT.append(PRODUCT[-1]*odd % MODULUS)
    INVERSES.append((INVERSES[-1]+pow(odd, -1, BLOCK)) % BLOCK)


def odd_product(n):
    blocks, tail = divmod(((n % MODULUS)+1)//2, BLOCK)
    whole = 1+blocks*(PRODUCT[-1]-1)
    shift = 1+blocks*2*BLOCK*INVERSES[tail]
    return whole*PRODUCT[tail]*shift % MODULUS


@cache
def odd_lcm(n):
    """Evaluate the odd LCM by combining identical floor quotients."""
    correction = 1
    d = 3
    while d <= n:
        quotient = n//d
        last = n//quotient
        copies = (last-d)//2+1
        correction = correction*pow(odd_lcm(quotient), copies, MODULUS) % MODULUS
        d += 2*copies
    return odd_product(n)*pow(correction, -1, MODULUS) % MODULUS


def jump(n):
    return odd_lcm(n)*pow(odd_lcm(n-1), -1, MODULUS) % MODULUS


def draw(rng, q, power, wheel, size, rows, widths, adaptive):
    """Reduced wheel W=6. The two groups occupy disjoint classes mod 2*size."""
    step = (24 if adaptive else 12)*q
    origin = 1+step//2 if adaptive else 1
    k = ((1 << power)+step-1)//step
    groups = []
    for group, width in enumerate(widths):
        starts = []
        for i in range(rows):
            offset = group*size+i*width+int(not adaptive)
            a = k+(wheel*offset-k) % (2*size)
            choices = (2*k-1-a)//(2*size)+1
            for _ in range(512):
                first = origin+step*(a+2*size*rng.randrange(choices))
                if gcd(first, wheel) == 1:
                    starts.append(first)
                    break
            else:
                raise AssertionError("Start exhausted")
        groups.append(starts)
    stride = step*wheel
    assert max(map(max, groups))+stride*(max(widths)-1) < q**3
    return groups, origin, stride


def decode(products, origin, stride, size, widths, rows, adaptive):
    if adaptive:
        chosen = 0 if products[0] & 4 else 1
        # Only bits 3 and above of the chosen product are read.
        code = products[chosen]//8-origin//8
        index = code*pow(stride//8, -1, size) % size
    else:
        normalized = [value if value % 4 == 1 else -value for value in products]
        chosen = 0 if normalized[0] % (4*size) != 1 else 1
        code = (normalized[chosen]-1)//4
        index = code*pow(stride//4, -1, size) % size - 1
    if 0 <= index < rows*widths[chosen]:
        return chosen, index
    return None


def prefix_checks():
    assert PRODUCT[-1] % (2*BLOCK) == 1 and INVERSES[-1] == 0
    maximum = 5_000_000
    powers = {}
    for p in small_primes(maximum):
        if p == 2:
            continue
        k = p
        while k <= maximum:
            powers[k] = p
            k *= p
    running = lcm = 1
    for n in range(1, maximum+1):
        if n % 2:
            running = running*n % MODULUS
        assert odd_product(n) == running
        lcm = lcm*powers.get(n, 1) % MODULUS
        if n < 1000 or n % 32768 == 0 or n == maximum:
            assert odd_lcm(n) == lcm
    assert odd_product(MODULUS-1) == 1
    print("Verified product prefixes and cached LCM entries", maximum, odd_lcm.cache_info())
    return powers


def small(powers):
    rng = Random(2310)
    q, size, rows, widths = 257, 8, 2, (3, 2)
    cutoffs = (1, 31, 255, 4095)

    @cache
    def partial(n):
        # Reduced oracle for each cutoff. A nontrivial report at d
        # contributes one factor of the base prime p when n/d=p^e.
        reports = {}
        for d in range(1, isqrt(n)+1, 2):
            if n % d == 0:
                for k in {d, n//d}:
                    if k > 1 and n//k in powers:
                        reports[k] = powers[n//k]
        assert n == powers.get(n, 1)*prod(reports.values())
        return [n*pow(prod(p for d, p in reports.items() if d <= z), -1, 8*size)
                % (8*size) for z in cutoffs]

    for adaptive in (True, False):
        guaranteed = certified = total = 0
        matches = [0]*len(cutoffs)
        wins = [0]*len(cutoffs)
        before = process_time()
        odd_lcm.cache_clear()
        for trial in range(1024):
            groups, origin, stride = draw(rng, q, 21, 35, size, rows, widths, adaptive)
            products = []
            hits = []
            labels = []
            for starts, width in zip(groups, widths, strict=True):
                candidates = [a+j*stride for a in starts for j in range(width)]
                assert max(candidates) <= 5_000_000
                values = [jump(n) for n in candidates]
                assert values == [powers.get(n, 1) for n in candidates]
                products.append(prod(values) % (8*size))
                hits.append([i for i, value in enumerate(values) if value != 1])
                labels.append(candidates)
            assert len(set(labels[0]+labels[1])) == rows*sum(widths)
            choice = decode(products, origin, stride, size, widths, rows, adaptive)
            second = len(hits[0]) % 2 == 0 if adaptive else not hits[0]
            target = int(second)
            if len(hits[target]) == 1:
                i = hits[target][0]
                if labels[target][i] == powers[labels[target][i]]:
                    assert choice == (target, i)
                    guaranteed += 1
            if choice is not None:
                g, i = choice
                n = labels[g][i]
                proven = linked(n, q, 2)
                assert proven == (bool(fmpz(n).is_prime()) and pow(2, (n-1)//q, n) != 1)
                certified += proven
                total += 1
            if adaptive:
                for k in range(len(cutoffs)):
                    guess = [prod(partial(n)[k] for n in group) % (8*size) for group in labels]
                    guessed = decode(guess, origin, stride, size, widths, rows, adaptive)
                    matches[k] += guessed == choice and choice is not None
                    if guessed is not None:
                        g, i = guessed
                        wins[k] += linked(labels[g][i], q, 2)
        print("Adaptive, singleton primes, nominations, certificates, replay CPU ms",
              adaptive, guaranteed, total, certified, 1000*(process_time()-before))
        if adaptive:
            print("Cutoffs, matching nominations, certificates", cutoffs, matches, wins)


def all_slots():
    """Full address count on shorter labels. This substitutes direct prime decisions."""
    q, wheel = 1_048_573, 35
    assert fmpz(q).is_prime()
    groups, origin, stride = draw(Random(2310), q, 54, wheel, R, ROWS, WIDTHS, True)
    # Every label is 5 mod 8, so only odd exponent prime powers are possible.
    maximum = 3 << 54
    aliases = {}
    for p in small_primes(400_000):
        if p % 8 != 5:
            continue
        power = p**3
        while power < maximum:
            aliases[power] = p
            power *= p*p
    assert 400_000**3 > maximum
    products = []
    inverse = pow(stride//8, -1, 2*R)
    before = process_time()
    for g, (starts, width) in enumerate(zip(groups, WIDTHS, strict=True)):
        value = 1
        count = extras = 0
        for i, start in enumerate(starts):
            assert start+(width-1)*stride < maximum
            assert (start-origin)//8*inverse % (2*R) == g*R+i*width
            for n in range(start, start+stride*width, stride):
                if fmpz(n).is_prime():
                    value = value*n % MODULUS
                    count += 1
                elif n in aliases:
                    value = value*aliases[n] % MODULUS
                    extras += 1
        products.append(value)
        assert value % 8 == (5 if (count+extras) % 2 else 1)
        print("Positions, primes, proper powers, product", width*ROWS, count, extras, hex(value))
    elapsed = process_time()-before
    # Check the complete encoding using vector arithmetic separately.
    for g, (starts, width) in enumerate(zip(groups, WIDTHS, strict=True)):
        labels = np.array(starts, dtype=np.uint64)[:, None]+stride*np.arange(width, dtype=np.uint64)
        codes = ((labels % MODULUS)//8-origin//8)*inverse % R
        assert np.array_equal(codes.ravel(), np.arange(width*ROWS, dtype=np.uint64))
        raw = int(np.prod(labels, dtype=np.uint64)) % MODULUS
        if g == 0:
            assert raw == 1
        print("Uncorrected product", g, hex(raw))
    choice = decode(products, origin, stride, R, WIDTHS, ROWS, True)
    assert products == [0x8c581d, 0x711fd5] and choice == (0, 2_264_936)
    g, i = choice
    row, column = divmod(i, WIDTHS[g])
    n = groups[g][row]+stride*column
    proof = linked(n, q, 2)
    assert not proof and not is_prime(n) and not fmpz(n).is_prime()
    print("Nomination, label, certificate", choice, n, proof)

    def direct():
        for j in range(WIDTHS[0]):
            n = groups[0][0]+stride*j
            if linked(n, q, 2):
                return j+1, n
        raise AssertionError("No prime on first row")

    (attempts, prime), direct_ms = timed(direct, 21)
    assert fmpz(prime).is_prime()
    print("Direct product construction seconds, direct attempts, prime, ms",
          elapsed, attempts, prime, direct_ms)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    bounds()
    small(prefix_checks())
    all_slots()
