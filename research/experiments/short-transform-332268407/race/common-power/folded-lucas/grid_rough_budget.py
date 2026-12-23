"""A 14-check screen on affine walks and two independent density evaluations."""

from math import comb, factorial, gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz
import gmpy2 as gmp

from grid_circle_certified import N, verify
from grid_parallel_sqjointaux import crt
from grid_rough_class import errors, evaluate, table
from grid_rough_line import locations, strikes
from grid_strip_holdout import small_primes
from proth_diffusion_auxtrace import floor_sum


POSITIONS = 1 << 28
CAP = 14
TWO = arb(2)
CROSSING = 9_009_473


def success(groups, good, bad):
    """Independent emitters. Stop after CAP nonempty outputs or the first good one."""
    emitted = good + bad
    assert 0 < emitted < 1
    fail = bad / emitted
    loss = sum(comb(groups, j) * emitted**j * (1-emitted)**(groups-j)
               * (fail**j - fail**CAP) for j in range(CAP))
    return 1 - fail**CAP - loss


def lower_bound(groups, prime_min, composite_max, total_max):
    length = POSITIONS // groups
    assert length * groups == POSITIONS and POSITIONS * total_max < 49
    retention = 1 if length == 1 else 1 - length * total_max / 2
    # The first survivor is taken in walk order. All later ones are ignored.
    good = length * prime_min * retention
    bad = length * composite_max
    return success(groups, good, bad) - TWO**-40 - TWO**-60


def bounds():
    errors()
    assert 36 * 4**35 * TWO**-390 < TWO**-300
    assert arb(74) / factorial(36) < TWO**-131
    gap = sum(arb(49)**(179+j) / ((179+j)*factorial(j)*factorial(178)) for j in range(CAP))
    assert gap < TWO**-40
    print("Loss for 192-wise independent walks", gap.str(14))
    pieces = table(1, 74)

    def ratio(bits, offset):
        v = arb(N + offset) / bits - 1
        assert 35 < v < 36 and v.log() < 4
        j = int((2 * v).floor().unique_fmpz())
        value = evaluate(pieces[j], v - arb(j) / 2)
        linear = (-arb.const_euler()).exp() * (v+1)
        assert abs(value-linear) < TWO**-115
        return value

    low = 2 * (1-TWO**-47) / ((N+1)*TWO.log())
    high = 2 * (1+TWO**-47) / (N*TWO.log())
    for bits in (CROSSING-1, CROSSING):
        lo = ratio(bits, 0) - TWO**-44
        hi = ratio(bits, 1) + TWO**-44
        left = 1 - (1-1/hi)**CAP - TWO**-60
        right = 1 - (1-1/lo)**CAP + TWO**-60
        assert (right < arb("0.5") if bits < CROSSING else left > arb("0.5"))
        print("Screen bits, IID lower and upper", bits, left.str(16), right.str(16))

    for length, bits in ((1, CROSSING), (256, 9_010_000),
                         (4096, 9_013_000), (65536, 9_064_000)):
        hi = ratio(bits, 1) + TWO**-44
        result = lower_bound(POSITIONS // length, low, high * (hi - 1), high * hi)
        assert result > arb("0.5")
        print("Length, bits, finite-walk lower", length, bits, result.str(16))

    for recall in (arb(1), arb("0.9"), arb("0.5")):
        extra = recall * arb("1.70e-7")
        answer = lower_bound(4096, low*recall, extra, high*recall+extra)
        assert answer > arb("0.50024")
        print("Recall, false positives per raw label, lower", recall.str(4),
              extra.str(8), answer.str(15))

    limit = high / ((TWO.log()/CAP).exp()-1)
    assert limit < arb("1.711282e-7")
    print("IID composite allowance at full recall, seconds per raw position",
          limit.str(14), 365*86400/POSITIONS)


def selection_limit():
    """Brun–Titchmarsh with only the random large start quotient still hidden."""
    primes = list(small_primes(65536))[1:]
    width = prod(primes).bit_length()
    ratio = 2*arb(prod(primes))/prod(p-1 for p in primes)
    assert width == 94026 and ratio < arb("19.757671")
    for cutoff, bits, density, ceiling in (
            (65536, width, ratio, "0.000361"),
            (150_000_000, 216_442_000, arb("33.53087395218"), "0.028208")):
        free = 221_243_944 - 97 - bits
        maximum = 2*density*(1+TWO**-492)/(free*TWO.log())
        assert CAP*100*maximum < arb(ceiling)
        print("Known primes through, free bits, 14 and 731 upper percentages",
              cutoff, free, (CAP*100*maximum).str(13), (73100*maximum).str(13))


def experiment():
    """First survivor per walk with matched positions and proof decisions."""
    q = (1 << 89) - 1
    step = 2*q
    x = 1 << 256
    origin = 1 + step*(x//step + 1)
    size = 1 << (((2*x-origin)//step + 1).bit_length() - 1)
    assert origin + step*(size-1) < 2*x < q**3
    wheel = prod(small_primes(251))
    offset, multiplier = origin % wheel, step % wheel
    wrap = step * size % wheel
    length = 16
    rng = Random(20261219)
    trials = [[(rng.randrange(size), rng.randrange(1, size, 2)) for _ in range(32)]
              for _ in range(128)]

    def direct(start, slope):
        k = start
        for i in range(length):
            if gcd(origin + step*k, wheel) == 1:
                return k, i+1
            k = (k+slope) % size
        return None, length

    def shared(start, slope):
        residue = (offset + multiplier*start) % wheel
        delta = multiplier*slope % wheel
        k = start
        for i in range(length):
            if gcd(residue, wheel) == 1:
                return k, i+1
            k += slope
            residue += delta
            if k >= size:
                k -= size
                residue -= wrap
        return None, length

    def search(method):
        outputs = []
        for walks in trials:
            checked = raw = 0
            prime = None
            for start, slope in walks:
                position, cost = method(start, slope)
                raw += cost
                if position is None:
                    continue
                checked += 1
                n = origin + step*position
                if verify(n, (q,), 2):
                    prime = n
                    break
                if checked == CAP:
                    break
            outputs.append((prime, checked, raw))
        return outputs

    for walks in trials:
        for a, b in walks:
            assert direct(a, b) == shared(a, b)
    times = {direct: [], shared: []}
    reference = None
    for iteration in range(4):
        for method in ((direct, shared) if iteration % 2 == 0 else (shared, direct)):
            then = process_time()
            actual = search(method)
            times[method].append(process_time()-then)
            if reference is None:
                reference = actual
            assert reference == actual
    for walks, (winner, checked, raw) in zip(trials, reference, strict=True):
        used = walked = 0
        found = None
        for a, b in walks:
            k, count = direct(a, b)
            walked += count
            if k is None:
                continue
            used += 1
            n = origin + step*k
            if fmpz(n).is_prime():
                found = n
                break
            if used == CAP:
                break
        assert (found, used, walked) == (winner, checked, raw)
    print("Campaigns, wins, tests, raw labels", len(reference),
          sum(w is not None for w, _, _ in reference),
          sum(c for _, c, _ in reference), sum(r for _, _, r in reference))
    print("CPU seconds including proof, direct and shared", median(times[direct]), median(times[shared]))


def deferred_screen(primes, length, rng):
    """Sample normalized strikes before choosing the full start and slope."""
    scale = 1 << 96
    a, b = rng.randrange(scale), rng.randrange(scale)
    if floor_sum(length, scale, b+1, a+1) != floor_sum(length, scale, b, a):
        raise ArithmeticError("Uncertain wrap, abort this campaign")
    keep = bytearray([1])*length
    columns = []
    for p in primes:
        c, d = rng.randrange(p), rng.randrange(p)
        columns.append((p, c, d))
        for i in locations(length, p*scale, b-d*scale, a-c*scale, scale):
            keep[i] = 0
    return a, b, columns, keep


def lift_position(state, bits, d, wheel, a, b, columns, index):
    """Combine the free quotients before multiplying by the odd wheel."""
    step = 2*(gmp.powmod(2, bits, wheel)-1)
    first = gmp.powmod(2, N, wheel) + 1 + step - gmp.powmod(2, N-2*bits, wheel)
    target = -first*gmp.invert(step, wheel) % wheel
    modulus = gmp.powmod(2, d, wheel)
    unit = gmp.powmod(2, d-96, wheel)
    c = crt([(gmp.mpz(p), x) for p, x, _ in columns])
    e = crt([(gmp.mpz(p), y) for p, _, y in columns])
    x = (target + modulus*c - a*unit) % wheel
    y = (modulus*e - b*unit - 1)*gmp.invert(2, wheel) % wheel
    # Complete periods approximate the two uniform low parts to less than 2^-95.
    width = wheel.bit_length() + 96
    blocks = (gmp.mpz(1) << width) // wheel
    assert d - 96 > width and blocks >= 1 << 96

    def quotient(count):
        return (gmp.mpz_random(state, blocks) << count) + gmp.mpz_urandomb(state, count)

    u = quotient(d-96-width)
    v = quotient(d-97-width)
    high = gmp.mpz((a+index*b) % (1 << 96)) << (d-96)
    position = high + x + index*(1+2*y) + wheel*(u+2*index*v)
    assert position >= 0 and position.bit_length() <= d
    return position, (x, y, u, v)


def one_screened_position(state, bits, d, wheel):
    """Direct conditional draw on the complete periods of the same wheel."""
    m = 2*(gmp.powmod(2, bits, wheel)-1)
    start = gmp.powmod(2, N, wheel) + 1 + m - gmp.powmod(2, N-2*bits, wheel)
    residue = gmp.mpz_random(state, wheel)
    while gmp.gcd(start + m*residue, wheel) != 1:
        residue = gmp.mpz_random(state, wheel)
    width = wheel.bit_length()+96
    blocks = (gmp.mpz(1) << width)//wheel
    low_bits = d-width
    high = gmp.mpz_random(state, blocks) << low_bits
    return residue + wheel*(high + gmp.mpz_urandomb(state, low_bits))


def full_width():
    """Reconstruct and compare both methods on the same synthetic 100M-digit inputs."""
    bits = 110_948_863
    d = N - bits - 1
    length = 65536
    assert 0 < N-2*bits < bits and d > 96
    primes = list(small_primes(65536))[1:]
    wheel = gmp.primorial(65536)
    state = gmp.random_state(20261219)
    mask = (gmp.mpz(1) << d) - 1
    # Synthetic step m=2*(2^bits-1). First label is offset + m.
    offset = (gmp.mpz(1) << N) + 1 - (gmp.mpz(1) << (N-2*bits))

    def make_label(position):
        k = position + 1
        return offset + (k << (bits+1)) - 2*k

    then = process_time()
    top_a, top_b, columns, keep = deferred_screen(primes, length, Random(20261219))
    first_live = keep.index(1)
    staged = process_time()-then
    position, (x, y, u, v) = lift_position(state, bits, d, wheel//2, top_a, top_b,
                                           columns, first_live)
    label = make_label(position)
    elapsed = process_time()-then
    print("Deferred first, survivors, CPU seconds through mask and through label",
          first_live, sum(keep), staged, elapsed)
    a = (gmp.mpz(top_a) << (d-96)) + x + (wheel//2)*u
    b = (gmp.mpz(top_b) << (d-96)) + 1 + 2*y + wheel*v
    assert position == (a + first_live*b) & mask
    assert b % 2 == 1 and a >> (d-96) == top_a and b >> (d-96) == top_b

    # Reuse the same reductions for both direct comparisons.
    then = process_time()
    residue_a, residue_b = a % wheel, b % wheel
    reduced = process_time()-then
    m = 2*(gmp.powmod(2, bits, wheel)-1)
    start = gmp.powmod(2, N, wheel) + 1 + m - gmp.powmod(2, N-2*bits, wheel)
    modulus = gmp.powmod(2, d, wheel)
    for i in range(length):
        wraps = (top_a + i*top_b) >> 96
        index = residue_a + i*residue_b - wraps*modulus
        if gmp.gcd(start + m*index, wheel) == 1:
            break
    direct_label = make_label((a+i*b) & mask)
    stopped = process_time()-then
    assert i == first_live and direct_label == label
    print("Full-seed reductions and CPU seconds through first GCD survivor", reduced, stopped)

    then = process_time()
    restored = bytearray([1])*length
    for p in primes:
        step = 2*(pow(2, bits, p)-1) % p
        first = (pow(2, N, p)+1+step-pow(2, N-2*bits, p)) % p
        target = -first*pow(step, -1, p) % p
        for i in strikes(length, (top_a, top_b, 1 << 96), p, pow(2, d, p),
                         int(residue_a % p), int(residue_b % p), target):
            restored[i] = 0
    full_mask = reduced + process_time()-then
    assert restored == keep
    print("Full-seed CPU seconds through complete mask", full_mask)

    # Verify every supplied coefficient and sample actual full-width labels.
    for p, c, e in columns:
        assert (start + m*(residue_a-c*modulus)) % p == 0
        assert (residue_b-e*modulus) % p == 0
    assert gmp.gcd(label, wheel) == 1 and label.bit_length() == N+1
    for i in (0, length-1):
        candidate = make_label((a+i*b) & mask)
        assert bool(keep[i]) == (gmp.gcd(candidate, wheel) == 1)
    del a, b, position, u, v, candidate, direct_label, label
    then = process_time()
    candidate = make_label(one_screened_position(state, bits, d, wheel//2))
    print("One direct screened draw through label, CPU seconds", process_time()-then)
    assert gmp.gcd(candidate, wheel) == 1 and candidate.bit_length() == N+1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    bounds()
    selection_limit()
    experiment()
    full_width()
