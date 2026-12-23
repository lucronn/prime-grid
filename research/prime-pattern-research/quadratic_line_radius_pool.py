"""Two affine arrays, signed tags, geometric combination and recovery."""

from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from itertools import product
from math import comb, gcd
from operator import xor
from time import process_time

from quadratic_line_radius import ALLOWANCE, H, K_BITS, LOW, W
from quadratic_line_radius_code import Decoder
from quadratic_line_radius_moments import PAIR, TRIPLE, response_prices
from quadratic_line_radius_short_word import signed
from structure import primes_through
from theta_check import shift_power


TINY = Q(1, 2**100)


def interval(bits, length):
    small = primes_through(length-1)
    for c in range(1, 256):
        if all((pow(2, bits, p)-c) % p for p in small):
            assert bits-c.bit_length() > 110
            return c
    raise ValueError("No suitable interval in the prescribed range")


def prices(n, size, period, calls):
    bits = K_BITS-H-2*(n-1).bit_length()-10
    c = interval(bits, size)
    p = n*LOW-comb(n, 2)*PAIR-TINY
    gamma = comb(n, 3)*TRIPLE*(1+TINY) if calls == 8 else Q()
    slot_loss = n*ALLOWANCE*(1+TINY)/W
    clean, safe, fail, pair_only = [Q()], [Q()], [Q()], [Q()]
    for m in range(1, size+1):
        exists = m*p-comb(m, 2)*p**2
        clean.append(exists*(1-Q(m-1, period)))
        safe.append(clean[m]-m*(m-1)*p*gamma)
        fail.append(m*gamma)
        assert 0 < safe[m] <= clean[m] < 1-fail[m]
        if gamma:
            assert period == 65537 and m <= 128
            limit = Q(".004")
            assert p < limit
            assert 1-(m-1)*((1+Q(1, period))*limit+gamma) > 0
            pair_only.append(m*p-comb(m, 2)*(1+Q(1, period))*p**2-m*(m-1)*p*gamma)
            high = (1-Q(m-1, period))*(m*limit-comb(m, 2)*limit**2)-m*(m-1)*limit*gamma
            assert high > pair_only[m] >= safe[m]

    def bound(left, right, method):
        loss = slot_loss*(left+right)+TINY
        if method != "all":
            curve = safe if method == "priority" else pair_only
            return curve[left]+(1-curve[left]-fail[left])*curve[right]-loss
        return clean[left]+(1-clean[left])*clean[right]-fail[left]-fail[right]-loss

    print("Width, seed bits, c, p, triple cap", n, bits, c, float(p), float(gamma))
    for method in (["all", "priority", "pair"] if gamma else ["all"]):
        full = bound(size, size-1, method)
        threshold = Q(".51") if calls == 19 else Q(".50")
        assert full > threshold
        fixed = next(b for b in range(1, size) if bound(size, b, method) >= Q(1, 2))
        # Positive first differences make the best value increase with total length.
        curve = {"all": clean, "priority": safe, "pair": pair_only}[method]
        largest = max(curve)
        for m in range(1, size+1):
            step = curve[m]-curve[m-1]
            assert size*step < 1 and step*(1-largest)-gamma > slot_loss

        def best(total):
            return max((bound(i, total-i, method), i, total-i)
                       for i in range(max(1, total-size+1), min(size, total-1)+1))

        lo, hi = 2, 2*size-1
        while hi-lo > 1:
            mid = (lo+hi)//2
            if best(mid)[0] >= Q(1, 2):
                hi = mid
            else:
                lo = mid
        before, left, right = best(lo)
        after, a, b = best(hi)
        assert before < Q(1, 2) <= after
        print("Method, full, fixed and sides", method, float(full), fixed,
              float(bound(size, fixed-1, method)), float(bound(size, fixed, method)))
        print("Previous and passing arrays", left, right, float(before), a, b, float(after))
        for total in (2*size-1, hi):
            print("Slots, budget per answer and per full-width constituent",
                  n*total, response_prices(n*total, calls), response_prices(n*total, 2*size-1))
    if n == 65_536:
        assert c == 5
    else:
        assert c == 3
        assert shift_power(16, 0x100B, 65535) == 1
        assert all(shift_power(16, 0x100B, 65535//p) != 1 for p in (3, 5, 17, 257))


def affine_checks():
    # All ordered pairs of seed positions in length four.
    stats = Counter()
    for modulus in (5, 7, 25, 35, 8, 16):
        for v in range(4):
            for w in range(v+1, 4):
                joint = Counter(((a+v*b) % modulus, (a+w*b) % modulus)
                                for a in range(modulus) for b in range(modulus))
                g = gcd(w-v, modulus)
                assert set(joint.values()) == {g} and len(joint)*g == modulus**2
                stats["joint laws"] += 1
                stats["failed on dyadic"] += g != 1
    print("Affine checks", dict(stats))


def partition(start, step, modulus, length):
    """Find the best single step and split only where the seed wraps."""
    seeds = [(start+step*i) % modulus for i in range(length)]
    best = length
    stride = 1
    delta = step
    for q in range(1, length):
        if q >= best:
            break
        residue = q*step % modulus
        for diff in {residue, residue-modulus}:
            cuts = q+sum(seeds[i+q]-seeds[i] != diff for i in range(length-q))
            if cuts < best:
                best, stride, delta = cuts, q, diff
    runs = []
    for v in range(length):
        if v >= stride and seeds[v]-seeds[v-stride] == delta:
            continue
        count = 1
        while v+count*stride < length and seeds[v+count*stride] == seeds[v]+count*delta:
            count += 1
        runs.append((v, seeds[v], count))
    assert best == len(runs)
    pairs = [(v+i*stride, seed+i*delta) for v, seed, count in runs for i in range(count)]
    assert sorted(pairs) == list(enumerate(seeds))
    return best, stride, delta, runs


def run_checks():
    stats = Counter()
    for modulus in (7, 12, 17, 25):
        for start, step in product(range(modulus), repeat=2):
            for length, bound in ((128, 15), (256, 22)):
                count, *_ = partition(start, step, modulus, length)
                assert count <= bound
                stats[length] += 1
                stats["max", length] = max(stats["max", length], count)
    assert partition(0, 2, 17, 128)[0] == 15
    print("Affine runs", dict(stats))


def descend(values, known):
    """One left-child answer per level. The unknown case has an empty last leaf."""
    assert known or values[-1] == 0
    left, right = 0, len(values)
    word = reduce(xor, values) if known else None
    while right-left > 1:
        mid = (left+right)//2
        child = reduce(xor, values[left:mid])
        if child:
            right = mid
            word = child
        else:
            left = mid
    if word:
        assert word == values[left]
        return left, word
    return None


def small_field():
    stats = Counter()
    for values in product(range(4), repeat=7):
        padded = values+(0,)
        found = descend(padded, False)
        if reduce(xor, values):
            assert found and descend(padded, True)
            stats["nonzero"] += 1
        else:
            stats["zero recovered"] += bool(found)
        stats["padded"] += 1
    # Primitive element x in GF(8) with x^3=x+1.
    for length in range(1, 5):
        for values in product(range(8), repeat=length):
            if not any(values):
                continue
            zeros = 0
            for exponent in range(7):
                word = 0
                for i, v in enumerate(values):
                    if v:
                        log = (1, 2, 4, 3, 6, 7, 5).index(v)
                        word ^= (1, 2, 4, 3, 6, 7, 5)[(log+exponent*i) % 7]
                zeros += word == 0
            assert zeros <= length-1
            stats["polynomials"] += 1
            stats["roots"] += zeros
    print("Padded descent and geometric roots", dict(stats))


def signed_circle():
    now = process_time()
    n = 65_536
    decoder = Decoder(n, signed=True)
    field = decoder.field
    prepared = process_time()
    assert (2*32767+1)**2 % 65537 == (2*32769+1)**2 % 65537
    for i in (0, 1, 32767, 32768, 32769, n-1):
        assert decoder.tags[i] == field.power(field.alpha, signed(n)[i])
        assert decoder.decode(decoder.tags[i]) == (i,)
    assert decoder.decode(0) == ()
    assert decoder.tags[32767] != decoder.tags[32769]
    for i in range(128):
        expected = i, n-1-i
        assert decoder.decode(decoder.encode(expected)) == expected
    elapsed = process_time()
    print("Circle setup and 128 pairs plus singletons", prepared-now, elapsed-prepared)
    for length in (127, 128):
        power = field.power(field.alpha, 257)
        factors = [field.power(power, j) for j in range(length)]
        for start, step in ((0, 2), (4, 0), (13, 7)):
            modulus = 17
            _, q, delta, runs = partition(start, step, modulus, length)
            # Synthetic supports. Two marked indices per seed and a nontrivial phase.
            words = [decoder.encode((j, n-1-j)) for j in range(modulus)]
            values = [field.mul(factors[v], words[(start+v*step) % modulus])
                      for v in range(length)]
            packed = 0
            ratio = field.power(power, q)
            for v, seed, count in runs:
                weight = factors[v]
                for t in range(count):
                    packed ^= field.mul(weight, words[seed+t*delta])
                    weight = field.mul(weight, ratio)
            assert packed == reduce(xor, values)
            if length == 127:
                values.append(0)
            assert packed
            v, word = descend(values, length == 128)
            unscaled = field.mul(word, field.inverse(factors[v]))
            j = (start+v*step) % modulus
            assert decoder.decode(unscaled) == (j, n-1-j)
    print("Six direct and progression sums with complete recovery passed")


if __name__ == "__main__":
    prices(16_384, 256, 65_535, 19)
    prices(65_536, 128, 65_537, 8)
    affine_checks()
    small_field()
    signed_circle()
    run_checks()
