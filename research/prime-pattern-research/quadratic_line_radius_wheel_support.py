"""Surviving power-basis coordinates after all wheel terms and all tags."""

from collections import Counter
from functools import reduce
from itertools import product
from math import factorial, gcd, isqrt
from operator import xor

from flint import arb, ctx, fmpz

from quadratic_line_middle import divisors
from quadratic_line_radius import X_BITS
from quadratic_line_radius_boxes import in_box
from quadratic_line_radius_code import Decoder, LOW
from quadratic_line_radius_orientation import selected
from quadratic_line_radius_ternary import first_power
from quadratic_line_radius_wheel_isolate import roots
from quadratic_line_radius_wheel_trace import toy_conductor
from smooth import row_rank
from structure import primes_through
from theta_check import shift_power


def target_bounds():
    with ctx.workprec(128):
        two, three = arb(2), arb(3)
        log2_three = three.log()/two.log()
        a, b, pbits = X_BITS, 136_000_000, 25_500
        labels = 8192
        auxiliary = 3*(labels-1)
        # Excluding all primes through 2^20 and every divisor of ALu costs
        # fewer than 2^28 choices even by a raw bit-length count.
        assert a+(a+1)//2+2**20+auxiliary+2 < 2**28
        assert 2*16383**2 < 2**29
        assert (2**63)**2-2**29 > 2**125
        assert (2**64-1)**2+2**29 < 2**128
        assert 2**63//2**29 == 2**34
        mass = 40+arb(2**28)*(120/two**40+40/(two**40-1))
        assert mass < 41
        assert 2*41+2*128*2**28//2**34 == 86 < 125
        # A large supply of 11 mod 24 primes for 24,573+889 signature bits.
        log_low = pbits*two.log()
        log_high = log_low+two.log()
        relative = (1/arb(8)-(2/log_high+1/log_low)/160)/log_high
        assert relative > two**-18 and pbits-18 > auxiliary+889+1
        assert 8+4*(a-b) < b and 2+2*(a-b) < b
        assert 2**20 > 4*labels*2
        assert 3*labels < 2**15
        exponent = (16_000_000+1)*log2_three
        assert exponent < 25_359_402
        room = a-pbits-22-(b+3)-12_645-128*auxiliary-25_359_402
        assert room == 1_553_501
        assert 1+28*two.log() < 21
        assert 21**256*2**500 < factorial(256)
        assert 256*29 < 7500 < room-100
        assert room-32 > 1_553_000
        assert 8*320*10**9*365.25*86400 < 2**67
        print("Auxiliaries, sign bits, interval exponent, log₂ ternary modulus",
              auxiliary, auxiliary+889, room, exponent.str(15))


def tag_test(initial):
    decoder = Decoder(8192)
    field = decoder.field
    twist = field.generator(3)
    indices = [i for i in range(8192) if ((2*i+1) % 3 != 0) == initial]
    centers = [decoder.tags[i] for i in indices]
    total = reduce(xor, centers if initial else decoder.tags)
    assert len(centers) == (5461 if initial else 2731) and total not in centers
    for i, tag in zip(indices, centers):
        exponent = 65535*((2*i+1)**2 % 65537)
        assert tag == shift_power(32, LOW, exponent)
    for shifted in (0, total):
        for root in (twist, twist ^ 1):
            vectors = [field.mul(root, tag ^ shifted) for tag in centers]
            assert row_rank(vectors) == 32
            first = next(j for j in range(32, len(vectors)+1) if row_rank(vectors[:j]) == 32)
            columns = [sum(((value >> j) & 1) << i for i, value in enumerate(vectors[:first]))
                       for j in range(32)]
            assert row_rank(columns) == 32
            print("Tag shift, phase, rank-32 prefix", hex(shifted), hex(root), first)


def small_supply():
    stats = Counter()
    for t, s in product((3, 9, 15), range(1, 20, 2)):
        if s == t:
            continue
        delta = 2*(s*s-t*t)
        banned = set(primes_through(127))
        needed = len(banned)+3
        z = 1+abs(delta)
        while z < 50000:
            value = z*z-delta
            assert gcd(value, 2*delta) == 1
            for prime, _ in fmpz(value).factor():
                q = int(prime)
                if q not in banned:
                    assert (z*z-delta) % q == 0 and z % q
                    for power in (q, q*q):
                        lift = z-(z*z-delta)*pow(2*z, -1, power)
                        assert (lift*lift-delta) % power == 0
                    banned.add(q)
                    stats["fresh primes"] += 1
                    break
            else:
                stats["entirely forbidden"] += 1
            if len(banned) == needed:
                break
            z += abs(delta)
        assert z < 50000
        stats["differences"] += 1
        stats["negative"] += delta < 0
        stats["squares"] += delta > 0 and isqrt(delta)**2 == delta
    print("Quadratic values", dict(stats))
    assert stats["squares"] and stats["entirely forbidden"]


def combine(progressions):
    value, step = 0, 1
    for root, modulus in progressions:
        value += step*((root-value)*pow(step, -1, modulus) % modulus)
        step *= modulus
    assert all((value-root) % modulus == 0 for root, modulus in progressions)
    return value, step


def toy_primes(wheel, delta):
    auxiliary = [q for q in primes_through(127)
                 if q > 3 and wheel % q and fmpz(delta).jacobi(q) == 1][:3]
    seen = {}
    for p in primes_through(4096):
        if p <= 128 or p % 24 != 11:
            continue
        key = tuple(int(fmpz(p).jacobi(q)) for q in [wheel, *auxiliary])
        if key in seen:
            return seen[key]*p, auxiliary
        seen[key] = p
    raise AssertionError(wheel)


def local_root(p, constant, modulus):
    return next(i for i in range(1, modulus) if (p*i*i-constant) % modulus == 0)


def projected_product(value, a, wheel, stats):
    """Check each selected ordered pair in the full boxes."""
    full = reduced = raw = 0
    for d in divisors(value):
        e = value//d
        if d % 8 != e % 8 or d % 8 not in (1, 7) or not in_box(d, e, a):
            continue
        if not selected(d):
            continue
        left = fmpz(d).jacobi(wheel)
        right = fmpz(e).jacobi(wheel)
        assert left*right == fmpz(value).jacobi(wheel) != 0
        bit = left == right
        full ^= bit
        reduced ^= bit and e != 1
        raw ^= 1
        stats["selected pairs"] += 1
    return full, reduced, raw


def toy_coordinate(decoder, labels, v, a, h, wheel, center_index, stats):
    field = decoder.field
    omega = field.generator(3)
    outputs = [0, 0, 0]
    no_units = 0
    for index, n in enumerate(labels):
        tag = decoder.tags[index]
        phase = field.mul(tag, omega)
        tagged = (tag, phase, tag ^ phase)
        center = n+v
        assert 1 < center < 2**(2*a)
        # Generate the lifts from the integer interval, independently of the mask.
        start = -((center-1)//(8*h))
        stop = (2**(2*a+1)-1-center)//(8*h)
        for k in range(start, stop+1):
            value = center+8*h*k
            bits = projected_product(value, a, wheel, stats)
            assert bits[0] == (k == 0 and index == center_index)
            assert bits[1] == (k == 0 and index != center_index)
            multiplier = tagged[((value-n)//h) % 3]
            no_units ^= multiplier*bits[1]
            if value % 3 == 0:
                continue
            for channel, bit in enumerate(bits):
                outputs[channel] ^= multiplier*bit
            stats["nonzero aliases"] += k != 0
    assert outputs[0] == field.mul(omega ^ 1, decoder.tags[center_index])
    assert outputs[1] == (field.mul(omega ^ 1, decoder.tags[0]) if center_index else 0)
    stats["lost unit test"] += no_units != outputs[1]
    stats["raw misses"] += outputs[2] != outputs[0]
    stats["terminal changes"] += outputs[1] != outputs[0]
    stats["coordinates"] += 1


def toy_support(initial):
    decoder = Decoder(2)
    b = 256
    stats = Counter()
    for a in range(55, 66, 2):
        x = 2**a
        h = first_power(x*x)//9
        wheel = toy_conductor(a, 8*h)
        if not wheel:
            continue
        stats["heights"] += 1
        assert wheel <= 127 and fmpz(wheel).is_prime()
        center_index = 0 if initial else 1
        delta = 16 if initial else -16
        p, auxiliary = toy_primes(wheel, delta)
        labels = [(x-1)**2-x*(wheel*t)**2 for t in (1, 3)]
        center = labels[center_index]
        low = isqrt((center-x*x//256)//p)+1
        high = isqrt((center-1)//p)
        fixed = [(roots(p, b)[0], 8*b), (local_root(p, center, wheel), wheel)]
        fixed.extend((local_root(p, delta*(x//2)*wheel**2, q), q) for q in auxiliary)
        for r in ((0,) if initial else range(1, 5)):
            power = 3**(r+1)
            displacement = -1 if initial else 3**r
            residue = local_root(p, center+displacement, power)
            base, step = combine([*fixed, (residue, power)])
            first = low+(base-low) % step
            seen = set()
            for f in range(first, min(first+64*step, high+1), step):
                v = p*f*f-center
                assert -h < -x*x//256 < v < 0 and v % (8*wheel) == 0
                assert v % power == displacement % power
                inactive = labels[1-center_index]+v
                if gcd(p, f) != 1 or any(inactive % (q*q) == 0 for q in auxiliary):
                    stats["extra lifts discarded"] += 1
                    continue
                assert all(inactive % q == 0 for q in auxiliary)
                if any(d % b in (1, b-1) for n in labels for d in divisors(n+v)[1:-1]):
                    stats["dyadic exceptions"] += 1
                    continue
                index = v//3**r % (h//3**r)
                assert index % 3 and index not in seen
                seen.add(index)
                toy_coordinate(decoder, labels, v, a, h, wheel, center_index, stats)
                if len(seen) == 4:
                    break
            assert seen, (a, r, wheel, p, step)
            stats["classes"] += 1
    print("Isolated tagged coordinates", dict(stats))
    assert stats["heights"] and stats["nonzero aliases"]
    if initial:
        assert stats["lost unit test"] == stats["coordinates"]
    else:
        assert stats["raw misses"] and not stats["lost unit test"]


if __name__ == "__main__":
    ctx.threads = 1
    target_bounds()
    small_supply()
    for initial in (False, True):
        tag_test(initial)
        toy_support(initial)
