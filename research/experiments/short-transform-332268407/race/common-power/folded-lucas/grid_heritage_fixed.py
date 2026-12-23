"""Fixed-seed tests for observing the prime product via operand precision."""

from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import gcd as big_gcd
from gmpy2 import powmod, remove

from grid_heritage_mark import COUNT_MOD, D, P, combined, layout, multiplier
from grid_heritage_variants import LOWER, signed_weights

Q = 16_777_259
H = 48_158
BITS = 23
PREFIX = 4096


def faces(w, t0, arms):
    """Top product bits and common modulus size on all 46 faces."""
    ctx.prec = PREFIX+192
    base = w*t0*t0
    assert base*prod(a for a, _ in arms)**2 >= 1 << LOWER
    assert base*prod(b for _, b in arms)**2 < 1 << (2*H)
    # Every product H of distinct labels has fewer than 2^52 binary digits.
    assert (1 << BITS)*2*H*D < (1 << 52)-1
    log_two = arb(2).log()
    base_bits = D*arb(base).log()/log_two
    logs = []
    gaps = []
    for a, b in arms:
        assert 0 < a < b and (b-a) % (2*COUNT_MOD*Q**2) == 0
        logs.append([2*D*arb(u).log()/log_two for u in (a, b)])
        gaps.append((arb(b)**(2*D)-arb(a)**(2*D)).log()/log_two)
    checked = 0
    for j, row in enumerate(logs):
        for value in row:
            modulus_bits = base_bits + value + sum(gaps)-gaps[j]
            assert modulus_bits > 332_199_686
            # Both parities contain half of the 2^22 members. Each other
            # coordinate occurs equally many times in either parity.
            other = sum(sum(pair) for i, pair in enumerate(logs) if i != j)
            leading_bits = (base_bits + value + other/2)*(1 << 21)
            shift = int(leading_bits.floor().unique_fmpz()) - PREFIX + 1
            mantissa = ((leading_bits-shift)*log_two).exp()
            top = mantissa.floor().unique_fmpz()
            assert top is not None and int(top).bit_length() == PREFIX
            assert (mantissa*(1+arb(2)**(-PREFIX-64))).floor().unique_fmpz() == top
            checked += 1
    print("Verified faces, common leading bits, common trailing bits",
          checked, PREFIX, H*D+15*(BITS-1))
    ctx.prec = 160


def blocks(k):
    """Compress a set of coprime cyclotomic factors via repeated exponents."""
    periods = [(165, 30431), (330, 17669), (354, 21481),
               (510, 22817), (510, 26083), (561, 59), (561, 21247),
               (649, 3709), (708, 11593), (708, 14627), (708, 18539),
               (885, 28429), (1003, 12421), (1020, 24197),
               (1122, 21187), (1122, 24847), (1122, 28387), (1298, 7211)]
    modulus = (Q-1)//2
    x = pow(3, pow(2, H*D-1, Q-1), Q)
    assert fmpz(Q).is_prime() and pow(x, modulus, Q) == 1
    assert len(set(p for _, p in periods)) == len(periods)
    positive, negative = [1], []
    count = 1
    for period, p in periods:
        assert k % p == 0 and fmpz(p).is_prime() and pow(p, period, modulus) == 1
        count *= 1 + (D-1)//period
        positive, negative = ([p*j % modulus for j in positive] + negative,
                              [p*j % modulus for j in negative] + positive)

    def product(indices):
        result = 1
        for j in indices:
            result = result*(1+pow(x, j, Q)) % Q
        return result

    residue = product(positive)*pow(product(negative), -1, Q) % Q
    assert residue == 6_953_653 and count == 978_208_358_400_000
    print("Blocks, common residue, universal bit floor", count, residue, count*H*D)


def reduced():
    degree, q, w = 4, 11, 31 << 352
    t0, arms = layout(w, degree, 2, q, 1)
    e = (w*combined(t0, arms)**2)**degree//2
    labels = [1+(w*multiplier(t0, arms, i)**2)**degree for i in range(4)]
    assert gcd(labels[0], labels[3]) == gcd(labels[1], labels[2]) == 1
    left, right = labels[0]*labels[3], labels[1]*labels[2]
    delta = abs(left-right)
    assert delta == (w*t0*t0)**degree*prod(b**(2*degree)-a**(2*degree) for a, b in arms)
    places = [int(remove(delta, p)[1]) for p in (2, 3, q)]
    prefix = left.bit_length() - (left ^ right).bit_length()
    results = [big_gcd(z, powmod(3, e, z)+1) for z in (left, right)]
    assert results == [labels[0], 1]
    assert prefix == 2472 and places == [1419, 32, 4]
    print("Reduced leading bits, valuation list, projected gcds",
          prefix, places, [int(x % COUNT_MOD) for x in results])
    modulus = left*right
    # Concatenate all continuation digits by a single exact integer division.
    suffix = 1 << 13
    scale = 3**(suffix-1)
    assert scale > modulus
    blocks = set()
    for i in range(16):
        prefix = (1 << (degree*352-14)) + i
        r = int(powmod(3, prefix*suffix, modulus))
        digits = r*scale//modulus
        assert (digits*modulus + scale-1)//scale == r
        blocks.add(digits)
    assert len(blocks) == 16
    print("Distinct quotient suffix blocks", len(blocks))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    smallest = signed_weights()[0][0]
    w = P*smallest << H
    t0, arms = layout(w, D, BITS, Q, 64)
    assert t0 == 524_457_059_209_480_726_796_227
    faces(w, t0, arms)
    blocks(smallest)
    reduced()
    print("Replay CPU seconds", round(process_time()-start, 6))
