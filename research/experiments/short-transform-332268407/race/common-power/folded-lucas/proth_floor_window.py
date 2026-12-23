"""Test a 20-trit Proth filter and a short dyadic approximation to its input."""
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import fmpz

from proth_divisor_band import MASK, MASK_DIGEST, RATE, probability_bounds
from proth_divisor_odds import products
from proth_divisor_order import M, family


# A recorded draw for repeatable controls. The probability bound is over fresh draws.
Q = 12_595_762_810_509_136_963
T = 4_272_285_900_443_374_790
RADIX = 3**20
COUNT = 6_000_000
LAST = 34_728_356
PHASE_BITS = 192
PHASE_UNIT = 1 << PHASE_BITS


def bounds():
    # Rosser and Schoenfeld's two bounds on pi(x); 0.693 < ln 2 < 0.694.
    population = Fraction(2**64, 64) / Fraction(694, 1000)
    population -= Fraction(125506 * 2**63, 100000 * 63) / Fraction(693, 1000)
    assert population > 15 * 10**16
    depth = (RADIX - 1) // 2
    loss = Fraction(22, 7)**2 / 4
    divisors = (M + 3225 + 65) // 63
    frequency = loss * divisors / (15 * 10**16)
    error = loss * (Fraction(1, depth) + frequency) * Fraction(2**63, 2**63-1)
    discovery = probability_bounds(COUNT, RATE)[0][0]
    assert COUNT * error < Fraction(98, 10000)
    assert discovery * (1 - COUNT * error) > Fraction(5022, 10000)
    print("False matches at most", float(error * COUNT),
          "modeled lower probability", float(discovery * (1 - COUNT * error)))


def target(power, n, q=Q, t=T, radix=RADIX):
    """Predict the digit block for a prime from residues modulo the small q."""
    return radix * (t * (power + 1) * pow(n, -1, q) % q) // q


def exact_block(exponent, n, q=Q, t=T, radix=RADIX):
    """Ordinary modular powering reference. Only used in scaled checks."""
    denominator = q * n
    residue = t * pow(3, exponent, denominator) % denominator
    return radix * residue // denominator


def small_controls():
    # Here even the expanded 3^E fits. Use shorter blocks to see false matches.
    hits = misses = extras = 0
    for m, labels in [(8, (1, 7, 13)), (10, (1, 7, 19)), (12, (1, 13, 25))]:
        exponent = lcm(*labels) << (m-1)
        power = 3**exponent
        for h in labels:
            n = 1 + (h << m)
            prime = all(n % j for j in range(2, isqrt(n)+1))
            assert gcd(power+1, n) == (n if prime else 1)
            for q in (5, 7, 11, 13, 17, 19, 23):
                if n % q == 0:
                    assert not prime
                    continue
                for t in range(1, q):
                    actual = exact_block(exponent, n, q, t, 9)
                    assert actual == 9*t*power // (q*n) % 9
                    passed = actual == target(power % q, n, q, t, 9)
                    if prime:
                        assert passed
                        hits += 1
                    elif passed:
                        extras += 1
                    else:
                        misses += 1
    assert hits and misses and extras
    print("Expanded controls, prime passes, composite rejects, extra matches", hits, misses, extras)


def odd_part(m, common, bits):
    """Compute (3^E - 1)/2^m modulo 2^bits using normalized squarings."""
    assert m >= bits + 2 and common % 2
    mask = (1 << bits) - 1
    value = 1
    for j in range(bits):
        value = (value + (value*value << (j+2))) & mask
    return (2 * common * value) & mask


def make_phases(m, common, offsets):
    """Return prefixes of the fractional parts of t*3^E/(q*2^(m+r))."""
    assert m >= PHASE_BITS and max(offsets) + 2 <= m
    exponent = pow(2, m-1, Q-1) * common % (Q-1)
    power = pow(3, exponent, Q)
    residue = T * (power-1) * pow(pow(2, m, Q), -1, Q) % Q
    low = T * odd_part(m, common, max(offsets))
    phases = {}
    for r in offsets:
        scale = 1 << r
        suffix = low % scale
        high = (residue - suffix) * pow(scale, -1, Q) % Q
        phases[r] = ((high * scale + suffix) << PHASE_BITS) // (scale * Q)
    return power, phases


def approximate_block(phase, numerator):
    # The omitted tail of phase is < 2 units, including t/(q*2^(m+r)).
    scaled = (phase * numerator % PHASE_UNIT) * RADIX
    block = scaled >> PHASE_BITS
    assert (scaled + 2*numerator*RADIX) >> PHASE_BITS == block
    return block


def scaled_controls():
    prime_count = extra = approximated_primes = agreements = 0
    labels = tuple(range(1, 6*256, 6))
    common = lcm(*labels)
    for m in (200, 204, 208, 212):
        exponent = common << (m-1)
        power, phases = make_phases(m, common, range(64, 75))
        assert pow(3, exponent, Q) == power
        for h in labels:
            n = 1 + (h << m)
            prime = bool(fmpz(n).is_prime())
            expected = target(power, n)
            exact = exact_block(exponent, n)
            assert not prime or expected == exact
            prime_count += prime
            extra += (not prime and exact == expected)
            r = 63 + h.bit_length()
            dyadic = 1 << (m+r)
            numerator = dyadic // n
            trial = approximate_block(phases[r], numerator)
            reference = exact_block(exponent, dyadic, Q, T*numerator)
            assert trial == reference
            approximated_primes += (prime and trial == expected)
            agreements += (trial == exact)
    assert prime_count and approximated_primes < prime_count
    print("1,024 scaled controls, primes, extra matches, approximate prime matches,"
          " exact blocks reproduced by approximation", prime_count, extra, approximated_primes, agreements)


def parts(factors):
    values = products(factors)
    inverse = [(1 << (124*i.bit_count()+112)) // h for i, h in enumerate(values)]
    return values, inverse


def full_inputs():
    """Calculate the predicted and approximate blocks, never the true long shifts."""
    start = process_time()
    assert fmpz(Q).is_prime() and 2**63 < Q < 2**64 and 0 < T < Q
    mask = MASK.read_bytes()
    assert sha256(mask).hexdigest() == MASK_DIGEST
    factors = family()
    common = prod(factors)
    assert common.bit_length() == 3225
    power, phases = make_phases(M, common, [64+124*s for s in range(27)])
    left, inv_left = parts(factors[:13])
    right, inv_right = parts(factors[13:])
    left_q = [h % Q for h in left]
    scale = pow(2, M, Q)
    seed = T * (power+1) % Q
    bits = [[b for b in range(8) if v & (1 << b)] for v in range(256)]
    size = len(left)
    seen = checked = 0
    matches = []
    digest = sha256()
    for row in range(LAST//size + 1):
        start_label = row * size
        data = mask[start_label//8:(start_label+size)//8]
        indices = [8*i+b for i, v in enumerate(data) for b in bits[v]
                   if 8*i+b <= LAST-start_label]
        if not indices:
            continue
        # One inverse per row, then one reverse pass for every expected word.
        shifted = scale * right[row] % Q
        residues = [(1 + shifted*left_q[i]) % Q for i in indices]
        prefixes = [1]
        for residue in residues:
            prefixes.append(prefixes[-1]*residue % Q)
        assert prefixes[-1]  # A zero would certify a proper divisor for this fixed draw.
        ratio = seed * pow(prefixes[-1], -1, Q) % Q
        row_bits = row.bit_count()
        words = bytearray()
        for j in range(len(indices)-1, -1, -1):
            i = indices[j]
            expected = RADIX * (ratio * prefixes[j] % Q) // Q
            ratio = ratio * residues[j] % Q
            r = 64 + 124*(row_bits + i.bit_count())
            low = inv_left[i] * inv_right[row]
            high = (inv_left[i]+1) * (inv_right[row]+1)
            numerator = low >> 160
            assert (high-1) >> 160 == numerator
            if not (i or row):
                numerator -= 1
            trial = approximate_block(phases[r], numerator)
            words.extend(expected.to_bytes(4, "little"))
            words.extend(trial.to_bytes(4, "little"))
            if trial == expected:
                matches.append(start_label+i)
            if j == 0 or trial == expected:
                h = left[i]*right[row]
                assert numerator == ((1 << r)-1)//h
                assert expected == target(power, 1 + scale*h)
                checked += 1
        digest.update(words)
        assert ratio == seed
        seen += len(indices)
    assert seen == COUNT and mask[LAST//8] & (1 << (LAST % 8))
    print("Full-size predicted and approximate blocks", seen, "spot checks", checked)
    print("Approximate matches", matches, "SHA256", digest.hexdigest())
    print("CPU seconds for full-size inputs", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    bounds()
    small_controls()
    scaled_controls()
    full_inputs()
