"""Verify the mixed-radix bounds and compare small signed convolutions with exact integers."""
import itertools
import json
from pathlib import Path

p, n, field = 332268407, 1 << 24, (1 << 64) - (1 << 32) + 1
w, wide_count = divmod(p, n)
narrow_count = n - wide_count
small, large = 1 << w, 2 << w
# A coefficient is a cyclic dot product with multipliers 1 or 2. Applying
# Cauchy-Schwarz to magnitudes gives the same bound for two different inputs.
bound = 2 * (narrow_count * (small//2 + 1)**2 + wide_count * (large//2 + 1)**2)
assert 2 * bound < field
carry_limit = 1 << 46
assert 3 * bound + carry_limit + large//2 < (carry_limit - 1) * small
assert bound + carry_limit + large//2 < 1 << 63
assert 3 * large + carry_limit + large//2 < 1 << 63
assert carry_limit < small**3
# center(d+c) returns a carry of magnitude at most ceil(|c| / radix)
# when d is a centered digit. Three lanes therefore leave at most one unit
# for the fourth. A workgroup's first four digits receive their carry in pass 2.

def c0(high, low, first):
    # For a nonzero index i, r=ip mod n ranges over 1..n-1. Its digit is
    # wide when r>n-wide_count; its reflected partner is wide when r<wide_count.
    assert p % 2 and wide_count > narrow_count
    return first**2 + 2*((wide_count-1-narrow_count)*high**2 + 2*narrow_count*high*low)

old_wrap = c0(large - 1, small - 1, large - 2)
centered_test = c0(large//2 - 1, small//2 - 1, large//2 - 1)
assert field < old_wrap < 2*field
assert 3*centered_test > (1 << 64) and centered_test <= bound

def split(t, bits):
    base = 1 << bits
    carry, nonnegative = divmod(t + base//2, base)
    return nonnegative - base//2, carry

count = 0
for width, coef, scale, incoming in itertools.product(
        (w, w+1), (-bound, -bound+1, -1, 0, 1, bound-1, bound), (1, 3),
        (-carry_limit, -1, 0, 1, carry_limit)):
    hi, lo = divmod(coef, 1 << width)
    digit, carry = split(lo*scale + incoming, width)
    carry += hi*scale
    assert (digit, carry) == split(coef*scale + incoming, width)
    assert abs(carry) < carry_limit
    count += 1

sizes = []
for words, exp in [(2, 3), (4, 5), (4, 7)]:
    bits = [(i*exp + words-1)//words for i in range(words+1)]
    radices = [1 << (v-u) for u,v in zip(bits, bits[1:])]
    m = (1 << exp)-1
    operands = []
    for a in range(m):
        d = [(a >> bits[i]) & (b-1) for i,b in enumerate(radices)]
        hi = [int(v >= b//2) for v,b in zip(d,radices)]
        signed = [v+hi[i-1]-b*hi[i] for i,(v,b) in enumerate(zip(d,radices))]
        assert sum(v << bits[i] for i,v in enumerate(signed)) % m == a
        operands.append(signed)
    for a,x in enumerate(operands):
        for b,y in enumerate(operands):
            c = [0] * words
            for i,j in itertools.product(range(words), repeat=2):
                k = (i+j) % words
                weight = bits[i] + bits[j] - bits[k] - (exp if i+j >= words else 0)
                assert weight in (0,1)
                c[k] += (x[i]*y[j]) << weight
            assert sum(v << bits[i] for i,v in enumerate(c)) % m == a*b % m
    sizes.append({"exponent":exp,"words":words,"operand_pairs":m*m})

out = {"p":p, "words":n, "narrow_digits":narrow_count, "wide_digits":wide_count,
       "max_abs_coefficient":bound, "largest_signed_field_value":field//2,
       "unsigned_M_minus_1_coefficient_zero":old_wrap,
       "abs_coefficient_zero_scaled_negative_test":3*centered_test,
       "supported_scales":[1,3], "split_carry_checks":count, "all_pairs_small_convolutions":sizes}
path = Path(__file__).with_name("math-checks.json")
path.write_text(json.dumps(out, indent=2)+"\n")
print(path)
