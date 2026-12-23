"""Recover a certified Proth prefix and signed step-27 digits in small integers.

For N=B^L+1 and B=d*2^a, d odd and d<2^a, the exact test is
3^((N-1)/2) = -1 mod N. Here N=5 mod 12, so for prime N the Jacobi
symbol (3/N)=-1 gives this equality. Conversely, equality forces the
order of 3 at every prime divisor q to contain 2^(aL), hence q>sqrt(N).

Start with 3 for the leading bit of E=(N-1)/2. The next bit b updates
X to X^2 * 3^b mod N. The interval calculations use outward rounding at
each multiplication and never materialize E or the giant power 3^E.
"""
from dataclasses import dataclass
import gzip
import json
from math import prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
FIELDS = (2130706433, 2113929217, 2088763393, 2013265921, 1811939329, 1711276033)
PRECISION = 4096
B = 713374297265545983033344
L = 1 << 22
LIMIT = B//2 + (1 << 28)


def require(ok, error):
    if not ok:
        raise ValueError(error)


def ceildiv(x, y):
    return -(-x//y)


@dataclass(frozen=True)
class Interval:
    """Closed endpoints in units of 2^shift."""
    lo: int
    hi: int
    shift: int

    def times(self, other):
        low = self.lo * other.lo
        high = self.hi * other.hi
        drop = max(high.bit_length()-PRECISION, 0)
        return Interval(low >> drop, ceildiv(high, 1 << drop),
                        self.shift+other.shift+drop)

    def bits(self):
        require(self.lo.bit_length() == self.hi.bit_length(), "ambiguous bit length")
        return self.lo.bit_length()+self.shift

    def head(self, width):
        drop = self.bits()-self.shift-width
        require(drop >= 0 and self.lo >> drop == self.hi >> drop, "ambiguous prefix")
        return self.lo >> drop


def power(base, exponent):
    result = Interval(1, 1, 0)
    term = Interval(base, base, 0)
    for bit in bin(exponent)[2:]:
        result = result.times(result)
        if bit == "1":
            result = result.times(term)
    return result


def top_quotient(x, j):
    """Recover T_j = sum_{i>=j} digit_i * B^(i-j).

    The omitted signed digits contribute less than LIMIT/(B-1) in
    absolute value to x/B^j. Require the entire interval to admit a
    single integral T_j even with this slack.
    """
    y = power(B, j)
    delta = x.shift-y.shift
    require(abs(delta) <= PRECISION, "index outside range of top digits")
    low = x.lo << max(0, delta)
    high = x.hi << max(0, delta)
    upper_den = y.lo << max(0, -delta)
    lower_den = y.hi << max(0, -delta)
    left = ceildiv(low*(B-1) - lower_den*LIMIT, lower_den*(B-1))
    right = (high*(B-1) + upper_den*LIMIT)//(upper_den*(B-1))
    require(left == right, "ambiguous leading digit")
    return left


def centered_step27(exponent, count=16):
    x = power(3, exponent)
    # All possible complete signed integers lie inside (-0.51 N,0.51 N).
    # Since x < N/4, the signed output congruent to x must equal x.
    require(100*LIMIT < 51*(B-1) and x.bits()+2 < power(B, L).bits(),
            "possible alternate representative")
    start, stop = 0, L
    while start+1 < stop:
        middle = (start+stop)//2
        y = power(B, middle)
        require(y.bits() != x.bits(), "ambiguous highest index")
        if y.bits() < x.bits():
            start = middle
        else:
            stop = middle
    upper = top_quotient(x, stop)
    require(upper == 0, "top overflow")
    # Since |d_i|<B, an expansion of zero has only zero signed digits.
    leading = []
    for j in range(start, start-count, -1):
        lower = top_quotient(x, j)
        digit = lower-B*upper
        require(abs(digit) <= LIMIT, "leading digit outside bound")
        leading.append(digit)
        upper = lower
    trailing = []
    residue = pow(3, exponent, B**count)
    for _ in range(count):
        digit = (residue+B//2) % B-B//2
        require(abs(digit) < B-LIMIT, "ambiguous low digit")
        trailing.append(digit)
        residue = (residue-digit)//B
    return dict(exponent=exponent, bits=x.bits(), highest_index=start,
                high_descending=leading, low_ascending=trailing, digit_bound=LIMIT,
                fields=list(FIELDS), base_mod_fields=[B % p for p in FIELDS],
                horner_mod_fields=[pow(3, exponent, p) for p in FIELDS],
                high_mod_fields=[[d % p for d in leading] for p in FIELDS],
                low_mod_fields=[[d % p for d in trailing] for p in FIELDS])


def product_window(digits, offset, start, stop, multiplier):
    """Exact polynomial squaring with two centered radix digits per coefficient.

    The coefficient at position s contributes to s, s+1, s+2. For a
    high input window [offset,d], convolution coefficients at s>=d+offset
    are exact. Consequently outputs at s>=d+offset+2 are exact as well.
    """
    output = [0]*(stop-start)
    for i in range(max(2*offset, start-2), min(stop, 2*(offset+len(digits))-1)):
        j = i-2*offset
        c = multiplier*sum(digits[k]*digits[j-k] for k in
                           range(max(0, j-len(digits)+1), min(j+1, len(digits))))
        q, u = divmod(c+B//2, B)
        w, v = divmod(q+B//2, B)
        for pos, part in enumerate((u-B//2, v-B//2, w), i):
            if start <= pos < stop:
                output[pos-start] += part
    return output


def redundant_step27(exponent, count=16):
    """Replay the actual two-halo carry without keeping the interior."""
    lo = hi = [3]
    offset = 0
    width = 128
    degrees = []
    limit = B+(1 << 24)
    require(3*L*limit**2 < prod(FIELDS)//2, "CRT capacity exceeded")
    require(3*L*limit**2//(B*B)+2 < 1 << 24, "third digit too large")
    for step in range(1, 28):
        multiplier = 3 if (exponent >> (27-step)) & 1 else 1
        degree = offset+len(hi)-1
        require(2*degree+2 < L, "unwrapped convolution no longer applies")
        start = degree+offset+2 if offset else 0
        high = product_window(hi, offset, start, 2*degree+3, multiplier)
        lo = product_window(lo, 0, 0, count, multiplier)
        while high and high[-1] == 0:
            high.pop()
        require(high, "lost highest nonzero digit")
        offset = start+max(0, len(high)-width)
        hi = high[-width:]
        degree = offset+len(hi)-1
        degrees.append(degree)
        if not offset:
            exact = sum(x*B**j for j, x in enumerate(hi))
            require(exact == 3**(exponent >> (27-step)), "early polynomial differs")
        require(max(map(abs, lo+hi)) <= limit, "oversized redundant digit")
    require(degrees[7] == 6 and (degrees[7]+2)*2**19-2 < L,
            "degree recurrence does not exclude a wrap")
    require(len(hi) >= count and sum(x*B**j for j, x in enumerate(lo)) % B**count
            == pow(3, exponent, B**count), "low endpoint mismatch")
    high = list(reversed(hi[-count:]))
    return dict(exponent=exponent, step_degrees=degrees, highest_index=degrees[-1],
                digit_bound=limit, high_descending=high, low_ascending=lo,
                fields=list(FIELDS), base_mod_fields=[B % p for p in FIELDS],
                horner_mod_fields=[pow(3, exponent, p) for p in FIELDS],
                high_mod_fields=[[d % p for d in high] for p in FIELDS],
                low_mod_fields=[[d % p for d in lo] for p in FIELDS])


def audit():
    data = json.loads((HERE.parent/"through44-summary.json").read_bytes())["result"]
    with gzip.open(HERE.parent/"through44-factors.u32le.gz", "rb") as factors:
        require(factors.read(4) == bytes(4), "smallest quartet has a divisor")
    require(data["L"] == L and prod(data["axes"][:4]) == B == data["first_unresolved"]["B"],
            "different quartet")
    a = (B & -B).bit_length()-1
    d = B >> a
    require(d < 1 << a and pow(B, L, 12) == 4, "Proth assumptions failed")
    odd = power(d, L)
    whole = power(B, L)
    require(odd.bits()+a*L == whole.bits() and odd.head(1024) == whole.head(1024),
            "scaled interval disagreement")
    digits = data["first_unresolved"]["digits"]
    ceiling = power(10, digits)
    require(power(10, digits-1).bits() < whole.bits() == ceiling.bits()
            and whole.head(64)+1 < ceiling.head(64), "wrong decimal digit count")
    # Reading j further bits after the leading bit uses exponent head(j+1).
    e27 = odd.head(28)
    e28 = odd.head(29)
    require(2*e27+1 == e28 and power(3, e27).bits() < whole.bits()
            and power(3, e28).bits() > whole.bits()+1, "wrong first modular reduction")
    mixed = odd.bits()-1
    plain = a*L-1
    actual = redundant_step27(e27)
    centered = centered_step27(e27)
    require(actual["highest_index"] == centered["highest_index"], "degree differs")
    def top_number(snapshot):
        total = 0
        for digit in snapshot["high_descending"]:
            total = B*total+digit
        return total
    require(top_number(actual) == top_number(centered), "leading window mismatch")
    return dict(B=B, a=a, d=d, L=L, digits=digits, modulus_bits=whole.bits(),
                witness=3, mixed=mixed, plain=plain, steps=mixed+plain,
                exponent_head_1024=f"{odd.head(1024):0256X}",
                first_reduction=dict(step=28, exponent=e28, raw_bits=power(3, e28).bits()),
                bits_29_to_92=f"{odd.head(93) % (1<<64):016X}",
                before_first_reduction=actual, centered_reference=centered)


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: proof_prefix.py [--record]")
    report = audit()
    output = HERE/"prefix.json"
    if sys.argv[1:]:
        with output.open("x") as stream:
            json.dump(report, stream, indent=2)
    require(json.loads(output.read_bytes()) == report, "recorded prefix differs")
    print({k: v for k, v in report.items() if k not in (
        "before_first_reduction", "centered_reference", "exponent_head_1024")})
