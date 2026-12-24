"""Test suffix reuse at the first reduction of both base-three Euler powers.

Use left-to-right binary powering of (P-1)/2 with canonical residues in [0,P).
For the first common prefix e with X=3**e above both moduli, write q=⌊X/P⌋.
For a common block D=b**width with P±=1 mod D, suffixes agree iff D divides q+ - q-.
The absolute quotient difference is within one of g=X*|P+ - P-|/(P+*P-).
If 1 <= g and g+1 < b**(k+1) <= D, at most k trailing base-b digits can agree.
Outside this interval we leave equality undecided. A later step can rejoin.

Use all 625 decimal groups and a separate sample of every 257th one-based
public group ID, applying the fixed variable-radix criterion to all nine shifts.
The open flags come from the published 38-bit screen.

For the two decimal examples in the viewer, resolve floor(g) by interval
arithmetic. The quotient difference is either this value or one greater.
Subtracting equal digits leaves 0 or 9. Dynamic programming over the two
possible borrows gives a stronger minimum number of mismatched digits.

Run with Python 3.12 and python-flint 0.9.0 beside the Pell data and HTML.
All target-size powers here are bounded by Arb intervals.
"""

from base64 import b64decode
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from struct import iter_unpack
from time import process_time
from typing import NamedTuple

from flint import arb, ctx


M = 1 << 22
L = 3*M
DATA_SHA256 = "c6d64229055c09821283618f6b3f7b8c74d98b59d00fd650d6e727f4eadd4760"


class Reduction(NamedTuple):
    bits: int
    prefix_bits: int
    exponent: int
    gap_log_floor: int
    decimal_log_floor: int


def floor(value):
    result = value.floor().unique_fmpz()
    if result is None:
        raise ArithmeticError("Interval does not determine the floor")
    return int(result)


def first_reduction(minus, plus, distance, radix, width):
    """The distance must be derived directly, since the leading digits agree."""
    assert distance > 0 and minus > 1 and plus > 1
    exponents = [(p-1)/2 for p in (minus, plus)]
    bits = [floor(e.log()/arb(2).log())+1 for e in exponents]
    assert bits[0] == bits[1]
    for length in (28, 29):
        scale = arb(2)**(bits[0]-length)
        e, other = (floor(value/scale) for value in exponents)
        assert e == other
        power = arb(3)**e
        if power > minus and power > plus:
            previous = arb(3)**(e//2)
            assert previous < minus and previous < plus
            break
    else:
        raise ArithmeticError("Unexpected first reduction")
    gap = power*distance/(minus*plus)
    k = floor(gap.log()/arb(radix).log())
    block = arb(radix)**width
    if 0 <= k < width:
        assert gap >= 1 and gap+1 < block
        assert gap+1 < arb(radix)**(k+1)
    elif k < 0:
        assert gap < 1
    else:
        assert gap > block
    return Reduction(bits[0], length, e, k, floor(gap.log()/arb(10).log()))


def signed_values(x, y, shift):
    """Power each real embedding of the unshifted base and the chosen unit."""
    root = arb(2).sqrt()
    u = ((x+y*root)*(1+root)**shift)**M
    v = ((x-y*root)*(1-root)**shift)**M
    radical = (u-v)/(2*root)
    norm = arb(abs(x*x-2*y*y))**M
    center = norm**2+1+8*radical**2
    delta = 4*radical*(norm-1)
    return center+delta, center-delta, 2*delta


def embeddings(x, y, shift, radix, width):
    minus, plus, difference = signed_values(x, y, shift)
    return first_reduction(minus, plus, abs(difference), radix, width)


def doubling(x, y, radix, width):
    """Independently power the shifted coordinates and form two sums of squares."""
    trace, radical, norm = arb(2*x), arb(y), arb(x*x-2*y*y)
    for _ in range(22):
        radical *= trace
        trace, norm = trace**2-2*norm, norm**2
    minus = (norm+2*radical)**2+(2*radical-1)**2
    plus = (norm-2*radical)**2+(2*radical+1)**2
    return first_reduction(minus, plus, 8*abs(radical)*(norm-1), radix, width)


def replay(x, y, shift, shifted_x, shifted_y, radix=10, width=L):
    with ctx.workprec(200):
        result = embeddings(x, y, shift, radix, width)
    with ctx.workprec(256):
        assert result == doubling(shifted_x, shifted_y, radix, width)
    return result


def minimum_changes(difference, width):
    """Minimum Hamming distance of decimal rows differing by D mod 10**width."""
    digits = str(difference)
    assert difference >= 0 and len(digits) <= width
    # Each state prices the least significant positions already read, given
    # the borrow into the next position. The initial borrow must be zero.
    clear, borrow = 0, width+1
    for digit in reversed(digits):
        if digit == "0":
            clear, borrow = min(clear, borrow+1), borrow+1
        elif digit == "9":
            clear, borrow = clear+1, min(borrow, clear+1)
        else:
            clear = borrow = min(clear, borrow)+1
    # Any omitted leading zeros can clear a borrow for one mismatch.
    if len(digits) < width:
        return min(clear, borrow+1)
    return min(clear, borrow)


def check_minimum():
    for width in (1, 2, 3):
        block = 10**width
        rows = [str(n).zfill(width) for n in range(block)]
        costs = [width]*block
        for a, left in enumerate(rows):
            for b, right in enumerate(rows):
                mismatch = sum(x != y for x, y in zip(left, right))
                d = (a-b) % block
                costs[d] = min(costs[d], mismatch)
        assert costs == [minimum_changes(d, width) for d in range(block)]

    cases = 0
    for x, y in ((938, 22), (3054, 2257)):
        for step in range(1, 7):
            x, y = x*x+2*y*y, 2*x*y
            width = 3 << step
            block = 10**width
            norm = block**2*(x*x-2*y*y)
            radical = block*y
            p, q = sorted((norm-2*s*radical)**2+(2*radical+s)**2 for s in (-1, 1))
            assert p % block == q % block == 1
            # Use the first common crossing of the two reduced Euler powers.
            a, b = (p-1)//2, (q-1)//2
            for skip in reversed(range(a.bit_length())):
                prefix = a >> skip
                if prefix != b >> skip or 3**prefix >= p:
                    break
            if prefix != b >> skip or 3**prefix < q:
                continue
            power = 3**prefix
            d = power//p-power//q
            g = power*(q-p)//(p*q)
            assert d in (g, g+1)
            left, right = pow(3, prefix, p), pow(3, prefix, q)
            assert (right-left) % block == d % block
            digits = [str(r % block).zfill(width) for r in (left, right)]
            assert minimum_changes(d % block, width) <= sum(i != j for i, j in zip(*digits))
            cases += 1
    assert cases == 12
    print("Checked all decimal differences through width 3 and small Euler cases", cases)


def decimal_changes(group, x, y, shift, result):
    """Enclose the gap, without resolving either of the much larger quotients."""
    k = result.decimal_log_floor
    precision = (3322*(k+1)+999)//1000 + 160
    assert 0 <= k < L and precision <= 4_000_000
    with ctx.workprec(precision):
        minus, plus, distance = signed_values(x, y, shift)
        # The separate intervals for the two numbers overlap. Only their
        # symbolic difference can certify the orientation at this precision.
        assert distance > 0
        gap = arb(3)**result.exponent*distance/(minus*plus)
        low = gap.floor().unique_fmpz()
        assert low is not None and gap > low and gap < low+1
    with ctx.workprec(200):
        digits = floor(minus.log()/arb(10).log())+1
        assert digits == floor(plus.log()/arb(10).log())+1
    assert len(str(low)) == k+1
    choices = [(int(d % 10**12), minimum_changes(d, L)) for d in (low, low+1)]
    print("Group, digits, precision, gap choices (last 12, min changes)",
          group, digits, precision, choices)
    decimal = str(low)
    # Both choices change only the units digit, from 3 to 4. A digit
    # from 1 through 8 excludes equality under either incoming borrow.
    assert decimal[-1] == "3" and choices[0][1] == choices[1][1]
    fixed = len(decimal)-decimal.count("0")-decimal.count("9")
    print("Fixed mismatches, SHA-256 of floor", fixed, sha256(decimal.encode()).hexdigest())
    return dict(group=group, shift=shift, digits=digits, exponent=result.exponent,
                fixed=fixed, minimum=choices[0][1], gap=decimal[-256:])


def check_open(x, y, primes):
    """Recheck a surviving example against every public screening prime."""
    for q in primes:
        u, v = x, y
        for _ in range(22):
            u, v = (u*u+2*v*v) % q, 2*u*v % q
        for sign in (-1, 1):
            real = u*u+2*v*v+2*sign*v+1
            radical = 2*u*v+sign*u
            assert (real*real-2*radical*radical) % q


def report(label, rows, expected, width=L):
    small = sum(k < 0 for k, _, _ in rows)
    forced = [(k, group, shift) for k, group, shift in rows if 0 <= k < width]
    large = sum(k >= width for k, _, _ in rows)
    counts = small, len(forced), large
    assert counts == expected
    print(label, "pairs", len(rows), "gap < 1, forced split, gap > D", counts)
    print("Distinct groups with a forced split", len({g for _, g, _ in forced}),
          "min/max suffix bounds (places, group, shift)", min(forced), max(forced))
    return min(forced)


def qualifies(x, y, scale, delta):
    """Test the magnitude and both nonzero residues on shifted primitive inputs."""
    room = delta*scale-abs(x)
    if room <= 0 or room*room <= 2*y*y:
        return False
    # For even x, divide x+y sqrt(2) by sqrt(2). Hence the scale after
    # powering is D=(delta*scale**2)**(M/2) and P± are both 1 modulo D.
    assert (x % 2 == 0) == (delta == 2)
    u, v = (y, x//2) if delta == 2 else (x, y)
    radix = delta*scale**2
    norm = pow(u*u-2*v*v, M, radix)
    for _ in range(22):
        u, v = (u*u+2*v*v) % radix, 2*u*v % radix
    # The sign of 4Y does not affect either nonzero test.
    return (4*v)**2 % radix != 0 and 8*norm*v % radix != 0


def sample_group(group, a, b, scale, mask, samples):
    delta = 2 if a % 2 == 0 else 1
    radix = delta*scale**2
    x, y = 17*a-24*b, 17*b-12*a
    for shift in range(-4, 5):
        if qualifies(x, y, scale, delta):
            shifted = scale*x, scale*y
            result = replay(scale*a, scale*b, shift, *shifted, radix, M//2)
            live = (mask >> (2*(shift+4))) & 3
            key = result.gap_log_floor, group, shift
            samples[key] = live, radix, shifted, result
        x, y = x+2*y, x+y


def report_sample(samples, primes):
    both = [key for key, (live, *_) in samples.items() if live == 3]
    print("Variable radix sample, groups, shifts tested", 311037//257, 9*(311037//257))
    for label, rows, counts in (
        ("Qualifying shifts", samples, (888, 427, 1590)),
        ("Qualifying shifts, both open", both, (397, 186, 728)),
    ):
        print("Qualifying groups", len({group for _, group, _ in rows}))
        sharpest = report(label, rows, counts, M//2)
        live, radix, shifted, result = samples[sharpest]
        print("Sharpest (places, group, shift)", sharpest, "radix", radix,
              "shifted", shifted, "open mask", live, result)
        if live == 3:
            check_open(*shifted, primes)


def main():
    start = process_time()
    check_minimum()
    payload = Path(__file__).with_name("gfn_family_four_sign_pell24_data.js").read_bytes()
    assert sha256(payload).hexdigest() == DATA_SHA256
    data = json.loads(payload.removeprefix(b"const sieveData = ").rstrip(b";\n"))
    words = b64decode(data["words"])
    primes = [q for q, _ in data["primes"]]
    assert len(set(primes)) == len(primes) == 628
    group = scaled = 0
    outcomes, sub_outcomes = Counter(), Counter()
    rows, both, matched, matched_both = [], [], [], []
    samples = {}
    examples = {(188806, 2), (96010, 0)}
    display = []
    for a, b, first, count in iter_unpack("<4H", b64decode(data["groups"])):
        for step in range(count):
            group += 1
            scale = first+step*(1+a%2)
            if scale % 1000 and group % 257:
                continue
            mask = int.from_bytes(words[3*group-3:3*group], "little")
            if group % 257 == 0:
                sample_group(group, a, b, scale, mask, samples)
            if scale % 1000:
                continue
            scaled += 1
            x, y = a*scale, b*scale
            u, v = 17*x-24*y, 17*y-12*x  # (1 + sqrt(2))**-4
            for shift in range(-4, 5):
                assert u % 1000 == v % 1000 == 0
                result = replay(x, y, shift, u, v)
                live = (mask >> (2*(shift+4))) & 3
                outcomes[live] += 1
                row = result.gap_log_floor, group, shift
                rows.append(row)
                if live == 3:
                    both.append(row)
                # Exact form of 5 not dividing r*t and |r| + |t| sqrt(2) < 1000.
                r, t = u//1000, v//1000
                if r*t % 5 and abs(r) < 1000 and (1000-abs(r))**2 > 2*t*t:
                    assert shift == 0 and r > 0 and t > 0
                    sub_outcomes[live] += 1
                    matched.append(row)
                    if live == 3:
                        matched_both.append(row)
                if (group, shift) in examples:
                    assert live == 3
                    check_open(u, v, primes)
                    if group == 188806:
                        assert (x, y) == (134000, 663000)
                        assert result[1:4] == (28, 255073028, 25299)
                    else:
                        assert result.gap_log_floor == 1057723
                    print("Both open", group, shift, "base", (x, y), "shifted", (u, v), result)
                    display.append(decimal_changes(group, x, y, shift, result))
                    examples.remove((group, shift))
                u, v = u+2*v, u+v
    assert not examples and (group, scaled) == (311037, 625)
    assert outcomes[3] == 2568 and len(rows) == 5625
    assert sub_outcomes == {0: 31, 1: 46, 2: 46, 3: 79}
    report("All", rows, (1548, 883, 3194))
    report("Both open", both, (718, 393, 1457))
    report("Decimal criterion", matched, (71, 27, 104))
    report("Decimal criterion, both open", matched_both, (33, 10, 36))
    report_sample(samples, primes)
    page = Path(__file__).with_name("gfn_family_four_sign_pell24.html").read_text()
    embedded = page.split("const reductionCases = ", 1)[1].split(";", 1)[0]
    assert json.loads(embedded) == display
    print("Verified browser examples", len(display))
    print("CPU seconds", round(process_time()-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable interval checks")
    main()
