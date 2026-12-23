"""Signed transform ranges and field order for the square-family middle.

Run with --mask PATH to include the public 40-bit, 116-cut population.
The full ownership geometry is checked independently of the pruning.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from math import gcd, prod
from pathlib import Path
import re

from flint import fmpz

from gfn_discovery_parity_check import K, LIMIT, N, ORDER, R, output_limit
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_rotated_carry import FIXED, VARIABLE as ROTATABLE
from gfn_discovery_rotated_emit import plan
from gfn_discovery_rotated_joint_bounds import bounds as joint_bounds
from gfn_discovery_rotated_wings import bounds as rotated_forward
from gfn_family_square_arithmetic import fields, kernel, rounded, specialize
from gfn_family_square_link import index_dispatch
from gfn_family_square_schedule import inventory, selection
from gfn_family_square_supply import HIGH, LOW, RATIO, T, VARIABLE, decomposition, geometry
from gfn_fourth_link import panels, port_data
from gfn_fourth_split import MIDDLE, TERMINAL, function
from gfn_half_fold_check import center


def limits(q, rotated):
    """Bounds on all signed words, including fused operations before narrowing."""
    h = q//2
    pad = max(q-K, 2*(K-q))
    for j in range(-2, 2):
        # The low fold is x-floor(x/K)*q for -2K <= x < 2K.
        assert -pad <= j*(K-q) < j*(K-q)+K <= q+pad

    def weighted(m, error=h):
        # Round the product of x with the encoded root quotient. Its
        # numerator error |R*w-q*round(R*w/q)| is at most h.
        return (LIMIT*q+m*error)//R

    def restored(m):
        return q+pad+(m*h+R-1)//R

    # In corrected() the two high words share the same signed bias.
    # The delta cancels that bias. The funnel adds one, leaving x+y-q.
    offset = 1-h
    assert (2*offset*q-q-1) % R == 0 and q*(2-q) % R == 1
    assert LIMIT**2+max(abs(offset)*R, LIMIT) < 1 << 63
    assert LIMIT//2+abs(offset)+2 < LIMIT
    assert (R*h+h)//q < LIMIT  # Encoded signed root and wrapping low limb.

    # Depth one uses the wings, including on both aligned planes.
    # Rotations use a simultaneous approximation; the unit multiplier
    # has the actual residual of R modulo q, which can exceed q/4.
    error = q//4 if rotated else abs(center(R, q))
    first = q+weighted(q)
    forward = [first, weighted(first, error)+weighted(first)]
    for depth in range(2, 17):
        m = forward[-1]
        forward.append(restored(m) if depth % 2 else m+weighted(m))
    assert max(forward) < LIMIT
    if rotated:
        assert q in ROTATABLE and forward == rotated_forward(q)

    # Two wrapping products followed by nearest-word decoding. Each
    # contributes at most 1/2 + m/(2R) units of error before decoding.
    slack = Fraction(LIMIT, q)-1-Fraction(forward[-1], R)
    assert slack > 0
    # The two octets now use centered words in [-h,h]. The chained dot
    # holds P, P+N, 2P and 2P-(P+N). Each is bounded by twice one dot.
    wrapped = weighted(h)
    dot = max((i+1)*h*h+(7-i)*h*wrapped for i in range(8))
    wide = 2*dot+LIMIT*q
    raw = wide//R
    assert max(2*h, wrapped, raw) < LIMIT and wide < 1 << 63
    terminal = raw
    if rotated:
        # Only the corrected planes perform the anchored 3+3+2 scan.
        # Its signed totals, relative prefixes and corrections are covered
        # by the joint proof; uncorrected planes go straight to the fold.
        joined, radius, correction, anchor, terminal = joint_bounds(q)
        assert joined == raw and correction == weighted(2*radius)
        assert max(anchor, terminal) < LIMIT

    # The terminal sends the biased fold and a floor product to opposite
    # arms. Any product input below LIMIT contributes at most ceil(q/4)
    # beyond [0,q]. The plain arm can have larger error on small fields.
    bias = max(pad, (q+3)//4)
    assert terminal*h <= bias*R
    inverse = [q+2*bias]
    for _ in range(8):
        m = restored(inverse[-1])
        inverse.extend((m, m+weighted(m)))
    assert max(inverse) < LIMIT
    # The last wing join multiplies both the sum and the difference by
    # rounded roots. The existing carry allowance must cover each.
    undo = weighted(inverse[-1])
    assert undo <= output_limit(q) < q
    return max(forward), forward[-1], slack, wide, raw, terminal, max(inverse), undo


def ranges():
    assert (R, K, LIMIT, N, ORDER) == (1 << 32, 1 << 30, 1 << 31, 1 << 21, 1 << 19)
    assert PRIMES == FIXED+VARIABLE and VARIABLE[:5] == ROTATABLE
    assert len(set(PRIMES)) == 64 and (len(VARIABLE), len(FIXED)) == (58, 6)
    assert all(fmpz(q).is_prime() and (q-1) % ORDER == 0 for q in PRIMES)
    # If a signed octet root t equalled C^8, raising it to N/8 would
    # give C^N = -1. This would require order 2N in the corrected field.
    assert all((q-1) % (2*N) for q in ROTATABLE)
    # Among 4^7+1 consecutive multiples of (C,...,C^7), two occupy
    # the same quarter-box. Their nonzero index difference also fits.
    assert 4**7 <= min(ROTATABLE)//4
    large_error = [q for q in PRIMES if abs(center(R, q)) > q//4]
    large_pad = [q for q in PRIMES if max(q-K, 2*(K-q)) > q//4]
    assert min(PRIMES) in large_error and min(PRIMES) in large_pad
    print("Ordinary fields exceeding quarter error, quarter padding", len(large_error), len(large_pad))
    for name, group in (("aligned", VARIABLE), ("fixed", FIXED), ("corrected", ROTATABLE)):
        records = [limits(q, name == "corrected") for q in group]
        peaks = [max(values) for values in zip(*records, strict=True)]
        peaks[2] = min(record[2] for record in records)
        print(name, len(group), "forward, prewrap, minimum decode slack, wide, raw,"
              " terminal, inverse, undo", *peaks)


def inspect_indexed(data, p, order, rule):
    """Remove the indexed dispatch and recover the entire original header."""
    indexed = index_dispatch(data, p)
    assert data.keys() == indexed.keys()
    assert all(indexed[k] == data[k] for k in data if k != rounded.LAYOUT)
    changed = indexed[rounded.LAYOUT]
    body = function(changed, MIDDLE)
    check, = re.findall(r"static_assert\(fields==11 && [^;]+\);", body)
    conditions = check.removeprefix("static_assert(").removesuffix(");").split("&&")
    assert [term.strip() for term in conditions] == [
        "fields==11", *(f"primes[{i}]=={q}u" for i, q in enumerate(order))
    ]
    call = "terminal(x,q,table,start,field<3);"
    assert body.count(call) == 1
    restored = body.replace(check+"\n    ", "").replace(call, "terminal(x,q,table,start);")
    assert restored == function(data[rounded.LAYOUT], MIDDLE)

    signature = TERMINAL.replace("int start)", "int start, bool rotated)")
    hot = function(changed, signature)
    host = function(changed, TERMINAL)
    assert host == TERMINAL+"\n    terminal(x,q,table,start,"+rule+");\n}"
    original = hot.replace(signature, TERMINAL).replace("if (rotated)", "if ("+rule+")")
    assert original == function(data[rounded.LAYOUT], TERMINAL)
    recovered = changed.replace(body, restored).replace(hot+"\n\n"+host, original)
    assert recovered == data[rounded.LAYOUT]


def inspect_header(template, radix, variable):
    """Check the generated unbatched baseline and actual endpoint constants."""
    p = plan(radix, variable)
    data = specialize(template, p)
    header = data[rounded.LAYOUT]
    order = variable+FIXED
    literal = "{"+", ".join(map(str, order))+"}"
    assert "constexpr U primes[] = "+literal+";" in data[rounded.ARITHMETIC]
    assert data[kernel.PLAN].count(literal) == 2
    body = function(header, MIDDLE)
    for statement in ("const int field = blockIdx.y;", "const Bank* table = roots+field;",
                      "const S q = table->first[0].value;", "terminal(x,q,table,start);"):
        assert statement in body, statement
    rule = "("+" || ".join(f"q=={q}" for q in variable[:3])+")"
    assert header.count(rule) == 3
    inspect_indexed(data, p, order, rule)
    for statement in ("U wings_base = 1, wings_step = 1;", "U octet_weight = 1;",
                      "wings_split(", "wings_join(", "const Root w = table->split[start-deep];",
                      "const auto pair = corrected(input,other,root,q,nq);",
                      "if constexpr (Base>=512) return reflected_inverse<Base>",
                      "a[i] = 2*a[i]-b[i];", "const S sx = relative_scan(x,q);",
                      "const auto correction = table->correction[start-deep];",
                      "x[i+8] = floor_times(x[i+8],inverse,q);"):
        assert statement in header, statement
    wings = re.findall(r"case (\d+)u: wings_base = (\d+)u; wings_step = (\d+)u;", header)
    roots = re.findall(r"case (\d+)u: octet_weight = (\d+)u;", header)
    assert tuple(int(q) for q, _, _ in wings) == variable[:3]
    assert tuple(int(q) for q, _ in roots) == variable[:3]
    for record, (_, power) in zip(wings, roots, strict=True):
        q, base, step = map(int, record)
        assert base and step == radix % q and int(power)*radix**8 % q == 1
        for i in range(8):
            weight = base*pow(step, i, q) % q
            assert abs(center(R*weight, q)) <= q//4
            undo = pow(base*weight, -1, q)
            assert undo*base**2*pow(step, i, q) % q == 1
    print("Generated q and indexed endpoint headers verified, radix and fields", radix, order)


def audit(mask):
    if mask is None:
        rows, columns = geometry()
        active = [r.unique for r in rows]
    else:
        rows, columns, keep, _ = selection(mask, 116)
        live = inventory(mask)[2]
        retained = sum(1 << j for j in keep)
        active = [bits & retained for bits in live]
        assert sum(bits.bit_count() for bits in active) == 3_612_720

    assert columns == sorted(columns)
    assert all(y % 3 and decomposition(y)[1] < min(PRIMES) for y in columns)
    odd = sum(1 << j for j, y in enumerate(columns) if y % 2)
    examples = {}
    populations = Counter()
    endpoints = []
    for row, bits in zip(rows, active, strict=True):
        variable = fields(row)
        assert variable[3:] == (row.p, row.q)
        assert row.p > row.q and {row.p, row.q} <= set(VARIABLE)
        assert row.m % 3 and decomposition(row.m)[1] < min(PRIMES)
        assert row.key == row.m*(row.p*row.q)**2
        assert row.unique and not bits & ~row.unique
        assert row.key % 2 == 0 or not row.unique & odd
        # Every multiplier and column is a square or twice a square
        # of a number below the least field. The only variable fields
        # dividing C are therefore p and q on this entire row.
        low = row.key*columns[(row.unique & -row.unique).bit_length()-1]
        high = row.key*columns[row.unique.bit_length()-1]
        assert LOW <= low <= high <= HIGH and T*prod(variable) >= RATIO*high**2
        examples.setdefault(variable, low)
        if bits:
            populations[variable] += bits.bit_count()
            for j in ((bits & -bits).bit_length()-1, bits.bit_length()-1):
                endpoints.append((row.key*columns[j], variable))

    cutoff_failures = 0
    for variable, radix in examples.items():
        ordered = variable+FIXED
        expected = tuple(q for q in VARIABLE if radix % q)[:3]
        assert variable[:3] == expected
        p = plan(radix, variable)
        assert tuple(q for q, *_ in p.fields) == ordered and len(set(ordered)) == 11
        assert gcd(p.s, radix) == prod(variable[3:]) and p.t == T
        for i, (q, denominator, target, scale) in enumerate(p.fields):
            assert (i < 3) == (q in expected) == (i < 5 and radix % q != 0)
            assert (N//8*scale**2*denominator-R*target) % q == 0
        # Moving one aligned field into slot 2 must break both selectors'
        # agreement, even though the set and product of the fields agree.
        wrong = list(ordered)
        wrong[2], wrong[3] = wrong[3], wrong[2]
        assert [i for i, q in enumerate(wrong) if (i < 3) != (q in expected)] == [2, 3]
        cutoff_failures += min(variable[3:]) < max(expected)
    assert cutoff_failures and len({v[:3] for v in examples}) == 10
    print("All field lists, failing q <= largest corrected, rejected swaps",
          len(examples), cutoff_failures, len(examples))
    print("Active cells, field lists, rotation triples", sum(populations.values()),
          len(populations), len({v[:3] for v in populations}))
    template = port_data(panels()["public"], False)
    for radix, variable in (min(endpoints), max(endpoints)):
        inspect_header(template, radix, variable)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all range and field checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mask", type=Path, help="Authenticated public 40-bit survivor mask")
    args = parser.parse_args()
    ranges()
    audit(args.mask)
