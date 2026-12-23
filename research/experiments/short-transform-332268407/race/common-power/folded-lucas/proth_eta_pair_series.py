"""Check the shared pair polynomial, its short Frobenius circuit and the readout."""

from collections import Counter
from math import isqrt
from time import process_time


def tags(width, radix):
    table = [0]
    for j in range(width):
        table.extend([v + radix**j for v in table])
    return table


def check_short_rows(width):
    """Compare each short row against its independent product expansion."""
    c = width.bit_length()
    radix = 1 << c
    limit = 1 << width
    rows = []
    for i in range(width):
        expanded = {(0, 0)}
        for j in range(width-i):
            expanded |= {(z + radix**j, x + (1 << (i+j))) for z, x in expanded}
        if i < c-1:
            row = expanded
        else:
            raised = {(radix*z, radix*x) for z, x in rows[i-c+1] if radix*x < limit}
            row = raised | {(z+1, x+(1 << i)) for z, x in raised}
            assert row == expanded
        assert len(row) == 1 << (width-i)
        rows.append(row)


def multiply_binomials(poly, offsets, mask):
    """Use two binary coefficient arrays for the basis 1, omega of F4."""
    lo, hi = poly
    for shift in offsets:
        lo ^= (lo << shift) & mask
        hi ^= (hi << shift) & mask
    return lo, hi


def expand_rows(width, c, block=1):
    """Pack x and z exponents into integer bit positions and multiply directly."""
    digit = [(1 << c)**j for j in range(width)]
    stride = 1 << (2*width*sum(digit)).bit_length()
    step = stride*block
    mask = (1 << (step << width))-1
    current = (0, 1)  # leading omega
    base = [block*d for d in digit]
    for i in range(width):
        shifts = [base[j] + (step << (i+j)) for j in range(width-i)]
        a, b = multiply_binomials(current, base, mask)
        u, v = multiply_binomials(current, shifts, mask)
        if i % 2 == 0:
            current = a^v, b^u^v
        else:
            current = a^u^v, b^u
    return current, step


def direct_pair(n):
    """Return the parity of the pair count and the XOR of every divisor."""
    pairs = value = 0
    for a in range(1, isqrt(n)+1):
        if n % a == 0:
            assert a*a != n
            pairs += 1
            value ^= a ^ (n//a)
    return pairs, value


def check_packed(width):
    """Multiply all factors including the marked anchor in one ordinary variable."""
    c = width.bit_length()
    block = 1 << (width*(3*width-1)//2).bit_length()
    (lo, hi), step = expand_rows(width, c, block)
    mask = (1 << (step << width))-1
    target = 0
    for j in range(width):
        offset = width*block*(1 << (c*j))
        target += offset
        selected = step << j
        marked = selected + width+j
        lo = ((lo << offset) ^ (lo << selected) ^ (lo << marked)) & mask
        hi = ((hi << offset) ^ (hi << selected) ^ (hi << marked)) & mask
    for n in range(2, 1 << width, 3):
        start = target + n*step
        pairs, value = direct_pair(n)
        assert ((lo >> start) & 1) == pairs % 2
        assert ((hi >> start) & 1) == 0
        assert ((hi >> (start+width)) & ((1 << width)-1)) == value


def project(width, c):
    """Read the marked anchor by shifts of the two explicitly expanded arrays."""
    size = 1 << width
    rows, stride = expand_rows(width, c)
    lo, hi = [poly.to_bytes((size*stride+7)//8, "little") for poly in rows]
    codes = tags(width, 1 << c)
    for n in range(2, size, 3):
        constant = trace = 0
        for b in range(n+1):
            pos = (n-b)*stride + width*codes[b]
            byte, shift = divmod(pos, 8)
            u, v = (lo[byte] >> shift) & 1, (hi[byte] >> shift) & 1
            constant ^= u+2*v
            if v:
                trace ^= b
        yield n, constant, trace


def check_expansion():
    for width in (3, 4, 5, 6):
        start = process_time()
        values = list(project(width, width.bit_length()))
        elapsed = process_time()-start
        for n, constant, trace in values:
            count, value = direct_pair(n)
            assert (constant, trace) == (count % 2, value)
        print("Width", width, "checked", len(values), "CPU seconds", round(elapsed, 6))
    failures = []
    for n, constant, trace in project(5, 2):
        count, value = direct_pair(n)
        if (constant, trace) != (count % 2, value):
            failures.append((n, constant, trace))
    assert len(failures) == 10 and (17, 3, 8) in failures
    print("Smaller radix errors", len(failures), "including 17")


def check_readout():
    outcomes = Counter()
    for m in range(3, 15):
        for h in range(1, min(1 << m, 256), 2):
            n = 1+(h << m)
            if n % 24 != 17:
                continue
            pairs, value = direct_pair(n)
            prime = all(n % a for a in range(2, isqrt(n)+1))
            assert prime == (pairs % 2 == 1 and value == (n^1))
            outcomes[prime, pairs % 2] += 1
    assert outcomes == {(True, 1): 97, (False, 0): 228, (False, 1): 14}
    assert direct_pair(833) == (3, 833^1^80)
    print("Trial primality and pair parity", outcomes)


def budget():
    width = 332_192_807+28
    c = width.bit_length()
    d = (width*(3*width-1)//2).bit_length()
    target_bits = (c+1)*width+1+d
    gates = (6*c+11)*width+4*c+d+3
    monomial_log = width.bit_count()*(width-1)
    assert (target_bits, gates, monomial_log) == (9_965_785_109, 61_455_674_652, 4_982_892_510)
    print("Index bits", target_bits, "gate upper bound", gates,
          "log2 lower bound on explicit terms", monomial_log)


def main():
    for width in range(3, 14):
        check_short_rows(width)
    for width in (3, 4):
        check_packed(width)
    check_expansion()
    check_readout()
    budget()


if __name__ == "__main__":
    main()
