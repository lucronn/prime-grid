"""Information in the first addressed lift, using short true transfer jets."""
from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, determinant, graph
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply, square
from quadratic_line_radius_strip_singular_grid_cmslope import eigenpair, mult, power, scaled_table, translate


def ord_z(v):
    return (v & -v).bit_length()-1


def loss(n, t):
    return t*(2*n-1-t)


def delay(j):
    return (j & -j) if j % 3 == 0 else 0


def row_shift(n, j):
    k = n-j
    return j+delay(j)-k*(k-1)


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            k = row.bit_length()-1
            if k not in pivots:
                pivots[k] = row
                break
            row ^= pivots[k]
    return len(pivots)


def product(roots, n, mask, tilts):
    # Characteristic product of finitely many true conjugate pairs.
    coeffs = [1]+[0]*n
    for t, (a, b) in enumerate(roots):
        norm, imag = mult((a, b), (a ^ b, b), mask)
        assert imag == 0
        scalar = tilts[t] if t < len(tilts) else 1
        one = (multiply(b, scalar, mask) << (2*t+1)) & mask
        two = (multiply(norm, square(scalar, mask), mask) << (4*t+2)) & mask
        for j in reversed(range(1, n+1)):
            coeffs[j] ^= multiply(one, coeffs[j-1], mask)
            if j >= 2:
                coeffs[j] ^= multiply(two, coeffs[j-2], mask)
    return coeffs


def linear(n, roots, precision):
    rows = []
    mask = (1 << precision)-1
    for k in range(1, n):
        j = n-k
        row = []
        for t in range(n):
            value = power(roots[t], j, 32)[1]
            assert ord_z(value) == delay(j)
            offset = j*(2*t+1)-loss(n, t)-row_shift(n, j)
            entry = (value << offset if offset >= 0 else value >> -offset) & mask
            assert (entry & 1) == (t in (k-1, k))
            row.append(entry)
        rows.append(row)

    def residual(h):
        values = []
        for row in rows:
            val = 0
            for x, y in zip(h, row):
                val ^= multiply(x, y, mask)
            values.append(val)
        return values

    h = [1]+[0]*(n-1)
    assert residual(h)[0] & 1
    for digit in range(precision):
        carry = 0
        for k, x in enumerate(residual(h), 1):
            carry ^= (x >> digit) & 1
            h[k] ^= carry << digit
    assert not any(residual(h))
    return h


def nonlinear(roots):
    n, start, bits = 5, 31, 16
    mask = (1 << (start+4+bits))-1
    plain = product(roots[:n], n, mask, [])

    def residual(h):
        tilts = [1 ^ (v << (start-loss(n, t))) for t, v in enumerate(h)]
        changed = product(roots[:n], n, mask, tilts)
        diff = [a ^ b for a, b in zip(plain, changed)]
        for j in range(1, n+1):
            for k in range(1, j):
                diff[j] ^= multiply(plain[k], diff[j-k], mask)
        result = []
        for j in reversed(range(1, n)):
            drop = start+row_shift(n, j)
            assert not diff[j] % (1 << drop)
            result.append((diff[j] >> drop) & ((1 << bits)-1))
        return result, diff[n]

    bad, _ = residual(linear(n, roots, bits))
    assert bad[2] and ord_z(bad[2]) == 13
    h = [1]+[0]*(n-1)
    for digit in range(bits):
        row, _ = residual(h)
        carry = 0
        for k, x in enumerate(row, 1):
            carry ^= (x >> digit) & 1
            h[k] ^= carry << digit
    last, change = residual(h)
    assert not any(last) and ord_z(change) == start+n
    print("Nonlinear correction, missed relative degree, first changed n-column digit",
          h, ord_z(bad[2]), ord_z(change))


def rays(n, roots, walks):
    # Use twelve relative response digits. The period separates free classes.
    precision = 12
    period = 1 << (n*(n+1)).bit_length()
    residues = [x*pow(n, -1, period) % period for x in range(n)]
    assert len(set(residues)) == n
    assert min(residues[1:]) > n and max(residues) < period-n
    assert all(min((x-y) % period, (y-x) % period) > n
               for i, x in enumerate(residues) for y in residues[:i])
    assert 2*min(residues[1:]) > precision
    h = linear(n, roots, precision)
    assert all(x & 1 for x in h)
    mask = (1 << precision)-1
    basis = []
    for x, position in enumerate(residues):
        if x:
            # V_{x/n} Y^x = Tr(gamma_{x/n}^n). The first 12 unit
            # digits at exponent position are determined modulo 16.
            response = power(roots[position % 16], n, precision)[1]
        else:
            response = 0
            for t in range(n):
                value = power(roots[t], n, precision)[1]
                response ^= multiply(value, h[t], mask) << (2*n*t-loss(n, t))
        assert response & 1
        basis.extend(((response << j) & mask) << (precision*x) for j in range(precision))
    assert rank(basis) == precision*n

    word = 0
    for i, gamma in enumerate(roots):
        if (2*i+1)*n >= 32:
            break
        word ^= power(gamma, n, 32)[1] << ((2*i+1)*n)
    assert translate(word & ((1 << 32)-1)) == walks[n]

    # A first nonzero digit followed by six higher bits, with folding.
    block = 1 << (3*n).bit_length()
    width = 128*block
    start = width//2
    assert start-loss(n, n-1) > 4*period
    rows = []
    for high in range(1, 128, 2):
        shift = translate(1 << (-high % 64))
        rows.append(shift)
    assert rows[:32] == rows[32:] and rank(rows[:32]) == 32
    print("Length, class period, relative rank, address rank over all rays",
          n, period, rank(basis), n*rank(rows))


def actual(n, roots, control, walks, earlier):
    mask = (1 << 32)-1
    proper = 0
    for j in range(1, n):
        proper ^= multiply(control[j], translate(walks[n-j]), mask)
    assert translate(proper ^ control[n]) == walks[n]
    assert earlier[n] == (walks[n] & 65535) ^ (walks[n] >> 16)
    ones = changes = 0
    for x in range(n):
        xi = x*pow(n, -1, 32) % 32
        series = 0
        j = 0
        while n+2*x+2*n*j < 32:
            residue = (xi+j) % 32
            bits = power(roots[residue % 16], n, 32)[1]
            if residue >= 16:
                bits ^= bits << 16
            series ^= bits << (n+2*x+2*n*j)
            j += 1
        high = translate(series & mask)
        low = translate(series & 65535)
        if x == 0:
            assert high == walks[n] and low == earlier[n]
        for r in range(32):
            old = (low >> (r % 16)) & 1
            fresh = (high >> (r % 16)) & 1
            bit = (high >> r) & 1
            assert bit == fresh ^ ((r // 16)*old)
            ones += bit
            changes += bit != ((r // 16)*old)
    print("True slots, ones, omitted new bit, omitted final column",
          32*n, ones, changes, translate(control[n]).bit_count())


if __name__ == "__main__":
    table = scaled_table(64, 32)
    roots = [eigenpair(i, 32, table) for i in range(16)]
    cone = graph(4)
    walks = closed_walks(cone, 13)
    earlier = closed_walks(graph(3), 13)
    control = [translate(x) for x in determinant(cone)]
    assert product(roots, 16, (1 << 32)-1, []) == control
    assert ord_z(control[1]) == 1
    assert product(roots, 1, (1 << 32)-1, [257]*16)[1] == multiply(257, control[1], (1 << 32)-1)
    for n in (5, 7, 11, 13):
        rays(n, roots, walks)
        actual(n, roots, control, walks, earlier)
    nonlinear(roots)
