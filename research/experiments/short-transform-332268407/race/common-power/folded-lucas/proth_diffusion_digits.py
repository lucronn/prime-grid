"""Sum every active normalized Artin-Hasse exponent, separated by residue."""

from hashlib import sha256
from math import factorial
from time import process_time

from flint import ctx, nmod_mat, nmod_poly

from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_ghost import binary_ah, units
from proth_eta import EXPONENT


def offset(k):
    return 3*k - 2*k.bit_count()


def basis(bits):
    """P_a(2n) = 2^a a! binom(n,a) has at least 2a-w(a) factors of two."""
    return [(k, a) for k in range(bits) for a in range(bits)
            if offset(k) + 2*a - a.bit_count() < bits]


def linear(poly, slope, constant):
    """Multiply by slope*t + constant in the falling polynomial basis."""
    result = [0]*(len(poly)+1)
    for a, value in enumerate(poly):
        result[a] += (constant + 2*a*slope)*value
        result[a+1] += slope*value
    return result


def transition(states, r, modulus):
    positions = {state: idx for idx, state in enumerate(states)}
    rows = []
    for k, a in states:
        row = [0]*len(states)
        initial = [1]
        for j in range(a):
            initial = linear(initial, 1, r-j)
        for h in range(states[-1][0]+1):
            i = 2*h + r - k
            if i < 0:
                continue
            poly = initial
            for j in range(i):
                poly = linear(poly, 2, 2*(r-k)-j)
            exponent = 2*i + 3*(k.bit_count()-h.bit_count()-r)
            twos = i - i.bit_count()
            shift = a + offset(k) - offset(h) + exponent - twos
            inv = pow(factorial(i) >> twos, -1, modulus)
            for j, coeff in enumerate(poly):
                if shift < 0:
                    coeff, remainder = divmod(coeff, 1 << -shift)
                    assert not remainder
                else:
                    coeff <<= shift
                if (h, j) in positions:
                    row[positions[h, j]] = coeff*inv % modulus
        if (k, a) != (0, 0):
            assert all(v % 2 == 0 for v in row)
        rows.append(row)
    assert rows[0][0] == 1
    return nmod_mat(rows, modulus)


class Transfer:
    def __init__(self, bits):
        self.bits = bits
        self.modulus = 1 << bits
        self.states = basis(bits)
        self.dim = len(self.states)
        self.digit = [transition(self.states, r, self.modulus) for r in (0, 1)]
        self.initial = nmod_mat(self.dim, 1, self.modulus)
        self.initial[0, 0] = 1
        limit = self.initial.transpose()
        for _ in range((bits+2)//5):
            limit = limit*self.digit[0]
        odd = limit*self.digit[1]
        # Divide by 1+2n, using (1+t)P_a = (1+2a)P_a + P_(a+1).
        self.output = nmod_mat(1, self.dim, self.modulus)
        for index, (_, a) in enumerate(self.states):
            prev = int(self.output[0, index-1]) if a else 0
            inverse = pow(1+2*a, -1, self.modulus)
            self.output[0, index] = (int(odd[0, index])-prev)*inverse % self.modulus

    def vector(self, n):
        value = self.initial
        for bit in bin(n)[2:]:
            value = self.digit[int(bit)]*value
        return value

    def weight(self, n):
        """Return L(2n+1)/(2n+1) modulo 2^bits."""
        return int((self.output*self.vector(n))[0, 0])

    def sequence(self, period, length):
        """Coefficient K uses the cutoff 29*2^(K-4). Valid for K>16."""
        zero = nmod_mat(self.dim, period, self.modulus)
        moves = []
        for bit in (0, 1):
            move = nmod_mat(period, period, self.modulus)
            for j in range(period):
                move[j, (2*j+bit) % period] = 1
            moves.append(move)

        def seed(n):
            position = nmod_mat(1, period, self.modulus)
            position[0, n % period] = 1
            return self.vector(n)*position

        start = seed(1)
        boundary = {}
        for n in range(16, 29):
            cost = 5 + 3*n.bit_count()
            boundary[cost] = boundary.get(cost, zero) + seed(n)

        history = [zero]*4
        one = self.weight(0)
        for c in range(length):
            current = self.digit[0]*history[-1]*moves[0] + self.digit[1]*history[0]*moves[1]
            if c >= 5:
                current += start
            if c in boundary:
                current += boundary[c]
            history = history[1:] + [current]
            row = self.output*current*moves[1]
            row[0, 1 % period] += one
            yield [int(row[0, j]) for j in range(period)]


def small_determinant(period, modulus):
    """det(I-x P0-x^4 P1), expanding one column at a time."""
    one = nmod_poly([1], modulus)
    x = nmod_poly([0, 1], modulus)
    partial = {0: one}
    for j in range(period):
        choices = [(j, one), (2*j % period, -x), ((2*j+1) % period, -(x**4))]
        next_row = {}
        for used, minor in partial.items():
            for i, term in choices:
                if (used >> i) & 1:
                    continue
                key = used | (1 << i)
                if (used >> i).bit_count() % 2:
                    term = -term
                next_row[key] = next_row.get(key, 0) + minor*term
        partial = next_row
    return partial[(1 << period)-1]


def extract(numerators, denominator, index, modulus):
    """Bostan–Mori for all numerators with a shared unit denominator."""
    def part(poly, parity):
        return nmod_poly(poly.coeffs()[parity::2], modulus)

    while index:
        reflected = nmod_poly([v if i % 2 == 0 else -v
                               for i, v in enumerate(denominator.coeffs())], modulus)
        numerators = [part(poly*reflected, index % 2) for poly in numerators]
        denominator = part(denominator*reflected, 0)
        index //= 2
    assert int(denominator[0]) == 1
    return [int(poly[0]) for poly in numerators]


def aggregate(transfer, period, index, check=False):
    modulus = transfer.modulus
    base = small_determinant(period, modulus)
    denominator = nmod_poly([1, -1], modulus)*base**transfer.bits
    degree_bound = (4*period+4)*transfer.bits + 17
    length = degree_bound + 1 + (100 if check else 0)
    rows = list(transfer.sequence(period, length))
    numerators = []
    for column in zip(*rows):
        product = nmod_poly(list(column), modulus)*denominator
        numerator = nmod_poly(product.coeffs()[:length], modulus)
        assert numerator.degree() <= degree_bound
        numerators.append(numerator)
    if check:
        for k in (23, degree_bound+1, length-1):
            assert extract(numerators, denominator, k, modulus) == rows[k]
    sums = extract(numerators, denominator, index, modulus)
    return sums, denominator.degree(), max(poly.degree() for poly in numerators)


def enumerate_active(k):
    """Direct lookup at small cutoffs, organized by the possible weight."""
    bound = 29 << (k-4)
    for weight in range(1, k+1):
        end = bound >> (3*(weight-1))
        if end < (1 << weight)-1:
            break
        if weight == 1:
            yield 1
            continue
        # Next integer with the same number of set bits above the fixed low one.
        high = (1 << (weight-1))-1
        while 2*high+1 <= end:
            yield 2*high+1
            lowest = high & -high
            upper = high+lowest
            high = upper | (((upper ^ high) >> 2) // lowest)


def folded(terms, bits):
    """Multiply E(T x^r)^power in F2[T,x]/(T^size,x^7-1)."""
    size = 1 << bits
    ah = list(monomials(binary_ah(size)))
    mask = (1 << size)-1
    acc = [1]+[0]*6
    for r, power in terms:
        for bit in monomials(power % size):
            atom = [0]*7
            for k in ah:
                j = k << bit
                if j >= size:
                    break
                atom[r*j % 7] |= 1 << j
            out = [0]*7
            for i, sub in enumerate(atom):
                for j, v in enumerate(acc):
                    out[(i+j) % 7] ^= multiply(sub, v, size)
            acc = out
    assert all(0 <= v <= mask for v in acc)
    return acc


def product_check(k, sums, bits):
    _, limit = units(bits)
    modulus = 1 << bits
    separate = [(d % 7, -limit(d)*pow(d, -1, modulus)) for d in enumerate_active(k)]
    joint = [(r, -value) for r, value in enumerate(sums)]
    assert folded(separate, bits) == folded(joint, bits)


def direct_checks(transfer):
    modulus = transfer.modulus
    _, limit = units(transfer.bits)
    values = []
    for n in range(2048):
        d = 2*n+1
        value = transfer.weight(n)
        assert value == limit(d)*pow(d, -1, modulus) % modulus
        values.append(value)
    if transfer.bits == 12:
        digest = sha256(b"".join(v.to_bytes(2, "little") for v in values)).hexdigest()
        assert digest == "ab097d783c5e26bb1e8e577447221efed9dd27d9fc69df5e9441bd289805d83e"

    sizes = []
    for k, row in enumerate(transfer.sequence(7, 22)):
        if k < 17:
            continue
        direct = [0]*7
        active = list(enumerate_active(k))
        for d in active:
            direct[d % 7] += limit(d)*pow(d, -1, modulus)
        assert [v % modulus for v in direct] == row
        product_check(k, row, 5)
        sizes.append(len(active))
    print("Checked 2,048 weights, active lists at K=17..21", sizes)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    direct_checks(Transfer(12))
    previous = None
    for bits in (4, 8, 12, 16):
        tick = process_time()
        model = Transfer(bits)
        sums, deg_q, deg_p = aggregate(model, 7, EXPONENT+1, check=True)
        elapsed = process_time()-tick
        total, _, _ = aggregate(model, 1, EXPONENT+1, check=True)
        assert sum(sums) % model.modulus == total[0]
        if previous is not None:
            assert [s % (1 << (bits-4)) for s in sums] == previous
        previous = sums
        print("bits, states, deg Q, max deg P, sums, CPU", bits, model.dim, deg_q, deg_p,
              sums, round(elapsed, 6), flush=True)
    tick = process_time()
    channels = folded([(r, -value) for r, value in enumerate(previous)], 10)
    print("Tagged degrees 0..1023, set coefficients by residue, CPU",
          [v.bit_count() for v in channels], round(process_time()-tick, 6))
    print("CPU seconds", round(process_time()-start, 5))
