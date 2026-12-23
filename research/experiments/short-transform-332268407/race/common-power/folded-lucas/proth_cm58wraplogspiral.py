"""Decode the first isolated prime from one complex Dirichlet logarithm."""

from math import comb, factorial, gcd
from statistics import median
from time import process_time

from flint import acb, arb, ctx, fmpz, fmpz_poly

from proth_cm58wraplogroot import BUCKET, EXPONENT, WIDE, prefix_counts, wide_mask
from proth_cm58wraplogtrace import unit_grid
from proth_cm58wrapkernel import proth

POWER = 20
PITCH = 94_000
BLOCKS = 2280
STOP = BLOCKS*BUCKET
S = acb(POWER, PITCH)


def decode(moment, shift):
    """Use the radius for the winding number and the angle for the final index."""
    coarse = -abs(moment).log()/POWER
    # Rotate left-half-plane balls away from the argument's branch cut.
    phase = -(-moment).arg()-arb.pi() if moment.real < 0 else -moment.arg()
    period = 2*arb.pi()
    revolutions = ((PITCH*coarse-phase)/period + arb(1)/2).floor().unique_fmpz()
    y = (phase + period*revolutions)/PITCH
    index = y.exp()-shift
    return int((index+arb(1)/2).floor().unique_fmpz()), float(index)


def character_sum(m, table):
    """Reference using four signed DFTs and ball logarithms, no prime labels."""
    q = 1 << m
    total = acb(0)
    for a in (1, -1):
        for b in (1, -1):
            row = [(table[0][0][j]-int(j == 0)) + a*table[0][1][j]
                   + b*(table[1][0][j] + a*table[1][1][j]) for j in range(q//4)]
            total += b*sum(value.log1p() for value in acb.dft(row))
    return (acb(3*q)**S)*total/q


def pack(rows, width, cutoff):
    """Index 2L*j+k holds the integer mantissa at scale j, cyclic index k."""
    length = len(rows[0])
    cells = []
    for tag, row in enumerate(rows):
        for k, z in enumerate(row):
            for axis, part in enumerate((z.real, z.imag)):
                if part.is_zero():
                    continue
                value, exp = part.mid().man_exp()
                leading = value.bit_length()+int(exp)
                if leading < -cutoff:
                    continue
                slot = leading//width
                unit = slot*width-ctx.prec
                assert int(exp) >= unit
                cells.append((2*tag+axis, slot, k, value << (int(exp)-unit)))
    if not cells:
        return None
    start, stop = min(c[1] for c in cells), max(c[1] for c in cells)
    columns = [[0]*((2*(stop-start)+1)*length) for _ in range(4)]
    for axis, slot, k, value in cells:
        columns[axis][2*(slot-start)*length+k] = value
    return list(map(fmpz_poly, columns)), start, stop


def cyclic_square(rows, width, cutoff, shift):
    """Exact grouped convolutions of integer mantissas, rounding only across scales."""
    length = len(rows[0])
    output = [[acb(0)]*length for _ in range(2)]
    packed = pack(rows, width, cutoff)
    if packed is None:
        return output
    (real, imag, tagged_real, tagged_imag), start, stop = packed
    # Undo the sign transform over integers. Rounding either sign separately
    # can leak an identity-sized rounding error into the much smaller tag.
    x, y = real+tagged_real, imag+tagged_imag
    plus = (x+y)*(x-y), 2*x*y
    x, y = real-tagged_real, imag-tagged_imag
    minus = (x+y)*(x-y), 2*x*y
    for tag, sign in enumerate((1, -1)):
        a, b = (lhs+sign*rhs for lhs, rhs in zip(plus, minus))
        for slot in range(2*start, 2*stop+1):
            offset = 2*(slot-2*start)*length
            scale = arb(2)**(slot*width-2*ctx.prec-1)
            for j in range(length):
                i = offset+j
                u, v = a[i]+a[i+length], b[i]+b[i+length]
                if not u and not v:
                    continue
                term = acb(u, v)*scale
                k = (j+shift) % length
                output[tag][k] = (output[tag][k]+term).mid()
    return output


def compressed(m, table):
    """Keep a single coefficient via shrinking norm products on the dyadic group."""
    q = 1 << m
    width, cutoff = m, 24*m+400
    for t in range(1, m):
        if t == 1:
            even = [row[0] for row in table]
            odd = [row[1] for row in table]
        else:
            even = [row[::2] for row in table]
            odd = [row[1::2] for row in table]
        pos = cyclic_square(even, width, cutoff, 0)
        neg = cyclic_square(odd, width, cutoff, int(t > 1))
        table = [[(u-v).mid() for u, v in zip(left, right)] for left, right in zip(pos, neg)]
    return table[1][0]*(acb(3*q)**S)/(q//2)


def direct_pairs(m, cutoff, radius):
    """Check the finite log directly by enumerating its ordered products."""
    d = 3 << m
    bound = d*radius
    small = factorial(cutoff)
    atoms = [n for n in range(5, d, 2) if gcd(n, small) == 1]
    mass = acb(0)
    stack = [(1, 0)]
    while stack:
        n, depth = stack.pop()
        if n % d == 1+(2 << m):
            term = (acb(d)/n)**S / depth
            mass += term if depth % 2 else -term
        for a in atoms:
            if a*n >= bound:
                break
            stack.append((n*a, depth+1))
    return mass


def inputs(m, size):
    """Prepare complex weights with the current ball working precision."""
    q, d = 1 << m, 3 << m
    small = factorial(size)
    weights = {a: (acb(a)**(-S)).mid() for a in range(1, d, 2) if gcd(a, small) == 1}
    table = [[[weights.get(n, acb(0)) for n in row] for row in plane]
             for plane in unit_grid(q).tolist()]
    ns = [1+(2+3*i)*q for i in range(size)]
    correction = sum((acb(d)/n)**S for n in ns[1:] if gcd(n, small) == 1)
    return table, ns, correction


def trial(m, size):
    d = 3 << m
    with ctx.workprec(POWER*(m+size.bit_length()+6)+100):
        before = process_time()
        table, ns, correction = inputs(m, size)
        built = process_time()
        independent = character_sum(m, table)
        transformed = process_time()
        shift = arb(ns[0])/d
        reference, _ = decode(independent+correction, shift)
        if m <= 11:
            short = direct_pairs(m, size, 4*size)
            assert abs(short-independent)*arb(size)**POWER < arb("1e-8")
        flags = [bool(fmpz(n).is_prime()) for n in ns]
        assert flags == [bool(proth(n)) for n in ns]
        first = flags.index(True)
        later = flags.index(True, first+1)
        scale = (arb(ns[first])/d)**POWER
        with ctx.workprec(96):
            start = process_time()
            small_table, _, small_correction = inputs(m, size)
            prepared = process_time()
            approx = compressed(m, small_table)
            folded = process_time()
            raw = character_sum(m, small_table)
            found, where = decode(approx+small_correction, shift)
        assert found == reference
        discrepancy = abs(approx-independent)*scale
        assert discrepancy < arb("1e-8")
        print("Relative to leading weight, 96-bit DFT midpoint vs packed error",
              float(abs(raw.mid()-independent)*scale), float(discrepancy))
        packed_setup = prepared-start
        direct = []
        for _ in range(7):
            start = process_time()
            for __ in range(100):
                assert next(i for i, n in enumerate(ns) if proth(n)) == first
            direct.append((process_time()-start)/100)
        print("m, size, actual, next, spiral, offset", m, size, first, later, found, where-first)
        print("CPU ms high input, DFT, 96-bit input, packed, Proth",
              *(round(t*1000, 5) for t in (built-before, transformed-built,
                                         packed_setup, folded-prepared, median(direct))))
        return found == first


def errors():
    """Absolute error in units of the first weight, including all unseen indices."""
    q = arb(2)**EXPONENT
    d = 3*q
    r = arb(513)/512
    f = (arb(1)/WIDE)**(POWER-1)/(POWER-1)
    single = arb(1)/WIDE**POWER + f
    far = (d**4 / 8)*(arb(STOP)/d)**POWER
    tail = (1+arb(POWER).zeta())*single*arb(STOP)**POWER + far
    competitor = (arb(5)/4)*(arb(2)/3)**POWER
    allowance = arb(2)**-24
    error = tail+competitor+allowance
    angle = error.asin()
    winding = -PITCH*(1-error).log()/POWER+angle
    index = STOP*((angle/PITCH).exp()-1)
    assert winding < arb.pi() and index < arb("0.48")
    assert -(2-arb.pi()**2/9).log() < arb(1)/8
    assert 12*q*(3*STOP/q)**POWER < arb(2)**-2000
    print("Competitors, tail, error, winding, index bound",
          *(float(v) for v in (competitor, tail, error, winding, index)))
    p = EXPONENT+(EXPONENT+511)//512+277000
    growth = arb(513)*512/(2*arb(2).log()**2)
    assert growth < 274000
    assert r*EXPONENT + POWER*30+275000 < p-1000
    assert q*d**(POWER-r)*arb(2)**(-24*EXPONENT+4) < arb(2)**(-p)
    assert (2*q)**(1-r)*512*513 < arb(2)**-600000
    print("Working mantissa, bin width, sufficient bits for unscaled mean", p, EXPONENT,
          POWER*EXPONENT+POWER*30+24)
    return error


def probability():
    """Joint-event bound on the original 28-bit trial mask."""
    raw = wide_mask(False)
    counts, clean = prefix_counts(raw)
    lo, hi = arb(149)/10**9, arb(151)/10**9
    tails = [arb(0)]*len(counts)
    for b in range(len(counts)-2, 0, -1):
        tails[b] = counts[b+1]-counts[b]+tails[b+1]*(arb(b)/(b+1))**POWER
    total = arb(0)
    for b in range(1, BLOCKS+1):
        end = (3*b+1)//2
        n = counts[end]-1
        x = hi*n
        lower, upper = x**12/factorial(12), x**11/factorial(11)
        for j in (2, 4, 6, 8, 10):
            lower += x**j*comb(j+1, 2)/(factorial(j)*(WIDE-j-2))
        for j in (1, 3, 5, 7, 9):
            upper += x**j*comb(j+3, 2)/(factorial(j)*(WIDE-j-4))
        loss = 16*(hi*tails[end])**2/5
        difference = (1-loss)*(1-hi)**n - lower - loss*upper
        assert 0 < difference < 1 and loss < 1
        total += lo*(clean[b]-clean[b-1])*difference
    print("Eligible first, stopping index, model lower bound", clean[BLOCKS], STOP, total.str(12))
    assert total > arb(1)/2


def stress(error):
    shift = arb(2)/3
    stress_indices = (1, 2, 10, 123, 1 << 14, 1 << 20, STOP//2, STOP-2, STOP-1)
    upper = 0
    for i in stress_indices:
        first = (acb(i+shift))**(-S)
        for j in range(128):
            noise = acb(arb(j)/64).exp_pi_i()*error
            found, where = decode(first*(1+noise), shift)
            assert found == i
            upper = max(upper, abs(where-i))
    i = 115_359
    first = acb(i+shift)**(-S)
    cut = acb(first.real, arb(0, arb(2)**-125)*abs(first))
    assert abs(cut-first) < error*abs(first) and decode(cut, shift)[0] == i
    print("Boundary perturbations and largest observed error", 128*len(stress_indices), upper)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 192
    error = errors()
    probability()
    stress(error)
    results = [trial(m, size) for m, size in ((7, 16), (9, 32), (11, 64), (13, 128))]
    print("Recovered first", sum(results), len(results))

