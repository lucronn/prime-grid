"""Operand traffic for Euler prime screens on admissible affine draws."""
from collections import Counter
from fractions import Fraction
from math import comb, gcd, lcm, log2, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mat

from grid_order_new_theta36_chunks import BITS_PER_YEAR
from grid_parallel_regroup import shortest
from grid_reciprocal_flat import ANY_ROWS, HEIGHT, MIN_W, N, T, TRIALS, star_loss

Y = 150_000_000
RAW = TRIALS*T
MAX_LABELS = ANY_ROWS*T
INDEPENDENT = 4_759_883
ORDER_BITS = 7_000_000
UNIQUE_BITS = N-20_000
SHIFT = 1 << 20


def smooth_tail(bits, threshold, tilt):
    """Bound twice the reciprocal sum of large divisors supported in (Y,2^bits]."""
    left = arb(Y).log()
    right = bits*arb(2).log()
    t = arb(tilt)
    delta = t/right
    assert 0 < delta < arb("0.03") and 0 < t < 5
    slope = 1+arb("0.05")/left**2
    assert Y >= 122_568_683 and slope < arb("1.00015")
    # Integrate exp(u)/u, extending each positive-degree term to zero.
    integral = (right/left).log()
    term = arb(1)
    for j in range(1, 61):
        term *= t/j
        integral += term/j
    integral += 2*term*t/61**2
    first = slope*((delta*left).exp()/left+integral)
    high = ((2*delta-1)*left).exp()/(1-2*delta)
    assert (1-delta)*left > arb(2).log()
    return 2*(first+high-t*threshold/bits).exp()


def bounds():
    two = arb(2)
    assert RAW == 250_000_000 and MAX_LABELS == 4_785_000
    assert MIN_W == 221_243_946 and 35*INDEPENDENT < RAW
    assert HEIGHT == N+44
    bits = 2*ORDER_BITS+1024
    small_order = RAW*(smooth_tail(bits, MIN_W-bits, "4.1") +
                       two**(2*ORDER_BITS)*(two**-bits+two**(-MIN_W)))
    small_part = RAW*smooth_tail(160, N-UNIQUE_BITS, "3")
    duplicate = comb(TRIALS, 2)/two**63
    # Shared offsets allow two possible differences per pair. Independent
    # draws need just one fixed preceding label, with a screening charge.
    per_pair = HEIGHT*(two**-160+two**(-MIN_W))
    shared = 2*comb(RAW, 2)*per_pair
    independent = 35*comb(INDEPENDENT, 2)*per_pair
    assert independent < shared < two**-73 and small_part < two**-490
    failure = small_order+small_part+duplicate+shared
    print("Small order, smooth part, repeated offset, shared large prime, combined",
          *(v.str(12) for v in (small_order, small_part, duplicate, shared, failure)))
    assert failure < arb("0.000228")
    # Even a two-year run has each terminal fraction below 2^68 charged bits.
    assert 2*BITS_PER_YEAR < 2**68
    ratio = (2*arb(MAX_LABELS)*HEIGHT).log()/two.log()
    scale = 1-arb(SHIFT+1)/UNIQUE_BITS
    charged = scale*UNIQUE_BITS*(ORDER_BITS-70)/(2*ratio)
    capacity = BITS_PER_YEAR/charged
    print("Bits per terminal, capacity, years independent and shared",
          *(v.str(13) for v in (charged, capacity, INDEPENDENT/capacity, MAX_LABELS/capacity)))
    limit = int(capacity.floor().unique_fmpz())
    assert limit == 3_587_387 and 717*T < limit < 718*T
    # Candidate order is fixed independently of label values and intermediate residues.
    upper = arb("33.53087395218")*(1+two**-58)/(N*two.log())
    single = 1-(1-upper)**limit+failure+two**-41
    mixed = 1-(1-arb("0.00073"))**718+star_loss(ANY_ROWS, 1)+failure+two**-38
    assert single < arb("0.4084") and mixed < arb("0.4084")
    print("One-year success ceilings independent and shared", single.str(13), mixed.str(13))


def width(x):
    return max(abs(x.numerator), x.denominator).bit_length()


def pivots(matrix):
    reduced, _, rank = matrix.rref()
    return [next(j for j in range(matrix.ncols()) if reduced[i, j]) for i in range(rank)]


def check_minor(values, answer, exponent, n):
    """Verify both determinant cases on the small prime-screen controls."""
    coordinates = []
    for value in [*values, Fraction(2), answer]:
        vector = Counter()
        for part, sign in ((abs(value.numerator), 1), (value.denominator, -1)):
            for p, k in fmpz(part).factor():
                vector[int(p)] += sign*int(k)
        coordinates.append(vector)
    support = sorted(set().union(*coordinates))
    matrix = fmpz_mat([[column[p] for column in coordinates] for p in support])
    chosen = pivots(matrix)
    base = len(values)
    rows = pivots(matrix.transpose())
    assert base+1 not in chosen

    def minor(columns):
        return abs(int(fmpz_mat([[matrix[i, j] for j in columns] for i in rows]).det()))

    determinant = minor(chosen)
    assert determinant
    upper = prod(2*width(values[j]) for j in chosen if j < base)
    if base in chosen:
        assert minor(chosen[:-1]+[base+1]) == determinant*exponent
        assert determinant*exponent <= upper*2*width(answer)
        return "independent"
    assert determinant <= upper
    assert pow(2, determinant, n) in (1, n-1)
    return "dependent"


def direct(n):
    """Standalone shortest-fraction binary chain with one input read per square."""
    value = Fraction(2)
    bits = gates = 0
    for digit in bin(n//2)[3:]:
        raw = value*value*(1 << int(digit))
        residue = raw.numerator*pow(raw.denominator, -1, n) % n
        out = Fraction(*shortest(residue, n))
        bits += width(value)+width(out)
        gates += 1
        value = out
    assert (value.numerator-value.denominator*pow(2, n//2, n)) % n == 0
    return bits, gates


def reduced():
    """Reuse a signed common power across rows of three, then change representatives."""
    tally = Counter()
    wheel = 30
    for q in (11, 13, 17, 19, 23, 29, 31):
        for c in range(0, wheel, 2):
            if gcd(1+q*c, wheel) != 1:
                continue
            labels = [1+q*(c+wheel*d) for d in range(1, 4)]
            modulus = lcm(*labels)
            assert modulus == prod(labels)
            common = []

            def gate(raw, target, log, inputs, shift=0):
                value = raw.numerator*pow(raw.denominator, -1, target) % target
                out = Fraction(*shortest(value, target))
                delta = out/raw
                cost = width(out)+sum(map(width, set(inputs)))
                allowance = 2*cost+abs(shift)+1
                assert (delta.numerator-delta.denominator) % target == 0
                assert width(delta) <= allowance
                if delta != 1:
                    assert allowance >= log2(target)
                    log.append(delta)
                tally["gates"] += 1
                tally["charged"] += cost
                return out

            def power(exponent):
                if not exponent:
                    return Fraction(1)
                value = Fraction(2)
                for digit in bin(exponent)[3:]:
                    value = gate(value*value*(1 << int(digit)), modulus, common,
                                 [value], int(digit))
                return value

            unit = power(q*(wheel//2))
            backward = c > wheel//2
            start = power(q*(wheel-c)//2 if backward else q*c//2)
            state = unit
            for i, n in enumerate(labels):
                if i or backward:
                    state = gate(state*unit, modulus, common, [state, unit])
                local = list(common)
                raw = state/start if backward else state*start
                result = gate(raw, n, local, [state, start])
                exponent = (n-1)//2
                expected = pow(2, exponent, n)
                assert (result.numerator-expected*result.denominator) % n == 0
                prime = bool(fmpz(n).is_prime())
                euler = expected == (1 if n % 8 in (1, 7) else n-1)
                assert not prime or euler
                bits, gates = direct(n)
                tally["single bits"] += bits
                tally["single gates"] += gates
                tally["prime"] += prime
                tally["passes"] += euler
                tally["subtractions"] += backward
                tally[check_minor(local, result, exponent, n)] += 1
                tally["labels"] += 1
    assert tally["dependent"] and tally["independent"] and tally["subtractions"]
    print("Shared and projected controls", dict(tally))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start_time = process_time()
    bounds()
    reduced()
    print("CPU seconds", round(process_time()-start_time, 3))
