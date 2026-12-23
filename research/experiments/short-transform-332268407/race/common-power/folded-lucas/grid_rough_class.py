"""Exact rough-label cutoffs for power-of-two classes and biased root sampling."""
from math import isqrt, prod

from flint import arb, ctx, fmpz

from grid_affine_root_mass import BITS, FAILURE, LEAVES, N, TWO, prime_windows
from grid_circle_certified import verify
from grid_rough_draw import harmonic
from grid_strip_holdout import small_primes


LOW = 1_350_000
BLOCK = 34_000_000
ORDER = 128
CROSSINGS = {
    (1, False): (93_159_591, 96_878_845),
    (2, False): (54_604_780, 58_686_867),
    (4, False): (16_624_408, 19_325_895),
    (2, True): (15_810_344, 17_199_558),
    (4, True): (1_377_554, 1_647_098),
}


def errors():
    prime_windows()
    top = BITS * LEAVES
    assert 5 * BLOCK < N and N + 1 < 247 * LOW
    counts = [(BLOCK-1)//(LOW << j) + 1 for j in range(5)]
    assert LOW << 4 < BLOCK < LOW << 5 and sum(counts) == 52
    assert 3 * (BITS - 1) * LEAVES > N + 1
    # BMOR on the lift to 2^20. Any real conductor divides 8.
    radius = arb("9.645908801")
    height = LOW * TWO.log()
    assert height > 500 * arb(10).log() and height > 4*radius*(20*TWO.log())**2
    t = (height/radius).sqrt()
    fixed = (arb("1.4579")*TWO**20*t*(-t).exp()
             + arb("1.001")*TWO**20*(-height/2).exp()
             + arb("1.012")*(-40*height/(arb(8).sqrt()*arb(8).log()**2)).exp())
    assert fixed < TWO**-400
    assert 2 * 4**40 < 2**135 and (N + 3)**2 < 2**58 and top + 1 < 2**27
    assert 4 * (2 + (N + 2) * TWO.log()) < TWO**30
    alpha = arb("0.85")
    mean = TWO**257 * (TWO**(-alpha * (BITS - 1))
                       + 2 * TWO**((1 - alpha) * top - BLOCK // 2)
                       + TWO**((2 - alpha) * top + 1 - arb(N) / 2))
    assert mean < TWO**-177
    cases = 20 * 9 * 53
    assert FAILURE + cases * mean * TWO**86 < TWO**-70
    assert 16 * (1 + BLOCK * TWO.log()) < TWO**29
    assert TWO**56 * (N+1) * TWO.log() * (TWO**-LOW + TWO**(top+4-N//2)) < TWO**-200
    assert 53 * TWO**-86 * 4 * (N+1) * TWO.log() < TWO**-50
    assert 4 * TWO**-110 * TWO**29 < TWO**-77
    assert 247 * TWO**-390 * 2**246 < TWO**-130
    print("Mean bilinear error, total risk", mean.str(10),
          (FAILURE + cases * mean * TWO**86).str(10))


def evaluate(coefficients, x):
    value = coefficients[-1]
    for coefficient in reversed(coefficients[:-1]):
        value = coefficient + x * value
    return value + arb(0, TWO**-ORDER)


def table(divisor, stop):
    """Taylor coefficients at successive half-integers for v H'(v)=H(v-1)/divisor."""
    result = [[arb(1)] + [arb(0)] * ORDER for _ in range(2)]
    value = arb(1)
    for j in range(2, stop):
        a = arb(j) / 2
        row = [value]
        for n in range(ORDER):
            row.append((result[j-2][n] / divisor - n * row[-1]) / (a * (n+1)))
        result.append(row)
        value = evaluate(row, arb("0.5"))
    return result


def thresholds():
    for (divisor, odd_only), cutoffs in CROSSINGS.items():
        stop = 2 * (N+1) // (cutoffs[0] - 1)
        pieces = table(divisor, stop)
        negative = table(-divisor, stop) if odd_only else None

        def mass(v):
            j = int((2 * v).floor().unique_fmpz())
            assert v.log()/divisor < arb("1.9")
            ans = evaluate(pieces[j], v - arb(j) / 2)
            if negative is not None:
                ans = (ans + evaluate(negative[j], v - arb(j)/2)) / 2
            if divisor == 1:
                assert abs(ans - harmonic(v)) < TWO**-110
            return ans

        for target, crossing in zip((arb("0.50"), arb("0.52")), cutoffs, strict=True):
            for b in (crossing - 1, crossing):
                assert LOW <= b < N // 3
                low = 1 / (mass(arb(N+1)/b - 1) + TWO**-44) - TWO**-60
                high = 1 / (mass(arb(N)/b - 1) - TWO**-44) + TWO**-60
                if b == crossing:
                    assert low > target
                else:
                    assert high < target
                print("Inverse density, odd-only, bits, success", divisor, odd_only, b,
                      low.str(16), high.str(16))


def check_residue_filter(x, q):
    """Compare visible label residues to the hidden condition on every divisor."""
    trial_primes = list(small_primes(isqrt(2 * x)))
    labels = {}
    for n in range(1 + ((x + q - 1) // q) * q, 2 * x + 1, q):
        if n % 8 not in (3, 5):
            continue
        remainder = n
        factors = []
        for p in trial_primes:
            if p * p > remainder:
                break
            while remainder % p == 0:
                factors.append(p)
                remainder //= p
        if remainder > 1:
            factors.append(remainder)
        assert prod(factors) == n
        labels[n] = factors

    primes = {n for n in labels if fmpz(n).is_prime()}
    assert (len(labels), len(primes)) == (917, 159)
    for modulus, count in ((8, 200), (16, 160), (32, 159), (128, 159)):
        kept = {n for n, factors in labels.items()
                if all((p - n) % modulus == 0 for p in factors)}
        assert primes <= kept and len(kept) == count
        assert all((len(labels[n]) - 1) % (modulus // 4) == 0 for n in kept)
        print("Residue modulus, primes, composites", modulus, len(primes), len(kept - primes))
    assert kept == primes and (1 << 29) > N + 1


def reduced():
    """Generate class-restricted labels directly, in nondecreasing prime order."""
    x = 1 << 19
    factors = (11, 13)
    q = prod(factors)
    assert 2*x < q**3
    check_residue_filter(x, q)
    primes = list(small_primes(2*x))
    for m, residue in ((4, 1), (8, 1), (4, 3), (8, 3), (8, 5), (8, 7)):
        allowed = [p for p in primes if p % m == residue and p > 4]
        labels = {}

        def extend(n, start, distinct, least):
            if n > x and (n-1) % q == 0 and n % m == residue:
                assert n not in labels
                labels[n] = (least, distinct)
            for i in range(start, len(allowed)):
                p = allowed[i]
                if n*p > 2*x:
                    break
                extend(n*p, i, distinct + (n % p != 0), least or p)

        extend(1, 0, 0, 0)
        start = 1 + ((x+q-1)//q)*q
        actual = {n for n in range(start, 2*x+1, q)
                  if n % m == residue and fmpz(n).is_prime()}
        proofs = {n for n in labels if any(verify(n, factors, a) for a in range(2, 16))}
        assert actual == proofs
        for b in (2, 4, 6):
            selected = [r for p, r in labels.values() if p > 1 << b]
            biased = sum((m//2)**(r-1) for r in selected) if residue == 1 else None
            print("Toy m, class, b, primes, labels, relative root weight", m, residue, b,
                  len(actual), len(selected), biased)


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    errors()
    thresholds()
    reduced()
