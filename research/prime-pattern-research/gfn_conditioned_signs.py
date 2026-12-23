"""Fixed-sign stress test on a prespecified sample of 40-bit GFN survivors."""

from contextlib import redirect_stdout
from hashlib import sha256

from flint import arb, ctx, fmpz
from gmpy2 import jacobi
import numpy as np

from gfn_progression_marks import POPULATION, census, negatives, packed
from gfn_size_conditioning import INVENTORY, NEIGHBORS, local_moments
from gfn_survival_product import totient
from structure import progression_primes


ROWS = 24_576
SCALE = 1 << 40
SEED = 202612210531


def sample(positions):
    """Return integer sufficient statistics for the weighted sign exposures."""
    ks = np.array(positions, dtype="<u8")
    rng = np.random.Generator(np.random.PCG64(SEED))
    indices = rng.integers(0, POPULATION, size=ROWS, dtype="<u4")
    with redirect_stdout(None):
        live = census()
    rows = live[indices]
    del live
    weights = SCALE//ks
    planes = [packed((weights >> i) & 1) for i in range(int(weights.max()).bit_length())]
    baseline = packed((ks & 1) == 0)
    masks = {2: 0}
    data = []
    for row, d in enumerate(rows.tolist()):
        matches = baseline
        for prime, exponent in fmpz(d).factor():
            if exponent % 2:
                p = int(prime)
                if p not in masks:
                    masks[p] = negatives(p, ks)
                matches ^= masks[p]
        weighted = sum((bits & matches).bit_count() << i for i, bits in enumerate(planes))
        if row in (0, ROWS-1):
            literal = 0
            for j, k in enumerate(positions):
                match = jacobi(d, (k << 24)+1) == 1-2*(k & 1)
                assert match == bool((matches >> j) & 1)
                if match:
                    literal += SCALE//k
            assert literal == weighted
        else:
            j = row % len(positions)
            k = positions[j]
            assert (jacobi(d, (k << 24)+1) == 1-2*(k & 1)) == bool((matches >> j) & 1)
        data.append(weighted)
    for name, array in (("k", ks), ("ranks", indices), ("D", rows),
                        ("weights", np.array(data, dtype="<u8"))):
        print(name, sha256(array.tobytes()).hexdigest())
    result = sum(data), sum(x*x for x in data), min(data), max(data)
    print("Integer sum, sum squares, minimum, maximum", result)
    print("Distinct prime masks including two, direct checks", len(masks), 2*len(ks)+ROWS-2)
    return result


def covariance(positions):
    """Integrate each possible two-row minor gcd before taking a support maximum."""
    unit = 10**24
    ks = np.array(positions, dtype="<u8")
    weights = np.array([(unit+k*k-1)//(k*k) for k in positions], dtype="<u8")
    assert len(ks)*int(weights.max()) < 1 << 64
    multiples = [0, 0]+[int(weights[ks % d == 0].sum())*totient(d) for d in range(2, 154)]
    table = [sum(multiples[d] for d in range(2, g+1) if g % d == 0) for g in range(154)]
    small = sum(count*table[g] for g, count in enumerate(NEIGHBORS, 2))
    # Maximum tuple counts and minor bounds from the original shift-four strip.
    bounds = ((84, 153), (229, 95), (374, 76), (363, 44), (224, 27))
    maxima = [max(range(16, stop+1), key=table.__getitem__) for _, stop in bounds]
    large = max((bound[0]-1)*table[g] for bound, g in zip(bounds, maxima, strict=True))
    print("Gcd maxima, small, common-support, combined", maxima, small, large, small+large)
    assert small+large <= 5503556136405813893836
    return arb(small+large)/unit


def stress(positions, measured):
    h, second = local_moments(positions)
    off = covariance(positions)
    old = 34912*4*second
    total, squares, low, high = measured
    mean = arb(total)/(ROWS*SCALE)
    delta = mean-h
    moment = arb(squares)/(ROWS*SCALE*SCALE)-2*h*mean+h*h
    remainder = arb(len(positions))/SCALE+2*second*positions[0]/(positions[0]-1)
    assert max(abs(arb(low)/SCALE-h), abs(arb(high)/SCALE-h))+remainder < arb(".01")
    print("Sample deviation, squared deviation, rounding and log remainder",
          float(delta), float(moment), float(remainder))
    bound = arb(".000075")
    for intensity in (".206", ".99", "1", "1.006533", "1.007247", "1.01"):
        a = arb(intensity)
        center = (-a*h).exp()
        lower, upper = center-bound, center+bound
        assert 9*(1-upper) < 1 and 9*(lower-(-a*(2*h+remainder)).exp()) < 1
        # Tangent plus second-derivative bound for exp(-a x), x >= 0.
        shift = -a*center*delta
        lo = shift-a*remainder
        hi = shift+a*a*moment/2
        square = 2*a*a*moment+2*(a*remainder+bound)**2
        assert 9*(a*arb(".01")+bound) < arb(".1")
        logs = [ROWS*(9*(bound+x)-81*square/arb("1.8")) for x in (lo, -hi)]
        print("Intensity, two lower log bets", intensity, *(float(y) for y in logs))
        assert min(logs) > arb(100000).log()
        if intensity == "1":
            assert POPULATION*lower < INVENTORY < POPULATION*upper
            continue
        gap = (POPULATION*lower-INVENTORY if a < 1 else INVENTORY-POPULATION*upper)
        assert gap > 0
        tails = []
        for penalty in (old, off):
            variance = POPULATION*((1-lower**2)/2+penalty)
            if a < 1:
                tail = variance/(variance+gap*gap)
            else:
                step = POPULATION*a/positions[0]
                tail = (-gap**2/(2*(variance+step*gap/3))).exp()
            tails.append(tail+arb(".00012"))
        print("Gap, integrated variance, old and new tails including samples",
              float(gap), float(variance), *(float(tail) for tail in tails))
        if intensity in (".99", "1.007247"):
            assert tails[-1] < arb(".05")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable census, sign and variance checks")
    with ctx.workprec(160):
        ks = [q >> 24 for q in progression_primes(1 << 24, 1 << 44) if q > 1 << 40]
        assert (len(ks), ks[0], ks[-1]) == (66689, 65548, 1048560)
        stress(ks, sample(ks))
