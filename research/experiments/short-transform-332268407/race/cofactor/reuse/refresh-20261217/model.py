"""Price the number of bits in each factor, allowing products wider than the cap."""

from array import array
import json
from math import ceil, exp, expm1, fsum, isqrt, log, log1p

from catalogue import HERE, capacity, catalogue, require


L = capacity.MIN_LOG
C = exp(capacity.GAMMA)
GRID = 8192
END = 10


def controls():
    """Compare exhaustive complement selection with maximal smooth removal."""
    prime = [n >= 2 and all(n % d for d in range(2, isqrt(n)+1)) for n in range(2048)]
    cases = pooled = individual = 0
    for limit in (2, 4, 8, 16, 32):
        smooth = [False, True]
        for n in range(2, len(prime)):
            smooth.append(any(n % d == 0 and smooth[n//d] for d in range(2, min(n, limit)+1)))
        for n in range(limit**2+1, len(prime), 2):
            if prime[n]:
                continue
            # Demand a prime complement larger than the maximum individual divisor.
            options = [n//f for f in range(2, n//(limit+1)+1)
                       if smooth[f] and n % f == 0 and prime[n//f]]
            remainder = n
            for d in range(2, limit+1):
                while remainder % d == 0:
                    remainder //= d
            require(options == ([remainder] if prime[remainder] else []), "smooth removal")
            cases += 1
            individual += bool(options)
            pooled += bool(options) and n//remainder <= limit
    require(individual > pooled, "missing product-width counterexample")
    return {"cases": cases, "product_successes": pooled, "individual_successes": individual}


def dickman(grid):
    """Integrate rho and its CDF using both ends of each mesh interval."""
    h = 1/grid
    rho = array("d", [1.0])*(grid+1)
    cdf = array("d", (i*h/C for i in range(grid+1)))
    for i in range(grid, END*grid):
        start = rho[i-grid]/i
        stop = rho[i-grid+1]/(i+1)
        rho.append(rho[i]-(start+stop)/2)
        cdf.append(cdf[i]+h*(rho[i]+rho[i+1])/(2*C))
    require(abs(rho[2*grid]-(1-log(2))) < h*h, "rho(2) failed")
    require(abs(cdf[2*grid]-(3-2*log(2))/C) < 2*h*h, "CDF(2) failed")
    require(abs(cdf[-1]-1) < 1e-6, "tail control failed")
    return rho, cdf


class Distribution:
    def __init__(self):
        self.rho, self.cdf = dickman(GRID)
        rho2, cdf2 = dickman(2*GRID)
        self.mesh_error = max(max(abs(x-values[2*i]) for i, x in enumerate(coarse))
                              for coarse, values in ((self.rho, rho2), (self.cdf, cdf2)))
        require(self.mesh_error < 1e-7, "mesh refinement failed")
        self.hlo, self.hhi = capacity.harmonic_envelope(capacity.MAX_BITS/70)

    def mass(self, y, delta):
        """Interval for 0 < removed bits / B <= y under the planning model."""
        if y < delta:
            return 0.0, 0.0
        if y <= 1:
            u = y*capacity.GRID/delta
            return (delta*(self.hlo[int(u)]-1), delta*(self.hhi[ceil(u)]-1))
        # Coupling to a Dickman variable. The analytic error is <=13 delta^2.
        # Add a numerical margin for mesh integration and interpolation.
        if y >= END:
            return max(0.0, self.cdf[-1]-delta-5e-6), 1-delta
        i = int(y*GRID)
        fraction = y*GRID-i
        probability = self.cdf[i]*(1-fraction)+self.cdf[i+1]*fraction
        density = (self.rho[i]*(1-fraction)+self.rho[i+1]*fraction)/C
        center = probability+delta*density-delta
        width = 13*delta**2+5e-6
        return max(0.0, center-width), min(1-delta, center+width)

    def individual(self, p, b, bits):
        """Allow all products of factors of width <= bits within the digit limit."""
        delta = b/bits
        low, _ = self.mass((p-1-L)/bits, delta)
        _, high = self.mass((p-L)/bits, delta)
        scale = C*bits/(1-C*b/p)
        # E[removed bits] = bits-b. Bound the reciprocal of remaining size.
        correction = min(bits-b, max(0.0, p-L)*high)/L
        return (scale*low/p, scale*(high+correction)/(p-1))

    def product(self, p, b, bits):
        """Original cap on total width, using the earlier approximation log2 M = p."""
        cap = min(bits, p-L)
        if cap <= b:
            return 0.0, 0.0
        u = cap/b*capacity.GRID
        scale = C*b/(1-C*b/p)
        return ((self.hlo[int(u)]-1)*scale/p,
                (self.hhi[ceil(u)]-1)*scale/max(L, p-1-cap))


def discrete_cdf(grid, minimum, maximum, length):
    """Unnormalized cumulative compound Poisson weights with jump intensity 1/j."""
    totals = array("d", [1.0])*minimum
    for k in range(minimum, length*grid+1):
        subtotal = totals[k-minimum]
        if k > maximum:
            subtotal -= totals[k-maximum-1]
        totals.append(totals[-1]+subtotal/k)
    return totals


def check_distribution(dist):
    # Independent envelope by gridding the jump sizes and intensities together.
    grid = 16_384
    cases = 0
    for divisor in (8, 16, 32, 64, 128, 256, 512, 1024):
        delta = 1/divisor
        left = grid//divisor
        lower = discrete_cdf(grid, left+1, grid, 8)
        upper = discrete_cdf(grid, left, grid-1, 8)
        for i in range(1, 65):
            y = i/8
            k = i*grid//8
            lo, hi = dist.mass(y, delta)
            require(lo <= delta*(upper[k]-1)+1e-12 and
                    hi >= delta*(lower[k]-1)-1e-12, "disjoint probability envelopes")
            cases += 1
    return cases


def model(rows, rule):
    def probability(bits):
        low = high = 0.0
        for p, b in rows:
            lo, hi = rule(p, b, bits)
            require(0 <= lo <= hi < 1, "bad per-parent estimate")
            low += log1p(-lo)
            high += log1p(-hi)
        return -expm1(low), -expm1(high)

    def half(index):
        left, right = 256, capacity.MAX_BITS
        require(probability(right)[index] >= 0.5, "extend the search range")
        while right-left > 1:
            mid = (left+right)//2
            if probability(mid)[index] >= 0.5:
                right = mid
            else:
                left = mid
        require(probability(left)[index] < .5 <= probability(right)[index], "threshold")
        return right

    return probability, half


def results():
    stats, depths, groups = catalogue()
    dist = Distribution()
    checks = check_distribution(dist)
    _, old_prp, old_depths = capacity.parents()
    old = json.loads((HERE.parent/"capacity.json").read_bytes())["first_half_bits"]
    _, all_old = model(sorted(old_depths.items()), dist.product)
    _, prp_old = model(sorted((p, b) for p, b in old_depths.items() if p in old_prp),
                       dist.product)
    reproduced = [all_old(1), all_old(0), prp_old(1)]
    require(reproduced == [old["tf_only_upper"], old["tf_only_lower"],
                           old["tf_only_prp_upper"]], "prior cutoff mismatch")
    forecasts = {}
    for key, parents in groups.items():
        rows = sorted((p, depths[p]) for p in parents)
        probability, half = model(rows, dist.individual)
        low, high = half(1), half(0)
        product_at, _ = model(rows, dist.product)
        same_limit = product_at(high)
        individual_at = probability(high)
        require(same_limit[1] < individual_at[0], "no modeled improvement at this width")
        mean_bits = fsum(high-b for _, b in rows)
        forecasts[key] = {
            "per_factor_crossings_bits": [low, high],
            "at_high_individual": individual_at,
            "at_high_product": same_limit,
            "at_4096_individual": probability(4096),
            "expected_total_removed_bits": mean_bits,
            "illustrative_two_updates_per_bit_days": mean_bits*2*0.006690/86400,
        }
    return {"catalogue": stats, "small_controls": controls(),
            "legacy_thresholds_reproduced": reproduced,
            "independent_distribution_checks": checks, "mesh_difference": dist.mesh_error,
            "forecasts": forecasts}


if __name__ == "__main__":
    print(json.dumps(results(), indent=2))
