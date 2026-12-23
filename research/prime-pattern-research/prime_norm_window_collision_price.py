"""Pair overlap for 22 free binary answers on the guarded prime draw."""

from cmath import exp, pi
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, comb, factorial, gcd, isqrt, perm, prod


S = Q(17569, 10**6)
P = S / 131072
V_LO = Q(3240017066179, 10**14)
V_HI = Q(3240017180909, 10**14)
LOG2_LO = Q(693147180559945, 10**15)
LOG2_HI = Q(693147180559946, 10**15)
THRESHOLDS = {4: 5170, 5: 4640, 6: 4260, 7: 3960, 8: 3710}


def upper(value, digits=12):
    scale = 10**digits
    whole, fraction = divmod(-(-value*scale // 1), scale)
    return f"{whole}.{fraction:0{digits}d}"


def binomial_tail(cut):
    return sum(comb(56, j)*S**j*(1-S)**(56-j)*(j-1)*Q(j-cut, cut)
               for j in range(cut+1, 57))


TAILS = {k: binomial_tail(k) for k in (2, 3, 4)}


def dimensions(limit):
    patterns = sum(comb(131072, i) for i in range(1, limit+1))
    bits = patterns.bit_length()
    modes = 2*bits+48
    assert 56*patterns*2**(bits+42)+1 < 2**modes
    return bits, modes, modes+22


def check_sieve(limit):
    bits, modes, a = dimensions(limit)
    n, m = 32768, 1160
    threshold = THRESHOLDS[limit]
    low = Q(24986, 1000*a)
    high = Q(2501, 100*a)
    z = a*LOG2_LO
    assert low < 1/(V_HI*Q(1782, 1000)*(a*LOG2_HI+1/(2*z)))
    assert high > 1/(V_LO*Q(1781, 1000)*(z-1/(2*z)))
    assert low > Q(1, 16)
    assert perm(n, m)*high**m*2**(modes+21) < perm(threshold, m)
    assert (2*m*3*Q(272, 100)) < 20000
    assert 3*Q(272, 100)*16 < 256
    assert 20000*(a+11)+16 < 7000000
    assert modes+6 < 1280//3-30-28-8
    assert 256*a+10000 < 100000
    print("sieve", limit, bits, modes, a, threshold)


def pooled_checks():
    # All larger primes causing collisions are charged to the first pool.
    gap_sum = Q(3*65535*332192809, 45*2**45)
    early = (1-gap_sum)/(V_HI*Q(1782, 1000)*(45*LOG2_HI+1/(90*LOG2_LO)))
    assert early > Q(53, 100)
    rho = Q(9767, 100000)
    assert rho > 1/(V_LO*Q(1781, 1000)*(256*LOG2_LO-1/(512*LOG2_LO)))
    z, floor = Q(4, 25), Q(53, 100)
    mgf = 1+floor*((1+z*rho/floor)**4-1)
    assert mgf < Q(106533, 100000)
    # Use fixed-point upper rounding at each squaring.
    scale = 10**40
    top = scale*106533//100000
    for _ in range(15):
        top = (top*top+scale-1)//scale
    assert top*2**256 < comb(15200, 2100)*z**2100*scale
    assert Q(272, 100)*4893/20000 < Q(2, 3)
    assert Q(2, 3)**20000 * 11**2100 < Q(1, 2**4000)
    assert 131072 < 11*(15200-2100)
    assert 20000*(256+12)+16 < 7000000
    print("pooled", "early > .53",
          "mgf <", upper(mgf), "survival tail < 2^-255")


def pooled_miniature():
    stats = Counter()
    n, z = 3, Q(1, 4)
    for primes in [(5, 7, 13, 23), (5, 11, 13, 29)]:
        labels = [i+delta for delta in (0, 6, 12, 18) for i in range(n)]
        early = [p for p in primes if len({x % p for x in labels}) < len(labels)]
        late = [p for p in primes if p not in early]
        assert early and late
        b = prod(Q(p-1, p) for p in early)
        c = prod(Q(p-1, p) for p in late)
        full_period = prod(primes)
        prefix = [sum(gcd(x+t, prod(early)) == 1 for t in labels)
                  for x in range(prod(early))]
        moment_sum = [0]*(len(labels)+1)
        for x in range(full_period):
            count = sum(gcd(x+t, full_period) == 1 for t in labels)
            for k in range(count+1):
                moment_sum[k] += comb(count, k)
            stats["CRT points"] += 1
        power = sum((1+z*c)**v for v in prefix)/len(prefix)
        cap = (1+b*((1+z*c)**4-1))**n
        assert power <= cap
        for k, total in enumerate(moment_sum):
            actual = Q(total, prod(primes))
            relaxed = c**k*sum(comb(h, k) for h in prefix)/len(prefix)
            assert actual <= relaxed and relaxed*z**k <= power
            stats["moments"] += 1
        for p in early:
            for x, y in combinations(labels, 2):
                if (x-y) % p == 0:
                    assert Q(p-1, p) > Q(p-1, p)**2
                    stats["false independence"] += 1
    assert stats["false independence"]
    print("pooled controls", dict(stats))


def charge(limit, edge, cut=3, pooled=False):
    _, _, a = dimensions(limit)
    hidden = 172942849-edge
    level = (hidden-256*a-10000)//2
    rho_floor = Q(24986, 1000*a)
    kappa = (THRESHOLDS[limit]+1)/(32768*P*V_LO*rho_floor*level*LOG2_LO)
    if pooled:
        assert limit == 6
        kappa = 15205/(S*V_LO*rho_floor*level*LOG2_LO)
    price = 32*S
    lost = 56*Q(12052, 1000)*S*S/(limit*(limit+1))
    x = price-lost
    assert 2*x > kappa*S
    collision = (x*x-kappa*S*x)/2-880*S/2**21
    trim = Q(1, 2**17)+Q(1, 2**100)
    bound = price-2*collision/cut+TAILS[cut]+trim
    return kappa, bound


def physical():
    print("tails", {k: upper(tail) for k, tail in TAILS.items()})
    pooled_checks()
    for limit, pooled in [(j, False) for j in THRESHOLDS]+[(6, True)]:
        if not pooled:
            check_sieve(limit)

        def evaluate(edge):
            return charge(limit, edge, pooled=pooled)

        checks = []
        for edge in (0, 10000000, 25000000, 61979578):
            kappa, bound = evaluate(edge)
            checks.append((edge, upper(kappa, 8), upper(bound)))
        left, right = 0, 61979578
        assert evaluate(left)[1] < Q(1, 2) <= evaluate(right)[1]
        while right-left > 1:
            middle = (left+right)//2
            if evaluate(middle)[1] < Q(1, 2):
                left = middle
            else:
                right = middle
        print("pooled coverage" if pooled else "coverage", limit, checks, "boundary", left,
              upper(evaluate(left)[1], 14), upper(evaluate(right)[1], 14))
    print("breakpoints", {k: upper(charge(6, 0, k)[1]) for k in TAILS})


def character(phase):
    return exp(2j*pi*(phase % 1))


def dft(values):
    n = len(values)
    return [sum(x*character(-k*j/n) for j, x in enumerate(values))/n for k in range(n)]


def bonferroni(count, degree):
    return sum((-1)**j*comb(count, j) for j in range(degree+1))


def sieve_controls():
    stats = Counter()
    small = (3, 5, 7)
    rough = (11, 13)
    u, v = prod(small), prod(rough)
    g = 1+Q(1, 10)+Q(1, 12)
    wheel = [bonferroni(sum(x % p == 0 for p in small), 2) for x in range(u)]
    square = []
    for x in range(v):
        value = 1+sum(Q(1-p*(x % p == 0), p-1) for p in rough)
        square.append((value/g)**2)
    assert sum(square)/v == 1/g
    coeff = dft(wheel)
    high = dft([float(t-1/g) for t in square])
    support = []
    for i, j in product(range(u), range(1, v)):
        q_small, q_rough = u//gcd(i, u), v//gcd(j, v)
        phase = (i*v+j*u) % (u*v)
        assert u*v//gcd(phase, u*v) == q_small*q_rough
        assert q_rough > 7
        omega = sum(q_rough % p == 0 for p in rough)
        phi = prod(p-1 for p in rough if q_rough % p == 0)
        weight = coeff[i]*high[j]
        assert abs(weight) < 16*3**omega/(g*phi*q_small)
        support.append((phase, weight))
        stats["rough frequencies"] += 1
    for offset, step, size in [(1, 2, 13), (5, 17, 21)]:
        values = [float(wheel[x % u]*(square[x % v]-1/g))
                  for x in range(offset, offset+step*size, step)]
        for k, original in enumerate(dft(values)):
            total, wrong = 0j, 0j
            for phase, weight in support:
                delta = (phase*step*size-k*u*v) % (size*u*v)
                ratio = delta/(size*u*v)
                kernel = ((1-character(size*ratio))/(size*(1-character(ratio)))
                          if delta else 1)
                term = weight*character(phase*offset/(u*v))
                total += term*kernel
                wrong += term*(delta == 0)
            assert abs(original-total) < 1e-9
            stats["finite coefficients"] += 1
            stats["period control"] += abs(original-wrong) > 1e-8
    for size in (u, u+9, 2*u-1):
        for slot_count in (2, 3):
            slots = range(slot_count)
            counts = [sum(gcd(x+i, u) == 1 for i in slots) for x in range(size)]
            for order in range(1, slot_count+1):
                direct = sum(perm(t, order) for t in counts)
                via_tuples = 0
                for chosen in combinations(slots, order):
                    total = 0
                    for x in range(size):
                        hits = sum(any((x+i) % p == 0 for i in chosen) for p in small)
                        assert (hits == 0) <= bonferroni(hits, 2)
                        stats["strict overcounts"] += bonferroni(hits, 2) > (hits == 0)
                        total += hits == 0
                    if size == u:
                        assert total == prod(p-order for p in small)
                        assert Q(total, u) <= Q(prod(p-1 for p in small), u)**order
                    via_tuples += factorial(order)*total
                assert via_tuples == direct
                stats["factorial moments"] += 1
    assert stats["strict overcounts"] and stats["period control"]
    print("sieve controls", dict(stats))

def pattern_data(sites, limit):
    atoms = {}
    for pos, mask in enumerate(sites):
        if 0 < mask.bit_count() <= limit:
            atoms.setdefault(mask, set()).add(pos)
    size = len(sites)
    spectrum = {}
    for mask, positions in atoms.items():
        scale = (size/len(positions))**0.5
        spectrum[mask] = dft([scale*(i in positions) for i in range(size)])
    leverage = [sum(abs(row[k])**2 for row in spectrum.values()) for k in range(size)]
    assert abs(sum(leverage)-len(atoms)) < 1e-9
    rows = []
    for choice in range(8):
        selected = [int(bool(mask & choice)) for mask in sites]
        low = [hit*int(mask.bit_count() <= limit) for mask, hit in zip(sites, selected)]
        rows.append((selected, low, dft(low)))
    return atoms, spectrum, leverage, rows


def selection_controls():
    sites = [[1, 3, 0, 4, 0, 2, 7, 0],
             [2, 0, 6, 0, 1, 5, 0, 0],
             [0, 7, 0, 3, 1, 4, 4, 0]]
    size = 8
    stats = Counter()
    for limit in (1, 2):
        panels = [pattern_data(row, limit) for row in sites]
        for threshold in (.3, .48):
            modes = {0} | {k for k in range(size) if max(row[2][k] for row in panels) > threshold}
            tail = set(range(size))-modes
            for left, right in combinations(panels, 2):
                norm_total = 0
                for d in range(size):
                    kernel = [character(d*k/size) for k in range(size)]
                    squared = sum(abs(sum(a[k].conjugate()*b[k]*kernel[k] for k in tail))**2
                                  for a in left[1].values() for b in right[1].values())
                    norm_total += squared
                    for (_, x, fx), (_, y, fy) in product(left[3], right[3]):
                        pair = sum(x[j]*y[(j+d) % size] for j in range(size))/size
                        main = sum(fx[k].conjugate()*fy[k]*kernel[k] for k in modes)
                        error = sum(fx[k].conjugate()*fy[k]*kernel[k] for k in tail)
                        assert abs(pair-main-error) < 1e-9
                        assert abs(error)**2 <= squared*sum(x)*sum(y)/size**2+1e-9
                        stats["pair tests"] += 1
                        stats["missing tail"] += abs(pair-main) > 1e-8
                        stats["missing wrap"] += pair != sum(x[j]*y[j+d] for j in range(size-d))/size
                expected = sum(left[2][k]*right[2][k] for k in tail)
                assert abs(norm_total/size-expected) < 1e-9
                assert expected <= threshold*len(right[0])+1e-9
                stats["tail energies"] += 1
        for d, e in product(range(size), repeat=2):
            best = 0
            for chosen in combinations(range(9), 4):
                lists = [sum(1 << (k % 3) for k in chosen if k//3 == i) for i in range(3)]
                values = [panels[i][3][lists[i]] for i in range(3)]
                total_low = sum(sum(row[1]) for row in values)
                high = sum(sum(row[0])-sum(row[1]) for row in values)
                actual, pairs, excess = 0, 0, 0
                for j in range(size):
                    indices = (j, (j+d) % size, (j+e) % size)
                    full = sum(sites[i][z] != 0 for i, z in enumerate(indices))
                    hits = sum(row[0][z] for row, z in zip(values, indices))
                    used = sum(row[1][z] for row, z in zip(values, indices))
                    raw = sum((sites[i][z] & lists[i]).bit_count() for i, z in enumerate(indices))
                    stats["double counts"] += raw > hits
                    pairs += comb(used, 2)
                    excess += max(0, full-2)*(full-1)
                    actual += hits > 0
                assert 2*actual <= 2*(total_low+high-pairs)+excess
                stats["omitted expensive patterns"] += 2*actual > 2*(total_low-pairs)+excess
                best = max(best, actual)
                stats["lists"] += 1
            stats["adaptive optima"] += 1
            stats["max coverage sum"] += best
    for n in range(57):
        for active in range(n+1):
            for cut in TAILS:
                correction = (n-1)*max(0, n-cut)
                assert cut*(active > 0) <= cut*active-active*(active-1)+correction
                stats["occupancies"] += 1
    assert all(stats[name] for name in ("missing tail", "missing wrap", "double counts",
                                        "omitted expensive patterns"))
    print("selection", dict(stats))


def correction(n):
    return Q(n*max(n-2, 0), 3*(n+1))


def expanded(size, rate):
    """Coefficients of the symmetric multilinear expansion about a constant rate."""
    row = [correction(n) for n in range(size+1)]
    out = []
    while row:
        m = len(row)-1
        out.append(sum(comb(m, k)*rate**k*(1-rate)**(m-k)*a for k, a in enumerate(row)))
        row = [b-a for a, b in zip(row, row[1:])]
    return out


def sqrt_up(value):
    scale = 10**30
    return Q(isqrt(value.numerator*scale**2//value.denominator)+1, scale)


def corrected(pooled):
    k, k2 = (Q(713, 100), Q(715, 100)) if pooled else (Q(8), Q(81, 10))
    level = (172942849-61979600-256*256-10000)//2
    weight = S*V_LO*Q(24986, 256000)*level*LOG2_LO
    assert (15205 if pooled else 4*4261) < k*weight
    assert (15224 if pooled else 4*4266) < k2*weight
    assert 15199+11*Q(33, 16)+Q(1, 100) < 15224
    assert 4259+11*Q(17, 32)+Q(1, 100) < 4266
    c = expanded(55, S)
    a = 3*c[1]/2
    cap, cap2 = (k-1)*S*S, (k2-1)*S*S
    v = S*(1-S)
    assert v < 10*cap
    terms = [comb(56, j)*c[j]**2*cap*cap2*v**(j-2) for j in range(2, 56)]
    energy = 56*c[1]**2*cap+sum(terms)
    own = sum(j*tau for j, tau in enumerate(terms, 2))
    linear = c[0]+S*(k-2*a*(k-1))/3
    t = 32*S
    lost = 56*Q(12052, 1000)*S*S/42
    z = t-lost
    assert 0 < 1+linear-2*z/3 < 1
    price = t+linear*z-z*z/3+56*a*a*cap/3
    assert 56*t*55**2*Q(1, 2**135) < Q(1, 2**116)
    tail = 2*880*S/(3*2**21)+Q(1, 2**58)
    debit = sqrt_up(14*k*S*S*own)
    base = price+tail+debit+3*energy/4
    print("refined", "pooled" if pooled else "separate", "c0 c1", upper(c[0]), upper(c[1]),
          "energy", upper(energy), "own", upper(own), "debit", upper(debit), "base", upper(base))
    for adaptive in (False, True):
        def complete(edge):
            variance = Q(edge+2 if adaptive else 1, 2**(61979658-edge))
            return base+7340032*sqrt_up(variance)+Q(1, 2**100)

        start = 61979500 if adaptive else 61979578
        stop = 61979575 if adaptive else 61979600
        assert complete(start) < Q(1, 2) <= complete(stop)
        last = max(j for j in range(start, stop) if complete(j) < Q(1, 2))
        print("adaptive" if adaptive else "fixed", start, upper(complete(start)),
              last, upper(complete(last)), last+1, upper(complete(last+1)))


def product_checks():
    stats = Counter()
    # Four independent shifts, using fractional padding of each full union.
    cells = [(1, 3), (3, 3), (1, 2), (3, 0)]
    n = 4
    rate = Q(7, 8)
    length = len(cells)
    fillings = []
    spectra = []
    atoms = []
    for pair in cells:
        labels = [sum(1 << i for i, j in enumerate(pair) if x in (i, j))
                  for x in range(n)]
        mass = Q(sum(bool(v) for v in labels), n)
        assert mass <= rate < 1
        fill = (rate-mass)/(1-mass)
        padded = [1 if v else fill for v in labels]
        fillings.append(padded)
        spectra.append(dft([float(x-rate) for x in padded]))
        atoms.append(labels)
    c = expanded(length-1, rate)
    for values in product((Q(0), Q(1, 3), Q(1)), repeat=length-1):
        direct = sum(correction(sum(bits))*prod(p if bit else 1-p for bit, p in zip(bits, values))
                     for bits in product((0, 1), repeat=length-1))
        formula = sum(c[j]*sum(prod(values[i]-rate for i in subset)
                                for subset in combinations(range(length-1), j))
                      for j in range(length))
        assert direct == formula
        stats["Bernoulli"] += 1
    modes = {0, 1, 3}
    total = Counter()
    power = Counter()
    shifts = list(product(range(n), repeat=length))
    masks = list(combinations(range(2*length), 4))
    for group in (2, 3, 4):
        for freq in product(range(n), repeat=group):
            if sum(freq) % n in modes:
                power[group] += prod(abs(spectra[j][k])**2 for j, k in enumerate(freq))
        first = sorted((abs(x)**2 for x in spectra[0]), reverse=True)
        second = sorted((abs(x)**2 for x in spectra[1]), reverse=True)
        cap = sum(second[:len(modes)])
        count = ceil(len(modes)*sum(second)/cap-1e-12)
        assert power[group] <= sum(first[:count])*cap*float(rate*(1-rate))**(group-2)+1e-9
        stats["rearrangements"] += 1
    for shift in shifts:
        f = [[float(row[(x+u) % n]) for x in range(n)] for u, row in zip(shift, fillings)]
        h = [[v-float(rate) for v in row] for row in f]
        for group in (2, 3, 4):
            ft = dft([prod(row[x] for row in h[:group]) for x in range(n)])
            total[group] += sum(abs(ft[k])**2 for k in modes)/len(shifts)
            stats["nonzero means"] += abs(ft[0]) > 1e-9
        joint = [0.0]*n
        leave = [[float(c[0])]*n for _ in range(length)]
        for order in range(1, length):
            for subset in combinations(range(length), order):
                for x in range(n):
                    term = float(c[order])*prod(h[i][x] for i in subset)
                    joint[x] += term
                    for i in range(length):
                        if i not in subset:
                            leave[i][x] += term
        hj = dft(joint)
        for i in range(length):
            for x in range(n):
                other = [f[j][x] for j in range(length) if j != i]
                assert abs(leave[i][x]-prod(other)/4) < 1e-9
                stats["own term"] += abs(leave[i][x]-float(c[0])-joint[x]) > 1e-9
        for mask in masks:
            active = [sum(1 << (v % 2) for v in mask if v//2 == i) for i in range(length)]
            g = [[int(bool(atoms[i][(x+shift[i]) % n] & active[i])) for x in range(n)]
                 for i in range(length)]
            counts = [sum(col) for col in zip(*g)]
            fg = dft(counts)
            z = .7
            lhs = sum(((fg[k].conjugate()*hj[k]).real-abs(fg[k])**2/3) for k in modes)
            rhs = z*z/3-2*z*fg[0].real/3+z*hj[0].real+.75*sum(abs(hj[k])**2 for k in modes)
            assert lhs <= rhs+1e-9
            stats["squares"] += 1
            for x, k in enumerate(counts):
                cost = sum(row[x]*value[x] for row, value in zip(g, leave))
                assert (k > 0) <= k-k*(k-1)/3+cost+1e-9
                stats["missing correction"] += (k > 0) > k-k*(k-1)/3+1e-9
                stats["charge checks"] += 1
    for group in (2, 3, 4):
        assert abs(total[group]-power[group]) < 1e-9
    assert stats["own term"] and stats["nonzero means"] and stats["missing correction"]
    print("centered controls", dict(stats))


if __name__ == "__main__":
    physical()
    pooled_miniature()
    sieve_controls()
    selection_controls()
    corrected(pooled=True)
    corrected(pooled=False)
    product_checks()
