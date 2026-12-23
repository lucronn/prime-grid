"""Poisson copies and one folded Gaussian grid for multiple theta addresses."""

from collections import Counter
from math import factorial
from random import Random

from flint import acb, arb, ctx

from prime_norm_window_heat import Row, count_signed, packet, select, word
from prime_norm_window_turns import H, positive, proof, trial


def theta(s):
    return acb(0).modular_theta(1j*s/arb.pi())[2]**2


def grid_identity():
    pi = arb.pi()
    beta = arb(1)/4
    counts = count_signed(512)
    checked = 0
    worst = 0.
    for m, q in ((5, 4), (13, 3), (37, 2)):
        j = q*m
        scale = arb(j).exp()*factorial(j)/(q*arb(j)**j)
        for period in (arb(23)/4, arb(73).sqrt(), arb(12), arb(50)):
            total = arb(0)
            below = int(period.floor().unique_fmpz())
            cutoff = 8*below*q
            for k in range(cutoff+1):
                s = acb(beta, 2*pi*k/period)
                term = theta(s)*scale*(1-s/q)**(-j-1)/period
                total += term.real*(1 if not k else 2)
            allowance = (2*(1+(pi/beta).sqrt())**2*scale/period
                         *(q*period/(2*pi*cutoff))**(j+1)*cutoff/j)
            direct = arb(0)
            base = arb(0)
            for n, hits in enumerate(counts):
                if not hits:
                    continue
                for shift in range(-n//below-1, (8*m+100)//below+2):
                    point = n+period*shift
                    if point <= 0 or point > 8*m+100:
                        continue
                    term = hits*(beta*period*shift-q*(point-m)).exp()*(point/m)**j
                    direct += term
                    if not shift:
                        base += term
            residual = abs(total-direct)
            worst = max(worst, float(residual.upper()))
            assert residual < allowance+arb("1e-35")
            if period < m:
                assert direct-base > .25
            checked += 1
    print("vertical grids", checked, "peak finite residual", worst)


def folded_table():
    """Collect the common factor for all thirteen addresses on the toy line."""
    count = 13
    start = 541
    step = 1512
    period = count*step
    beta = 90*arb(2).log()/period
    pi = arb.pi()
    folded = [acb(0) for _ in range(count)]
    unfolded = acb(0)
    for k in range(period//2+1):
        s = acb(beta, 2*pi*k/period)
        # The folded weight uses the exact spatial Fourier series, including h≠0.
        window = (-1j*s/(2*pi)).modular_theta(acb(0, 128/pi))[2]
        factor = theta(s)*window*(s*start).exp()/period
        folded[k % count] += factor
        if k and 2*k < period:
            folded[-k % count] += factor.conjugate()
        if k == period//4:
            for h in range(-64, 65):
                unfolded += (((s+acb(0, 2*pi*h))**2)/512).exp()
            assert abs(unfolded*(2*pi).sqrt()/16-window) < arb(2)**-180
    # Bound all h≠0 and all higher translates h=0 for one site.
    other = (1+(pi/beta).sqrt())**2*2**90*6*arb(-128).exp()
    higher = 8*arb(period).sqrt()*4*arb(2)**-90
    assert (other+higher)*11*2**54 < arb(2)**-16
    return start, step, folded, beta


def selectors():
    stats = Counter()
    start, step, folded, beta = folded_table()
    count = len(folded)
    roots = [(acb(2*k)/count).exp_pi_i() for k in range(count)]
    growth = (beta*step).exp()
    rng = Random(379322)
    answers = [positive(start+step*k, 4) for k in range(count)]

    def build(degree):
        length = 2**degree-1
        stride = rng.randrange(1, 3) if length > 1 else 1
        first = rng.randrange(count-(length-1)*stride)
        return Row(first, stride, degree)

    for _ in range(96):
        rows = [build(d) for d in (3, 2, 1)]
        exact = sum(w*answers[i] for i, w in word(rows, 6))
        total = acb(0)
        for k, root in enumerate(roots):
            power = growth*root
            total += folded[k]*packet(rows, 6, lambda n: power**(-n))
        assert total.imag.contains(0)
        value = (total.real+arb(0, arb(2)**-16)).unique_fmpz()
        assert value is not None and value == 8*exact
        selected, index = select(rows, int(value)//8, 6)
        flags = []
        for row in rows:
            location = flag = hits = 0
            for k in range(row.width):
                multiplicity = answers[row.start+k*row.step]
                hits += multiplicity
                if multiplicity % 2:
                    flag ^= 1
                    location ^= k+1
            assert hits < 64
            flags.append((flag, location))
        chosen = next((i for i, (odd, _) in enumerate(flags) if odd), 2)
        pos = flags[chosen][1]
        assert selected == chosen
        assert index == (rows[chosen].start+(pos-1)*rows[chosen].step if pos else None)
        stats["row "+str(chosen+1)] += 1
        if index is None:
            stats["empty"] += 1
        else:
            n = start+step*index
            result = proof(n, 3)
            assert result == trial(n)
            stats["pass" if result else "reject"] += 1
    print("one grid", len(folded)*step, "indices", len(folded), dict(stats))


def doubling():
    bounds = []
    bad = 0
    for exponent in (3, 7, 15, 31, 63):
        beta = arb(2)**-exponent
        for denominator in (1, 2, 3, 5, 7, 8, 13):
            for numerator in range(1, denominator+1):
                for offset in (0, 1, 6):
                    t = arb.pi()*numerator/denominator+offset*beta
                    values = [abs(theta(acb(beta, d*t)))*beta.sqrt() for d in (1, 2)]
                    assert any(x > arb(1)/4 for x in values)
                    bounds.append(max(map(float, values)))
                    bad += int(values[0] < arb(1)/4)
    print("doubling cases", len(bounds), "first small", bad, "minimum max", min(bounds))
    assert bad > 0
    # The analogous pointwise statement for real parts fails near the cusp.
    beta = arb(2)**-180
    for d in (1, 2):
        t = d*arb(2)**-120
        assert abs(theta(acb(beta, t)).real)*beta.sqrt() < arb(2)**-26


def physical():
    gap = 4_210_802
    assert H == 332_192_840
    assert arb(gap)**2/(4*8192) > (2*H+100)*arb(2).log()
    assert arb(gap)**2/(2*64**2) > 8*H*arb(2).log()
    # For P≤2^2000 take up to 2^50000 steps on the known circle.
    assert 50000+2001 < (H-30)//2
    assert 10000+2001+100 < 50000
    # Count simultaneous returns of six phases on t up to 2^-32.
    assert 2000-36-6*36-2 > 67
    assert (H-30)//2-36-6*36-20 > 1000


if __name__ == "__main__":
    with ctx.workprec(220):
        grid_identity()
        selectors()
        doubling()
        physical()
