"""Random Walsh measurements for cyclic panels of normalized Selberg scores."""

from collections import Counter
from math import gcd

import numpy as np
from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import PANEL_LEVEL, calendar, prime_density
from prime_norm_window_sampler_fft import exact_scores, progression, small_weights
from prime_norm_window_turns import ANCHOR_BITS, proof

WIDTH = 2**23
CAP = 128
SCALE = 2**24
ROWS = 896


def physical(rows):
    """Uniform conditional bounds. The query errors can depend on the sampled rows."""
    two = arb(2)
    level = PANEL_LEVEL*two.log()
    epsilon = (1+2*level)*two**(2*PANEL_LEVEL-ANCHOR_BITS+22)
    assert epsilon < two**-1950
    rho = prime_density(arb('.03247138845'))
    mean_energy = 1+(WIDTH-1)*(1+epsilon)/(arb('.03225094861')*level)
    # One surviving prime contributes 1 unit. Other final marks cost at least .98².
    # For any integer J>=1, 1/J >= (11-J)/30, with equality at J=5,6.
    cost = arb('.98')**2
    cutoff = 1+10*cost
    share = (10-(mean_energy-1)/cost)/30
    assert 0 < share and mean_energy < arb('5.363435')
    slope, center = arb('.036'), arb('.71')
    allowance = slope/100+arb(1)/SCALE
    # The evaluator may abort outside these bounds. This is impossible at T<=cutoff.
    assert (WIDTH*cutoff).sqrt()+arb(rows)/100 < 10000
    x = slope*(10000+center)
    assert (1+x+x*x/2).log() < 12
    assert 2*rows*12*SCALE < 2**63

    def tail(a, direction):
        second = cutoff+center**2-2*a*center
        bound = 1+direction*slope*(a-center)+slope**2*second/2
        return (allowance.exp()*bound)**rows

    miss = tail(arb(1), -1)
    small, large = arb('.002'), arb('.35')
    high_count = int((cutoff/large**2).floor().unique_fmpz())
    assert high_count == 86
    # F(a) = const*(A+B*a)^rows is increasing. F(a)/a² has only a minimum
    # on the positive axis, so the maximum on [small,large] is at an endpoint.
    assert rows > 2 and 1-slope*center > 0
    low = WIDTH*tail(small, 1)
    ends = [cutoff*tail(a, 1)/a**2 for a in (small, large)]
    overflow = (low+max(ends))/(CAP+1-high_count)
    assert 0 < miss+overflow < 1
    single = WIDTH*rho*share*(1-miss-overflow)
    loss = arb(LOSS.numerator)/LOSS.denominator+4*two**-105
    net = 1-(1-single)**4-loss
    print('rows, conditional energy, cutoff, share', rows, *map(float, (mean_energy, cutoff, share)))
    print('low count, endpoint bounds, overflow, miss, single, net',
          *map(float, (low, *ends, overflow, miss, single, net)))
    remaining = calendar(4, WIDTH, 2*ANCHOR_BITS+128+23*rows)
    print('seconds left per query inclusive', float(remaining/(4*(rows+CAP))))
    return net


def walsh(values):
    """Unnormalized Walsh transform in binary character order."""
    data = values.copy()
    assert len(data).bit_count() == 1
    step = 1
    while step < len(data):
        pairs = data.reshape(-1, 2*step)
        left, right = pairs[:, :step], pairs[:, step:]
        saved = left.copy()
        left += right
        right[:] = saved-right
        step *= 2
    return data


def psi(x):
    return np.sign(x)*np.log1p(abs(x)+x*x/2)


def quantize(y):
    return np.rint(SCALE*psi(.036*(y-.71))).astype(np.int64)


def decode(width, addresses, replies):
    """Each row contributes C(y)+sign*D(y). Keep both terms doubled until the end."""
    if not np.all(abs(replies) <= 10000):
        return None
    plus, minus = quantize(replies), quantize(-replies)
    coefficients = np.zeros(width, dtype=np.int64)
    np.add.at(coefficients, addresses, plus-minus)
    doubled = walsh(coefficients)+(plus+minus).sum()
    assert np.all(doubled % 2 == 0)
    return doubled//2


def majorant_checks():
    x = np.linspace(-361, 361, 72201)
    for direction in (-1, 1):
        ratio = np.exp(direction*psi(x))/(1+direction*x+x*x/2)
        assert ratio.max() < 1+2e-14
    assert np.all(abs(np.diff(psi(x))) <= np.diff(x)+1e-13)
    assert decode(1, np.array([0]), np.array([10001.])) is None
    print('two-sided exponential checks', 2*len(x))


def check_selection(statistic, numerator, peak, primes, stats):
    candidates = np.flatnonzero(statistic >= 0)
    if len(candidates) > CAP:
        stats['overflow'] += 1
        return np.array([], dtype=int)
    # Use exact hundredths in the recheck. Primes are at the inclusive boundary.
    scores = numerator[candidates]
    estimates = 100*scores+np.where(scores >= peak, -peak, peak)
    assert np.all(estimates[primes[candidates]] == 99*peak)
    marked = candidates[estimates >= 99*peak]
    assert np.all(100*numerator[marked] >= 98*peak)
    if not len(marked):
        stats['empty'] += 1
        return marked
    count = len(marked)
    energy = sum(int(x)**2 for x in numerator)
    hits = int(primes[marked].sum())
    if hits:
        assert 10000*(energy-peak**2) >= (count-1)*98**2*peak**2
        assert count*(11-count) <= 30
        stats['prime ties'] += hits
    return marked


def replay_panel(numerator, peak, primes, rows, rng, stats):
    width = len(numerator)
    slots = np.arange(width)
    signs = 1-2*(np.bitwise_count(slots[:, None] & slots).astype(np.int64) % 2)
    spectrum = walsh(numerator)
    assert np.array_equal(spectrum, signs @ numerator)
    assert np.array_equal(walsh(spectrum), width*numerator)
    assert sum(int(x)**2 for x in spectrum) == width*sum(int(x)**2 for x in numerator)
    true = numerator/peak
    energy = true @ true
    centered = signs*(spectrum/peak)[:, None]-.71
    for direction in (1, -1):
        moment = np.exp(direction*psi(.036*centered)).mean(axis=0)
        bound = 1+direction*.036*(true-.71)+.036**2*(energy+.71**2-1.42*true)/2
        assert np.all(moment <= bound+1e-12)
    stats['exact row moments'] += 2*width

    addresses = rng.integers(width, size=rows)
    repeated = rows-len(set(addresses))
    stats['repeated addresses'] += repeated
    sampled = signs[addresses]
    replies = spectrum[addresses]/peak
    clean = decode(width, addresses, replies)
    # Whole-panel errors, including one large outlier and an aligned bias.
    spike = np.zeros(rows)
    spike[0] = rows*.01
    bias = -.01*sampled[:, int(np.argmax(true))]
    selections = []
    for error in (np.zeros(rows), spike, bias):
        assert abs(error).mean() <= .01+1e-15
        observed = replies+error
        statistic = decode(width, addresses, observed)
        direct = quantize(sampled*observed[:, None]).sum(axis=0)
        assert np.array_equal(statistic, direct)
        assert max(abs(statistic-clean)) <= rows*(.00036*SCALE+2)
        stats['decoded slots'] += width
        stats['changed signs'] += int(np.count_nonzero((statistic >= 0) != (clean >= 0)))
        selections.append(check_selection(statistic, numerator, peak, primes, stats))

    # Countercontrols: discard repeated responses, or discard the constant part.
    distinct = np.unique(addresses)
    unique_only = decode(width, distinct, spectrum[distinct]/peak)
    stats['dedup changed'] += int(np.count_nonzero((clean >= 0) != (unique_only >= 0)))
    without_bias = 2*clean-(quantize(replies)+quantize(-replies)).sum()
    stats['omitted constant'] += int(np.count_nonzero((clean >= 0) != (without_bias >= 0)))
    return selections


def miniature(depth, length, level, width, rows, rng, stats):
    first, step, prime = progression(depth, length)
    mu, phi = small_weights(level)
    active = [q for q in range(1, level+1) if mu[q] and gcd(q, step) == 1]
    numerator, scale = exact_scores(first, step, length, active, mu, phi)
    peak = sum(scale//phi[q] for q in active)
    assert np.all(numerator[prime] == peak)
    assert int(max(abs(numerator)))*max(width, 101) < 2**63
    eligible = set()
    success = np.zeros(3)
    panels = [(int(rng.integers(length)), int(rng.integers(length))) for _ in range(32)]
    # Two additional controls with repeated labels, excluded from the sample means.
    panels.extend([(int(np.argmax(prime)), 0), (0, length//2)])
    for number, (x, y) in enumerate(panels):
        indices = (x+y*np.arange(width)) % length
        stats['repeated panels'] += int(len(set(indices)) < width)
        selections = replay_panel(numerator[indices], peak, prime[indices], rows, rng, stats)
        for k, positions in enumerate(selections):
            chosen = indices[positions]
            eligible.update(chosen.tolist())
            if number < 32 and len(chosen):
                success[k] += prime[chosen].mean()/32
    for i in sorted(eligible):
        assert proof(first+step*i, depth) == bool(prime[i])
        stats['proof pass' if prime[i] else 'proof reject'] += 1
    print('depth, K, level, width, rows', (depth, length, level, width, rows),
          'uniform, exact, spike, aligned', float(prime.mean()), *map(float, success),
          'distinct proof checks', len(eligible))


if __name__ == '__main__':
    with ctx.workprec(200):
        for count, floor in ((800, '.51757'), (ROWS, '.57041'), (1024, '.58520')):
            assert physical(count) > arb(floor)
    majorant_checks()
    checks = Counter()
    generator = np.random.default_rng(20261220)
    for args in ((6, 4096, 13, 8, 24), (7, 16384, 23, 16, ROWS),
                 (8, 32768, 31, 32, ROWS), (8, 65536, 55, 256, 64)):
        miniature(*args, generator, checks)
    assert all(checks[key] for key in ('overflow', 'prime ties', 'dedup changed',
                                      'omitted constant', 'changed signs', 'proof reject'))
    print('checks', dict(checks))
