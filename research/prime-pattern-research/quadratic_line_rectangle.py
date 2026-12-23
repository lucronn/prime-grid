"""Real rank and rectangular moments on uniform offset queries."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import floor, gcd

import numpy as np
from flint import arb, ctx

from quadratic_line_affine_moments import EPS, HIGH, LOW, circuits, odd_floor
from quadratic_line_bch import RISK, W, binomial
from quadratic_line_cubes import B, INDEX_BITS
from quadratic_line_energy import FACTOR
from quadratic_line_triple_sum import split_mass


def rectangle(values):
    """Normalized trace of the fourth power in singular values, batched on leading axes."""
    rows, cols = values.shape[-2:]
    gram = values @ values.swapaxes(-1, -2)
    return np.sum(gram**2, axis=(-1, -2))/(rows*cols)**2


def small_law():
    cells = np.arange(4)
    flags = ((np.arange(16)[:, None] >> cells) & 1).astype(float)
    choices = np.array(list(product(range(4), repeat=4)))
    stats = Counter()
    for f in flags:
        p = f.mean()
        g = f-p
        matrix = g.reshape(2, 2)
        maximum = max(f.reshape(2, 2).mean(axis=0).max(), f.reshape(2, 2).mean(axis=1).max())
        assert np.linalg.norm(matrix, 2)/2 <= maximum+1e-12
        single = rectangle(matrix)
        assert single <= p*(1-p)*maximum**2+1e-12
        corr = np.array([np.mean(g*g[cells ^ d]) for d in cells])
        row = np.mean(corr[[0, 1]]**2)
        column = np.mean(corr[[0, 2]]**2)
        whole = np.mean(corr**2)
        stats["unequal axes"] += row != column
        for affine in (False, True):
            for n in (3, 4):
                draws = choices if not affine else choices[np.bitwise_xor.reduce(choices, axis=1) == 0]
                draws = draws[:, :n]
                labels = f[draws[:, :, None] ^ cells]
                counts = labels.sum(axis=1)
                centered = (counts-n*p).reshape(-1, 2, 2)
                actual = rectangle(centered).mean()
                planes = int(affine and n == 4)
                repeated = n*(n-1)*(row+column+whole)
                predicted = n*single+repeated+24*planes*whole
                assert actual == predicted
                stats["laws"] += 1
                stats["tables"] += len(draws)
                stats["missed plane"] += actual != predicted-24*planes*whole
                stats["missed pair"] += actual != predicted-repeated
                stats["uncentered"] += actual != rectangle(counts.reshape(-1, 2, 2)).mean()
                squares = (np.linalg.svd(centered, compute_uv=False)/2)**2
                assert abs(np.mean(np.sum(squares**2, axis=1))-actual) < 1e-12
                assert squares[:, 0].mean()**2 <= actual+1e-12
                assert abs(squares.sum(axis=1).mean()-n*p*(1-p)) < 1e-12
                for estimate in flags:
                    # A fixed Boolean table, and its complement when correlation is negative.
                    signed = np.mean(centered.reshape(-1, 4)*estimate, axis=1)
                    sign = np.where(signed[:, None] < 0, 1-estimate, estimate)
                    t = sign.mean()
                    rank = np.linalg.matrix_rank(estimate.reshape(2, 2)-estimate.mean())
                    assert np.mean(np.abs(signed))**2 <= (rank*actual)**.5*t*(1-t)+1e-12
                    stats["Boolean checks"] += 1
    assert all(stats[key] for key in ("missed plane", "missed pair", "uncentered"))
    print("Rectangle law controls", dict(stats))


def residual_checks():
    stats = Counter()
    cells = np.arange(8)
    flags = ((np.arange(256)[:, None] >> cells) & 1).astype(float)
    walsh = np.array([[(-1)**((i & j).bit_count()) for j in cells] for i in cells])
    four = np.array(list(product(cells, repeat=3)))
    draws = np.column_stack((four, np.bitwise_xor.reduce(four, axis=1)))
    for f in flags:
        spectral = ((walsh @ f)/8).reshape(2, 4)
        original = f.reshape(2, 4)
        maximum = max(original.mean(axis=0).max(), original.mean(axis=1).max())
        assert np.linalg.norm(original-f.mean(), 2)**2 <= 8*maximum**2+1e-10
        for axis in (0, 1):
            heaviest = (spectral**2).sum(axis=axis).argmax()
            assert heaviest == 0
        spectral[0, :] = 0
        spectral[:, 0] = 0
        g = walsh @ spectral.ravel()
        corr = np.array([np.mean(g*g[cells ^ d]) for d in cells])
        row = np.mean(corr[:4]**2)
        column = np.mean(corr[::4]**2)
        whole = np.mean(corr**2)
        assert row == np.sum(np.sum(spectral**2, axis=0)**2)
        assert column == np.sum(np.sum(spectral**2, axis=1)**2)
        assert whole == np.sum(spectral**4)
        stats["different axes"] += row != column
        single = rectangle(g.reshape(2, 4))
        assert single <= rectangle(original)
        predicted = 4*single+12*(row+column+whole)+24*whole
        sums = g[draws[:, :, None] ^ cells].sum(axis=1)
        assert predicted == rectangle(sums.reshape(-1, 2, 4)).mean()
        stats["centered tables"] += len(sums)
    assert stats["different axes"]
    print("Walsh deletion controls", dict(stats))


def frame_checks():
    stats = Counter()
    for width in (8, 32):
        x = np.arange(width)
        for modulus in (3, 5, 7, 15):
            angles = 2j*np.pi*np.outer(x, np.arange(1, modulus))/modulus
            for step in (1, 2, 3, 5):
                frame = np.exp(step*angles)
                gram = frame.conj().T @ frame/width
                norm = np.linalg.eigvalsh(gram)[-1]
                if gcd(step, modulus) == 1:
                    assert norm <= 1+modulus/width+1e-10
                    stats["good frames"] += 1
                else:
                    stats["nonunit failures"] += norm > 1+modulus/width+1e-10
    assert stats["nonunit failures"]
    # Majorize a flag by the indicators of all allowed positions on odd periods.
    x, y = np.indices((8, 8))
    for q in (3, 5, 7):
        sieve = ((x+8*y) % q != 0).astype(float)
        mu = 1-1/q
        kappa = np.linalg.norm(sieve-mu, 2)/8
        for seed in range(8):
            f = sieve*((x ^ y ^ seed) < seed+1)
            density = f.mean()
            maximum = max(f.mean(axis=0).max(), f.mean(axis=1).max())
            left, values, right = np.linalg.svd(f/8, full_matrices=False)
            for tau in (.04, .12, .25):
                heavy = values >= tau
                h = 8*(left[:, heavy]*values[heavy]) @ right[heavy]
                energy = np.mean(h**2)
                assert abs(np.mean(f*h)-energy) < 1e-10
                assert np.mean(sieve*h*h) <= (mu+kappa*maximum/tau**2)*energy+1e-10
                assert energy <= density*(mu+kappa*maximum/tau**2)+1e-10
                assert rectangle(f-h) <= density*tau**2+1e-10
                stats["singular cutoffs"] += 1
    print("Frame and singular controls", dict(stats))


def axes():
    width = 22*1_895_195
    assert min(width, INDEX_BITS-width) == width
    log2 = arb(2).log()
    for w, cap in ((20_000_000, ".00000224"), (800_000, ".0000559")):
        main = arb("9.636613")/(arb(".3115")*(w-20)*log2)
        assert main < arb(cap)-arb(2)**-100
        print("Sieve bits, axis main term", w, main.str(13))
    assert width-40_000_000-2*25 > 1_694_000
    assert 1+20_000_000*log2 < 2**25
    rho = arb(".924")
    assert (6/(1-arb(2)/B)).log()/log2 < arb("2.6")
    assert rho**(2*(width//8192)) < arb(2)**-1150
    assert 200_000*(1+rho**(width//200_000)).log()/log2 < arb(".05")
    assert 2*(1+rho**(width//3_200_000)).log()/log2 < arb(".886")
    assert max(12+28-1150, 21+3-4096*Q(".896"), 21+2-100_000*Q(".010")) < -900
    assert 3*arb(2)**-900 < arb(2)**-850
    exponent = 2*160*log2+4
    penalty = (arb(1).exp()*(1+exponent)/(25*log2))**2
    main = arb("9.636613")*penalty/(arb(".3115")*(10_000_000-20)*log2)
    assert main < arb(".006")
    assert width-40_000_000 > 1_690_000
    assert main*6/(arb(2)**160-2)*(1+arb(2)**-100) < arb(2)**-164
    print("Additional Euler factor, spectral main term", penalty.str(12), main.str(12))


def tree_controls():
    cells = np.arange(4)
    flags = ((np.arange(16)[:, None] >> cells) & 1).astype(float)
    roots, left, right = flags[np.array(list(product(range(16), repeat=3)))].transpose(1, 0, 2)
    leaves = np.stack(((1-roots)*(1-left), (1-roots)*left, roots*(1-right), roots*right), axis=1)
    singular = np.linalg.svd(leaves.reshape(-1, 4, 2, 2), compute_uv=False)/2
    nuclear = singular.sum(axis=(1, 2))
    ranks = np.sum(singular > 1e-10, axis=-1)
    assert np.all(nuclear**2 <= ranks.sum(axis=1)+1e-10)
    strict = 0
    for mask in flags:
        centered = mask-mask.mean()
        kappa = np.linalg.norm(centered.reshape(2, 2), 2)/2
        translates = mask[cells[:, None] ^ cells]
        best = (leaves @ translates).max(axis=2).sum(axis=1)/4
        assert np.all(best <= mask.mean()+kappa*nuclear+1e-10)
        strict += np.count_nonzero(best > mask.mean())
    print("Trees with optimized leaf choices, above uniform", len(roots)*len(flags), strict)


def selector_caps():
    main = arb("9.636613")/(arb(".3115")*(10_000_000-20)*arb(2).log())
    for bits, exponent in ((160, 10), (4096, 350), (65_536, 5690), (2_700_000, 234_700)):
        mu = main*(split_mass(bits)[1]/(1-arb(2)/B)).exp()
        # Either every branch indicator has real rank <= 2^exponent, or there
        # are at most 2^communication rank-one transcripts.
        communication = 2*bits-24
        assert 23*(exponent+1) <= communication
        tree = mu*(1+7*arb(2)**(arb(23*(exponent+1))/2-bits))
        transcript = mu*(1+7*arb(2)**-12)
        assert tree <= transcript and transcript < arb(".5")
        print("Omitted bits, answer exponent, mean, tree, communication and success cap",
              bits, exponent, mu.str(11), tree.str(11), communication, transcript.str(11))


def exact_rank(required, heavy, fourth):
    amplitude = required.sqrt()-heavy
    assert amplitude > 0
    # Round the logarithmic exponent down by enclosing it on both sides.
    rank = amplitude**4/fourth
    exponent = int((rank.log()/arb(2).log()).floor().unique_fmpz())
    assert arb(2)**exponent+1 < rank < arb(2)**(exponent+1)
    return exponent


def interval(q):
    return arb(q.numerator)/q.denominator


def rank_floor(n, k):
    axis = Q(".00000224")
    majorant = Q(".000056")
    excess = FACTOR*EPS*HIGH**3
    density = n*HIGH
    single = density*axis**2
    pairs = n*(n-1)*(excess+2*majorant*axis*HIGH**2)
    planes = 24*circuits(n)[0]*excess if k == 2 else 0
    fourth = single+pairs+planes
    odd = odd_floor(n, LOW, "exact") if k == 2 else (1-binomial(n, LOW, k))/2
    contamination = RISK*n/W
    half = (n*LOW*(1-LOW)/2)**2/fourth
    print("Positions, independence, single/pairs/planes, half variance rank above",
          n, k, *(float(x) for x in (single, pairs, planes)), floor(half))
    tau = Q(1, 2**75)
    removed = Q(".006")+Q(1, 2**164)*axis/tau**2
    heavy = interval(density*removed).sqrt()+interval(2*majorant*density).sqrt()
    tail = majorant*HIGH**2/2**200
    remainder = density*tau**2+(3*n*(n-1)+(24*circuits(n)[0] if k == 2 else 0))*tail
    half_power = exact_rank(interval(n*LOW*(1-LOW)/2), heavy, interval(remainder))
    print("Removed RMS, residual moment, half variance exponent",
          heavy.str(8), interval(remainder).str(8), half_power)
    for allowance in (Q(".0003306"), Q(".007605") if n < 2**21 else Q(".018504")):
        y = odd-allowance-contamination
        distance = Q(1, 2)-density
        assert y > 0 and distance > 0
        rounded = (y*distance**2)**2/fourth
        boolean = (y*(2*distance+y))**2/fourth-1
        assert min(rounded, boolean) > 1
        print("Error allowance, rounded and Boolean rank above, Boolean pair bytes at 8 bytes/side",
              float(allowance), floor(rounded), floor(boolean), 16*(floor(boolean)+1))
        powers = [exact_rank(interval(value), heavy, interval(remainder))
                  for value in (y*distance**2, y*(2*distance+y))]
        assert powers[1] > 100
        print("Improved rounded and Boolean rank exponents", powers)


if __name__ == "__main__":
    ctx.threads = 1
    small_law()
    residual_checks()
    frame_checks()
    tree_controls()
    with ctx.workprec(100):
        axes()
        selector_caps()
        for size in (1_951_424, 2**21):
            for order in (2, 4, 6):
                rank_floor(size, order)

