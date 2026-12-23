"""Information cost of additive raw-count summaries with hidden singleton marks."""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import comb, prod

from flint import arb, ctx

from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_iid import stop_law
from prime_norm_window_sampler_smooth import effective

WIDTH = 32_767
BLOCKS = 320
ATTEMPTS = 4
LEVEL = 32_000_000


def entropy(x):
    return -(x*x.log()+(1-x)*(1-x).log())/arb(2).log()


def information(prior, alpha, beta):
    """Binary-input channel, written as the entropy decrease of the output."""
    assert 0 < beta < alpha < 1
    return entropy(prior*alpha+(1-prior)*beta)-prior*entropy(alpha)-(1-prior)*entropy(beta)


def direct_check(q, theta, prior):
    """Separate calculation via the entire binomial distribution and KL ratios."""
    with localcontext() as ctx_decimal:
        ctx_decimal.prec = 50
        q, theta, prior = (Decimal(x.mid().str(45, radius=False)) for x in (q, theta, prior))
        expected_cap = Decimal(0)
        complete = Decimal(0)
        for count in range(BLOCKS+1):
            prob = comb(BLOCKS, count)*q**count*(1-q)**(BLOCKS-count)
            cap = min(ATTEMPTS, count)
            expected_cap += cap*prob
            complete += prob*(1-(1-theta)**cap)
        needed = expected_cap-(complete-Decimal('.5'))/(theta*(1-theta)**(ATTEMPTS-1))
        alpha = needed/(BLOCKS*q)
        beta = (ATTEMPTS-needed)/(BLOCKS*WIDTH*prior*(1-q))
        mix = prior*alpha+(1-prior)*beta

        def divergence(x):
            return x*(x/mix).ln()+(1-x)*((1-x)/(1-mix)).ln()

        bits = WIDTH*(prior*divergence(alpha)+(1-prior)*divergence(beta))/Decimal(2).ln()
        return tuple(arb(str(x)) for x in (complete, expected_cap, needed, alpha, beta, bits))


def physical():
    rho = prime_density(arb('.04049846092782'))
    f = (1+arb(2)**-122)/(arb('.04049846092781')*effective(LEVEL)*arb(2).log())
    prior = arb(13)/32
    q = WIDTH*f
    theta = rho/f
    assert 0 < theta < 1 and 0 < q < 1
    complete = stop_law(BLOCKS, ATTEMPTS, q, q*theta)
    cap = arb(ATTEMPTS)
    for count in range(ATTEMPTS):
        prob = comb(BLOCKS, count)*q**count*(1-q)**(BLOCKS-count)
        cap -= (ATTEMPTS-count)*prob
    needed = cap-(complete-arb('.5'))/(theta*(1-theta)**(ATTEMPTS-1))

    def beta_limit(a):
        return (ATTEMPTS-a*BLOCKS*q)/(BLOCKS*WIDTH*prior*(1-q))

    alpha = needed/(BLOCKS*q)
    beta = beta_limit(alpha)
    bits = WIDTH*information(prior, alpha, beta)
    results = complete, cap, needed, alpha, beta, bits
    assert 12378 < bits < 12379
    for value, other in zip(results, direct_check(q, theta, prior)):
        assert abs(value-other) < arb('1e-28')
        assert abs(value.mid()-other.mid()) < arb('1e-37')
    print('rho, f, block activation, conditional win', *map(float, (rho, f, q, theta)))
    print('complete, cap, needed, alpha, beta, bits', *map(float, results))

    # Even crediting every guessed mark without overlap gives a small ceiling.
    lower_alpha = arb('.000987')/(BLOCKS*q*theta)
    at_cap = WIDTH*information(prior, lower_alpha, beta_limit(lower_alpha))
    assert at_cap > 15
    print('bits needed for .000987 under a union bound', float(at_cap))

    # Fair prior variant with d guesses even on each block.
    baseline = 2*arb(ATTEMPTS)/WIDTH
    pinsker = BLOCKS*WIDTH*rho*(baseline+(2*arb(2).log()*15/WIDTH).sqrt())
    required = WIDTH*(arb('.5')/(BLOCKS*WIDTH*rho)-baseline)**2/(2*arb(2).log())
    assert pinsker < arb('.028601') and 4668 < required < 4669
    print('fair-prior Pinsker, bits', float(pinsker), float(required))


def reciprocal_check():
    """Average the reciprocal number of indistinguishable 1 entries."""
    checks = 0
    for width, prior in product(range(1, 10), (F(1, 2), F(13, 32))):
        total = F(0)
        for other in product((1, 2), repeat=width-1):
            count = other.count(1)
            total += prior**count*(1-prior)**(width-1-count)/(count+1)
            checks += 1
        assert total == (1-(1-prior)**width)/(width*prior)
    print('hidden-one cases', checks)


def law(prior, active):
    """Width three. Positive noise has count 1 with probability prior."""
    cases = {}
    for row in product(range(3), repeat=3):
        marks = row.count(0)
        if marks > 1:
            continue
        base = active/3 if marks else 1-active
        cases[row] = base*prior**row.count(1)*(1-prior)**row.count(2)
    assert sum(cases.values()) == 1
    return cases


def query(row, seed, modulus):
    return sum((1+seed+i)*x for i, x in enumerate(row)) % modulus


def play(rows, coin, modulus, winners=()):
    """First response selects a mask for block two. Failure can cause a revisit."""
    first = query(rows[coin], coin, modulus)
    guesses = [(coin, (first+coin) % 3)]
    if guesses[-1] in winners:
        return guesses, True
    second = query(rows[1-coin], first, modulus)
    if second % 2:
        guesses.append((coin, (guesses[-1][1]+1) % 3))
    else:
        guesses.append((1-coin, (first+second) % 3))
    return guesses, guesses[-1] in winners


def miniature():
    prior, active, theta = F(13, 32), F(1, 4), F(2, 5)
    cases = law(prior, active)
    checks = paths = trials = 0
    for coin, modulus in product((0, 1), (2, 3, 5)):
        marked = ones = actual = predicted = F(0)
        for left, right in product(cases, repeat=2):
            rows = (left, right)
            weight = cases[left]*cases[right]
            path, hit = play(rows, coin, modulus)
            assert not hit and len(set(path)) == 2
            targets = [(j, row.index(0)) for j, row in enumerate(rows) if 0 in row]
            count = len(set(path).intersection(targets))
            marked += weight*count
            ones += weight*sum(0 not in rows[j] and rows[j][i] == 1 for j, i in path)
            predicted += weight*(1-(1-theta)**count)
            paths += 1
            for flags in product((0, 1), repeat=len(targets)):
                winners = [t for t, yes in zip(targets, flags) if yes]
                observed, won = play(rows, coin, modulus, winners)
                assert observed == path[:len(observed)]
                assert won == bool(set(winners).intersection(path))
                if won:
                    actual += weight*prod(theta if bit else 1-theta for bit in flags)
                trials += 1
        assert actual == predicted
        assert ones <= 2-marked

        # Reconstruct both conditional branches from additive messages on X.
        branch = [F(0), F(0)]
        for j, t, other in product(range(2), range(3), cases):
            add = tuple(int(i != t) for i in range(3))
            for x in product((0, 1), repeat=3):
                row = tuple(u+v for u, v in zip(x, add))
                seed = coin if j == coin else query(other, coin, modulus)
                code = (query(x, seed, modulus)+query(add, seed, modulus)) % modulus
                assert code == query(row, seed, modulus)
                rows = (other, row) if j else (row, other)
                path, _ = play(rows, coin, modulus)
                if (j, t) in path:
                    weight = prod(prior if x[i] == 0 else 1-prior for i in range(3) if i != t)
                    branch[x[t]] += cases[other]*weight/6
                checks += 1
        assert branch[0] == marked/(2*active)
        assert branch[1] == ones/(2*3*prior*(1-active))
    print('all-failure paths, outcome replays, additive reconstructions', paths, trials, checks)


if __name__ == '__main__':
    with ctx.workprec(180):
        physical()
    reciprocal_check()
    miniature()
