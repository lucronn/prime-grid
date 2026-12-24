"""Single-sum check of a quartic lift using the opposite input sibling."""

from collections import Counter
from random import Random

from gfn_discovery_lift_quarters import TARGETS, coefficients, emit, inverse, predict, repair
from gfn_discovery_lift_syndrome import checked, codebook, quartic, shifted
from gfn_discovery_parity_check import R, center, nearest
from gfn_discovery_quarter_mask import N, evaluate, first, project, raw_square, second
from gfn_dither import dot, shift, square, value


SEED = 20261223317


def sibling_root(q, rho, w):
    omega = pow(3, (q-1)//(2*w), q)
    assert pow(omega, w, q) == q-1
    return next(pow(omega, j, q) for j in (1, 3, 5, 7)
                if pow(omega, j*w//4, q) == q-rho)


def sibling_sum(row, weights, q, rho):
    """Share the two inner evaluations with the retained quarter transform."""
    m = len(row)//4
    terms = []
    for i in range(m):
        x, y, z, h = row[i::m]
        a = (x+rho**2*z) % q
        b = rho*(y+rho**2*h) % q
        assert (a+b) % q == evaluate((x, y, z, h), rho, q)
        terms.append((a-b)*weights[i])
    total = 0
    for i in range(0, m, 8):
        partial = sum(terms[i:i+8])
        assert abs(partial) < 1 << 63
        high, low = divmod(partial, R)
        total += low + high*center(R, q)
        assert abs(total) < 1 << 63
    return total % q


def lift_sum(row, weights, q):
    total = 0
    for i in range(0, len(row), 32):
        total += dot(row[i:i+32], weights[i:i+32])
        assert abs(total) < 1 << 63
    return total % q


def fold(words, length, weights, q, rho=None):
    groups = {}
    for i, x in words.items():
        j, r = divmod(i, length)
        if r not in groups:
            groups[r] = [0]*len(weights)
        groups[r][j] = x
    result = {}
    for r, row in groups.items():
        if rho is None:
            y = lift_sum(row, weights, q)
        else:
            y = sibling_sum(row, weights, q, rho)
        if y:
            result[r] = y
    return result


def check(plan, q, w, n, source, scale, lifts, direct):
    """Recover known bounded errors on sparse or dense input, including the signed wrap."""
    rho, f, g = coefficients(q)
    t = sibling_root(q, rho, w)
    book, collision = codebook(q, t, w)
    assert collision is None
    weights = [center(y, q) for y in book[0][:w]]
    length = n//w
    assert length >= 4 and n == length*w
    mu = pow(t, w//4, q)
    factor = evaluate(f, mu, q)
    assert mu == q-rho and factor and evaluate(g, mu, q) == 0
    x = fold(source, length, weights, q, rho)
    assert x == project(source, length, t, q)
    raw = raw_square(x, length, wrap=t)
    assert {i: y % q for i, y in raw.items() if y % q} == project(raw_square(source, n), length, t, q)
    expected = shifted(raw, length, t)
    denominator = 2*plan.s*(plan.t//q)*factor*scale**2
    inv = pow(denominator, -1, q)
    predicted = fold(lifts, length, weights, q)
    assert predicted == project(lifts, length, t, q)
    # Omitting the small square or reversing its crossing sign must fail.
    assert expected[0] % q and (predicted[0]+expected[0]*inv) % q
    delta = project(direct, length, t, q)
    decoded = {}
    for i in expected.keys() | predicted.keys() | delta.keys():
        syndrome = (predicted.get(i, 0)-expected.get(i, 0)*inv) % q
        assert (predicted.get(i, 0)*2*factor-delta.get(i, 0)) % q == 0
        error = checked(syndrome, 2, q, book)
        assert error is not None
        for j, unit in error.items():
            decoded[i+j*length] = unit
    return decoded


def planted(n, w):
    return {0: 1, n//w: -1, 1: -2, n-1: 1}


def connected(plan, q, n, w, alternate, rng, stats):
    rho, f, g = coefficients(q)
    j = plan.fixed.index(q)
    k = plan.cofactors[j]//(plan.t//q)
    assert k in (1, 3)
    fraction = 2*pow(k, -1, q)
    c = plan.radix
    x = [rng.randint(-c//2, c//2) for _ in range(n)]
    image = None
    for multiplier in (1, 3, 1):
        raw = square(x)
        bits = [v & 1 for v in raw]
        u, v, parity = inverse(plan, q, rho, raw, image, bits, alternate, stats)
        packed = predict(plan, u, v, parity, [y/(c*c) for y in raw])
        r = [dot(row, plan.parts) for row in u]
        quotient = [(y-z)//plan.s for y, z in zip(raw, r, strict=True)]
        expected = [plan.d*y+z for y, z in zip(r, shift(quotient), strict=True)]
        lifted = quartic(dict(enumerate(packed)), g, n)
        clean = {i: nearest(y, R) for i, y in lifted.items()}
        reference = [row.copy() for row in v]
        repair(plan, q, f, g, packed, reference)
        source, scale = (x, 1) if image is None else (image[5+j], plan.fields[5+j][3])
        for errors in ({}, planted(n, w)):
            trial = Counter(clean)
            trial.update(errors)
            changes = quartic(trial, f, n)
            rows = [row.copy() for row in v]
            for i, y in changes.items():
                rows[i][j] = center(rows[i][j]+fraction*y, q)
            delta = {i: k*(row[j]-v[i][j]) for i, row in enumerate(rows)}
            decoded = check(plan, q, w, n, dict(enumerate(source)), scale, trial, delta)
            assert decoded == errors
            for i, y in quartic(decoded, f, n).items():
                rows[i][j] = center(rows[i][j]-fraction*y, q)
            assert rows == reference
            stats["checks"] += 1
        draws = [rng.randrange(8192)*8+4 for _ in range(n)]
        before = value(x, c)
        x, _, image, _ = emit(plan, multiplier, rows, parity, draws, expected, stats)
        assert (value(x, c)-multiplier*plan.d*before**2) % (c**n+1) == 0
        stats["words"] += n


def physical(plan, q, w, rng):
    """Independent sparse embedding at full n with an exact integer lift."""
    rho, f, g = coefficients(q)
    x = {i: rng.randrange(q) for i in (0, 1, N//w-1, N//2, N-1)}
    raw = raw_square(x, N)
    retained = project(raw, N//4, rho, q)
    for j in range(4):
        weight = pow(4*pow(rho, j, q), -1, q)
        for i, y in retained.items():
            pos = i+j*(N//4)
            raw[pos] = raw.get(pos, 0)-weight*y
    assert not project(raw, N//4, rho, q)
    diff = shifted(raw, N, -1)
    inv = pow(2*plan.s*(plan.t//q), -1, q)
    centered = {i: center(y*inv, q) for i, y in diff.items()}
    full = quartic(centered, g, N)
    assert all(y % q == 0 for y in full.values())
    clean = {i: y//q for i, y in full.items()}
    for errors in ({}, planted(N, w)):
        trial = Counter(clean)
        trial.update(errors)
        delta = {i: 2*y for i, y in quartic(trial, f, N).items()}
        assert check(plan, q, w, N, x, 1, trial, delta) == errors


def schedule(q, w):
    rho, _, g = coefficients(q)
    t = sibling_root(q, rho, w)
    assert evaluate((-rho, 1), rho, q) == 0 and evaluate((-rho, 1), q-rho, q)
    weights = [center(pow(t, j, q), q) for j in range(w)]
    limit = (sum(map(abs, g))+1)//2
    lift_bound = limit*(q//2)*w
    partial_bound = 8*(q-1)*(q//2)
    total_bound = (R-1+abs(center(R, q))*((partial_bound+R-1)//R))*(w//32)
    assert max(lift_bound, partial_bound, total_bound) < 1 << 63
    for sign in (1, -1):
        dense = [sign*limit if u > 0 else -sign*limit for u in weights]
        assert lift_sum(dense, weights, q) == evaluate(dense, t, q)
        # Force each sibling difference to have magnitude q-1.
        row = [0]*w
        for i in range(w//4):
            if sign*weights[i] > 0:
                row[i] = q-1
            else:
                row[i+w//4] = -pow(rho, -1, q)
        assert sibling_sum(row, weights, q, rho) == evaluate(row, t, q)
    print("Field, width, t, lift cap, three bounds", q, w, t, limit,
          lift_bound, partial_bound, total_bound)
    field = 4096*(641+591+1286)
    unit = N//32
    saved = 3*field//4
    visits = 51*unit//32 + field//w + 128*unit//w
    spare = saved-109*unit-visits
    print("Visits, extra/word, spare/word, fallback fractions", visits, visits/unit,
          spare/unit, spare/saved, spare/137_338_550)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the arithmetic assertions")
    rng = Random(SEED)
    counts = Counter()
    for prime, width in TARGETS:
        schedule(prime, width)
        for fixture in first(), second():
            physical(fixture, prime, width, rng)
            for size, group in ((32, 8), (64, 16), (128, 16)):
                for convention in (False, True):
                    connected(fixture, prime, size, group, convention, rng, counts)
    print("Connected", dict(counts))
