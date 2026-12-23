"""Check arbitrary primitive linear projections of the signed-square search."""
from flint import arb, ctx
from grid_reciprocal_conic_bounds import (
    LEAVES, N, Y_MAX, budgets, chi, prime_count,
)


FORMS = ((4, 5), (2, 3), (-2, 7))
MINIMUM = 166_096_380


def projections(p, c, n, a, b):
    """At a nonsingular coordinate keep only nonzero square complements."""
    determinant = c*a*a+b*b
    if determinant % p == 0:
        return set(range(1, p))
    return {t for t in range(p) if chi(determinant*n-c*t*t, p) == 1}


def odd_controls():
    trials = degenerate = liftable = 0
    for p in (3, 5, 7, 11, 13, 17):
        for c, _ in FORMS:
            for n in range(1, p):
                points = [(x, y) for x in range(p) for y in range(p)
                          if (x*x+c*y*y-n) % p == 0]
                for a in range(p):
                    for b in range(p):
                        if not (a or b):
                            continue
                        trials += 1
                        valid = projections(p, c, n, a, b)
                        actual = {(a*x+b*y) % p for x, y in points if (c*a*y-b*x) % p}
                        assert valid == actual
                        determinant = c*a*a+b*b
                        if determinant % p == 0:
                            assert len(valid) == p-1
                            degenerate += 1
                        else:
                            count = (p-chi(-c, p)-1-chi(determinant*n*pow(c, -1, p), p))//2
                            assert len(valid) == count
                        if p > 3:
                            assert len(valid)*2 >= p-3 > 0
                            assert (p-1)**5 <= p**4*(p-3)
                        if p <= 7:
                            for t in valid:
                                # Test all next digits of this first coordinate.
                                x0, y0 = next((x, y) for x, y in points
                                              if (a*x+b*y) % p == t and (c*a*y-b*x) % p)
                                next_values = {(a*x+b*y) % (p*p)
                                               for x in range(x0, p*p, p)
                                               for y in range(y0, p*p, p)
                                               if (x*x+c*y*y-n) % (p*p) == 0}
                                assert next_values == set(range(t, p*p, p))
                                liftable += 1
    print("Odd local tests, singular projections, next-digit checks", trials, degenerate, liftable)


def exceptional_controls():
    threes = zeros = 0
    for c, _ in FORMS:
        for n in range(1, 27):
            if n % 3 == 0:
                continue
            for a in range(27):
                for b in range(27):
                    if not (a%3 or b%3):
                        continue
                    if not projections(3, c, n, a, b):
                        determinant = c*a*a+b*b
                        assert determinant % 3
                        assert any((determinant*n-c*t*t) % 27 == 9 for t in range(27))
                        zeros += 1
                    threes += 1
    twos = 0
    for c, residue in (*FORMS, (4, 1)):
        for n in range(residue, 512, 8):
            ys = (2, 4) if residue == 1 else (1,)
            xs = {y: next(x for x in range(1, 512, 2) if (x*x+c*y*y-n) % 512 == 0)
                  for y in ys}
            for a in range(16):
                for b in range(16):
                    if a%2 or b%2:
                        y = 1 if residue != 1 else (4 if b == 8 else 2)
                        assert any((c*a*y-b*s) % 16 for s in (xs[y], -xs[y]))
                        twos += 1
    print("Modulo 27 projections, special 3-adic branches, dyadic checks", threes, zeros, twos)


def scale():
    budgets(MINIMUM)
    real_spans = [(1-arb(3).sqrt()).abs_lower()/2,
                  (1-arb(arb(7)/2).sqrt()+(arb(1)/2).sqrt()).abs_lower()/2,
                  (1-arb(5).sqrt()+arb(2).sqrt()).abs_lower()/2]
    assert min(real_spans) > arb(1)/16
    width = 2**9*27
    assert 16*width < 2**19 and MINIMUM < N//2-20
    assert 34**5 < 2**26
    # Excluding 2 and 3. Singular projection primes cost a single missing residue.
    max_primes = prime_count(Y_MAX)-2+LEAVES
    assert max_primes == 8_848_278
    lower = MINIMUM-max_primes-27
    print("Minimum spans per sqrt(n)", real_spans)
    print("Universal lower exponent after all wheel prime powers", lower)
    assert lower == 157_248_075


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    scale()
    odd_controls()
    exceptional_controls()
