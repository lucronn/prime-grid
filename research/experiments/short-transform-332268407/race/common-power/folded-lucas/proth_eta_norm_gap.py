"""Check size inequalities and compare absolute and relative cyclotomic norms."""

from time import process_time

from flint import arb, fmpz_poly

from proth_eta import EXPONENT


def bounds():
    b_min = (EXPONENT-3*28)//3+1
    s = 1_000_000
    log_degree = 12_000_000
    delta_bits = log_degree+s+28
    t_bits = b_min-s
    assert b_min == 110_730_908
    assert (EXPONENT+28)*arb(2).log() < 2**28
    assert 48*(16*arb(1).exp())**8 / arb(2).log() < 10**15
    assert 10**15 < 2**50
    assert 2/((delta_bits+2)*arb(2).log())**3 > arb(2)**-75
    assert 8*delta_bits+50+28 < t_bits-2
    assert (1+2*delta_bits+s+28)*arb(2).log() < 2**25
    assert delta_bits+25+75 < t_bits-2
    assert t_bits-1-75 > 28
    print("Minimum conductor valuation", b_min, "relative degree exponent", t_bits,
          "maximum log2 polynomial degree", log_degree)


def controls():
    x = fmpz_poly([0, 1])
    checks = primes = 0
    pairs = [(1+x, x-1), (2+x, x*x+1), (2*x-1, x+3), (x*x+x+1, 1-x)]
    for u in (1, 3, 5, 9):
        for s in (1, 2, 3):
            k = u << s
            phi = fmpz_poly.cyclotomic(k)
            for t in (2, 4, 8, 16):
                outer = fmpz_poly.cyclotomic(k*t)
                assert phi(x**t) == outer
                for a, b in pairs:
                    generator = a(x**t)+x*b(x**t)
                    direct = outer.resultant(generator)
                    nested = phi.resultant(a**t-x*b**t)
                    assert direct == nested
                    assert outer.resultant(x*generator) == direct
                    checks += 1
                    primes += bool(direct.is_prime())
    print("Relative norm comparisons", checks, "small prime norms", primes)


if __name__ == "__main__":
    start = process_time()
    bounds()
    controls()
    print("CPU seconds", round(process_time()-start, 3))
