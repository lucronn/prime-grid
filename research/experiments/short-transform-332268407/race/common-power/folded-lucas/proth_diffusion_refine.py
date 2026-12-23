"""Dyadic refinement of the two theta rows and explicit diagonal paths."""

from time import process_time

from flint import ctx

from proth_diffusion_bands import blocks, radix_rows
from proth_diffusion_bandinverse import resolved
from proth_diffusion_compose import masks
from proth_diffusion_lowgap import response
from proth_diffusion_prefix import classify
from proth_eta import EXPONENT
from proth_eta_paths import substitute


# Each triple is (top binary weight, middle binary weight, middle radix-four weight).
LEFT = (218, 11, 67)
RIGHT = (454, 171, 423)
BLOCKS = {
    5: (LEFT, RIGHT),
    21: (LEFT, RIGHT),
    23: ((240, 44, 88), RIGHT),
    25: ((224, 12, 80), (510, 171, 509)),
    27: ((224, 12, 80), RIGHT),
    29: (LEFT, RIGHT),
}


def forced_costs():
    """Minimum weight of high digits plus the optimistic cost of the rest."""
    cutoff = 58
    best = [2*i for i in range(cutoff+1)]

    def walk(x, a):
        best[a] = min(best[a], x)
        for digit in range(0 if x else 1, cutoff-4*a+1):
            child = 2*x+digit
            if not digit & ~(2*child+1):
                walk(child, 4*a+digit)

    walk(0, 0)
    for a in range(1, cutoff+1):
        best[a] = min(best[a], best[a-1]+2)
    values = [best[2*d] for d in BLOCKS]
    assert values == [9, 21, 25, 15, 17, 21]
    print("Diagonal d, minimum leading costs", list(BLOCKS), values)


def verify_blocks():
    """Both compact blocks have odd multiplicity in their own upper polynomials."""
    row = radix_rows(29*128)
    for d, choices in BLOCKS.items():
        for i, (x, v, a) in enumerate(choices):
            assert row(x) >> (128*d) & 1
            assert row(v) >> a & 1
            sigma = v & -v
            assert sigma.bit_length() % 2
            first = 512*i+x-2*a
            second = -512+3*x-2*a
            assert 0 <= first < 128 and 0 <= second < 128 and not first & second
            assert not (v-sigma) & (3*v-sigma)
            print("d, side, upper and lower residue pairs", d, i, (first, second),
                  (v-sigma, 3*v-sigma))
    # Directly evaluate the glued weights at a shorter spacing.
    r = 32
    base = 1 << r
    for d, choices in BLOCKS.items():
        for i, (x, v, a) in enumerate(choices):
            value = x*(base//128) + (v << (r//2-4))
            cost = d*base*base//128 + a*base//256
            start = d*base//32
            assert blocks(value, cost, base) == (start+4*i, start-4)
    assert (EXPONENT+1) % 8 == 0 and (EXPONENT+1)//2 > r


def projection():
    """Test pure and mixed lifts against both signed response functions."""
    checked = 0
    columns = set().union(*masks().values())
    diag = {d for d, e in columns if d == e and resolved(d, e) is None}
    assert diag == set(BLOCKS)
    for d, e in columns:
        if resolved(d, e) is not None:
            continue
        for scale in (2, 4, 8):
            assert classify(scale*d, scale*e) is None
            for signed in (False, True):
                coarse = substitute(response(d, e, 29, signed), 30)
                pure = response(scale*d, scale*e, 29*scale, signed)
                assert substitute(pure, 29*scale+1) == sum(
                    ((coarse >> h) & 1) << (scale*h) for h in range(30))
                if d == e and scale == 8:
                    for shift in (1, 2, 4):
                        low = scale*e-shift
                        mixed = response(scale*d, low, 29*scale, signed)
                        mixed ^= response(scale*d+shift, low, 29*scale, signed)
                        assert mixed == pure
                checked += 1
    print("Scaled ordinary and dual columns", checked)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    forced_costs()
    verify_blocks()
    projection()
    print("CPU seconds", round(process_time()-start, 4))
