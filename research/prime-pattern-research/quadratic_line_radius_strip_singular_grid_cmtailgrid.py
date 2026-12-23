"""Short binary power-tail quotients and their first varying digits."""

from collections import Counter

from quadratic_line_radius_strip_singular_grid_cmartin import slope_traces
from quadratic_line_radius_strip_singular_grid_cmcubic import ALT, START
from quadratic_line_radius_strip_singular_grid_cmcycle import determinant, graph
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply
from quadratic_line_radius_strip_singular_grid_cmslope import eigenpair, power, scaled_table, translate


def checks():
    bits = 32
    mask = (1 << bits)-1
    # At this precision the untranslated n=1 tail needs at most 16 terms.
    table = scaled_table(2*15+bits+1, bits)
    roots = [eigenpair(i, bits, table) for i in range(16)]
    coefficients = list(map(translate, determinant(graph(5))))
    cuts = [slope_traces(coefficients, a, 16) for a in range(3)]
    stats = Counter()
    for n in (1, 7, 13, 19, START, ALT):
        # Each unit over F4 has order dividing 3*bits at this precision.
        values = [power(root, n % (3*bits), bits)[1] for root in roots]
        tails = []
        for i in range(12):
            raw = 0
            for j in range((bits-1)//(2*n)+1):
                # gamma_{i+16} = Y^16 gamma_i mod z^32.
                wraps, place = divmod(i+j, 16)
                value = values[place]
                if wraps:
                    value ^= value << 16
                raw ^= value << (2*j*n)
            raw &= mask
            if i < 3 and n < 16:
                actual = sum((n in row) << k for k, row in enumerate(cuts[i]))
                assert (raw << n) & 65535 == actual
                stats["determinant"] += 1
            tilt = power((11, 0), (-n*i) % bits, bits)[0]
            tails.append(multiply(raw, tilt, mask))
            stats["later pairs matter"] += raw != values[i]

        pairs = []
        for i in range(4):
            inverse = power((tails[i], 0), bits-1, bits)[0]
            digits = []
            for gap in (4, 8):
                delta = multiply(tails[i+gap], inverse, mask) ^ 1
                degree = 4*gap-2
                assert delta & ((1 << degree)-1) == 0
                assert delta >> degree & 1 == 1-i % 2
                digits.append(delta >> (degree+1) & 1)
                stats["quotients"] += 1
            assert digits[0] != digits[1]
            pairs.append(tuple(digits))
        print("Length and next digits at starts 0..3", n, pairs)
    assert stats["later pairs matter"]
    print(dict(stats))


if __name__ == "__main__":
    checks()
