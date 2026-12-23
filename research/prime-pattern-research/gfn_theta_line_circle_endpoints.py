"""Endpoint costs for the fixed signed tree and geometric alternatives."""

from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import accumulate
from math import comb

from gfn_theta_line_circle_cofactor import N, up
from gfn_theta_line_circle_euler_read import convolve, unary
from gfn_theta_line_circle_geometric import CAP, FIXED, unequal
from gfn_theta_line_circle_local import RISK, score
from gfn_theta_line_circle_prefix import first


def endpoints(values):
    sums = list(accumulate(values, initial=0))
    weighted = list(accumulate(sums))
    return sums, weighted


def rows():
    terms = tags = wrong = 0
    for h in (160, 640, 1120):
        start, step = h//16, 3*h//16
        # Construct the entire scaled product, then extract the progression.
        left, right = unary(start+63*step)
        data = convolve(left, right, start+63*step)
        exact = data[start::step]
        assert len(exact) == 64
        p, q = endpoints(exact)
        for b in range(1, 65):
            index = start+(b-1)*step
            for a in range(b):
                assert p[b]-p[a] == sum(exact[a:b])
                assert q[b]-q[a]-(b-a)*p[a] == sum((b-i)*exact[i] for i in range(a, b))
                terms += 1
            geo = sum(5**j*data[index-j*step] for j in range(b))
            for bits in (11, 12):
                expansion = sum((4**u)*sum(comb(j, u)*exact[b-1-j] for j in range(u, b))
                                for u in range((bits+1)//2))
                assert (geo-expansion) % (1 << bits) == 0
                wrong += (geo-expansion+4**5*sum(comb(j, 5)*exact[b-1-j]
                                                for j in range(5, b))) % (1 << bits) != 0
                tags += 1
    assert wrong
    print("Interval checks, geometric terms, truncated errors", terms, tags, wrong)


def ramps():
    checks = wrong = uneven = 0
    for w in (192, 272, 288, 408, 432, 512):
        for before in (-13, 0, 10, 21):
            for position in range(w):
                for sign in (-1, 1):
                    p = before
                    q = 11*before-23
                    start = 2*q-p
                    end = 2*(q+w*p+sign*(w-position))-(p+sign)
                    assert start % 2 == p % 2 and end % 2 == (p+sign) % 2
                    delta = end-start-2*w*(start % 2)
                    magnitude = min(delta % (4*w), -delta % (4*w))
                    assert w-(magnitude+1)//2 == position
                    checks += 1
                    if w == 512:
                        wrong += min(delta % 1024, -delta % 1024) != magnitude
                    else:
                        uneven += min(delta % 2048, -delta % 2048) != magnitude
    assert wrong and uneven
    print("Ramp checks, shorter and uneven binary errors", checks, wrong, uneven)


def fixed():
    lengths = (1536, 1024, 1536)
    cuts = list(accumulate(lengths, initial=0))
    tests = wrong = noise = 0
    for index in range(4096):
        outer = sum(index >= b for b in cuts[1:])
        widths = [lengths[outer]*f//64 for f in (17, 12, 18, 17)]
        inner = list(accumulate(widths, initial=cuts[outer]))
        child = sum(index >= b for b in inner[1:])
        a, b = inner[child:child+2]
        width = b-a
        for sign in (-1, 1):
            for old in (0, 37, -6):
                # Several even contaminants outside the leaf. All vanish in the tags.
                def prefix(x):
                    return old+sign*(x > index)+8*(x > 32 and a > 32)-16*(x > 4000 and b <= 4000)

                first_word = (2*prefix(cuts[-1])-prefix(cuts[1])-prefix(cuts[2])) % 4
                assert min(first_word, -first_word % 4) == outer
                second = 4*prefix(inner[-1])-prefix(inner[1])-prefix(inner[2])-2*prefix(inner[3])
                assert first(second) == child
                assert next(j for j in range(3) if (prefix(cuts[j+1])-prefix(cuts[j])) % 2) == outer
                assert next(j for j in range(4) if (prefix(inner[j+1])-prefix(inner[j])) % 2) == child
                # The earlier Q history is arbitrary. Its surviving drift is width*P(a).
                diff = width*prefix(a)+sign*(b-index)
                reply = (diff-width*(prefix(a) % 2)) % (2*width)
                assert b-min(reply, -reply % (2*width)) == index
                wrong += b-min(diff % (2*width), -diff % (2*width)) != index
                shifted = (reply+2) % (2*width)
                noise += b-min(shifted, -shifted % (2*width)) != index
                tests += 1
    print("Signed leaves, bad prefix corrections, unprotected noise", tests, wrong, noise)
    assert wrong and noise


def costs():
    # Rightmost cut is largest at every level. Compare paths within that last block.
    visits = sum(N-(N >> j) for j in range(1, 12))
    assert visits == 10*N+4096
    outer = [N-4096, N-2560, N-1536, N]
    paths = []
    for a, b in zip(outer, outer[1:]):
        cuts = list(accumulate([(b-a)*k//64 for k in (17, 12, 18, 17)], initial=a))
        for v, w in zip(cuts, cuts[1:]):
            paths.append(visits+sum(outer[1:-1])+sum(cuts[1:-1])+v+w)
    print("Fixed and 23 parity literal cumulative visits", max(paths), 22*N+1)
    for depth in (13, 14, 15):
        width = N >> depth
        debit = up(RISK*CAP*(width-1))
        print("Parity depth, width, loss, nominal, .99", depth, width, float(debit),
              *(round(score(debit, rho), 12) for rho in (D(1), D(".99"))))
    low = 12*N+1024
    print("13 low plus two high literal visits", low+2*N-512)
    print("14 parity plus two Q literal visits", 13*N+512+2*N-512)


def layouts():
    # Independent cut reconstruction by the valuation of the boundary index.
    checked = 0
    for values, high in ((FIXED*1024, (11, 11, 12, 12)),
                         (unequal(Fraction(3, 2)), (12, 12, 12))):
        assert len(values) == 16384 and sum(values) == N
        for j, w in enumerate(values):
            for edge in (j, j+1):
                if not edge or edge == len(values):
                    assert w == 1
                    continue
                delay = (edge & -edge).bit_length()-1
                cap = 1 if delay >= len(high) else 1 << (high[-1-delay]-2)
                assert w <= cap
                checked += 1
    print("Independently classified boundaries", checked)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 48
        rows()
        ramps()
        fixed()
        costs()
        layouts()
