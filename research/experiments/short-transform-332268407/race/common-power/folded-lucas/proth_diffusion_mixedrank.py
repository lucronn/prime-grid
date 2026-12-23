"""Scaling obstruction for the grouped raw response, after fixing the 230 terms."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bands import radix_rows, rank
from proth_diffusion_cartier import merged_basis, monomials
from proth_diffusion_mixed import SOLUTION
from proth_diffusion_mixedcheck import direct, upper_costs
from proth_diffusion_recode import combine, parity


def raw_powers():
    """Evaluate the zero-key row directly by multiplying odd-square series."""
    selected = combine((SOLUTION >> (64*j)) % (1 << 64) for j in range(8)) << 1
    squares = range(1, isqrt(64)+1, 2)
    power = 1
    word = 0
    for h in range(1, 65):
        power = combine(power << (j*j) for j in squares) % (1 << 65)
        word |= parity(power & selected) << h
    assert word == direct(SOLUTION, 1)[0, 0, 0]
    print("Active heights", list(monomials(word)))
    return list(monomials(word))


def base_table(heights):
    costs = upper_costs(128)
    bottom_up = radix_rows(128)
    support = []
    for u, row in enumerate(costs):
        assert row == bottom_up(u)
        for ell in range(1, 129):
            if sum((row >> (2*h-ell)) & 1 for h in heights if 2*h >= ell) % 2:
                support.append((u+2*ell, u, ell))
    bottom_up.cache_clear()
    support.sort()
    assert support[0] == (27, 25, 1) and support[1][0] == 30
    assert len(support) == 1013
    print("Nonzero base entries, first two", len(support), support[:2])
    return {(u, ell) for _, u, ell in support}


def grouped_entry(base):
    """Recurse on the units digit, using only the coarse order lower bound."""
    @cache
    def entry(depth, u, ell):
        if not depth:
            return int((u, ell) in base)
        if u+2*ell < (28 << depth)-1 or (u+ell) % 2:
            return 0
        result = 0
        for digit in range((-ell) % 4, u+1, 4):
            if not digit & ~(2*u+1):
                result ^= entry(depth-1, (u-digit)//2, (ell+digit)//4)
        return result

    return entry


def check_embedding(base, heights):
    entry = grouped_entry(base)
    direct_checks = recursive_checks = ones = 0
    for width in (1, 2, 4, 8, 16):
        scale = width**2
        depth = scale.bit_length()-1
        small = upper_costs(width**2)
        if width <= 4:
            full = radix_rows(128*scale**2)
        for x in range(width):
            u = 28*scale-3*width+x
            if width <= 4:
                polynomial = full(u)
            for v in range(width**2):
                ell = width**2-v
                expected = (small[x] >> v) & 1
                assert entry(depth, u, ell) == expected
                recursive_checks += 1
                ones += expected
                if width <= 4:
                    total = sum((polynomial >> (2*h*scale**2-ell)) & 1 for h in heights)
                    assert total % 2 == expected
                    direct_checks += 1
        if width <= 4:
            full.cache_clear()
        entry.cache_clear()
    assert (direct_checks, recursive_checks, ones) == (73, 4681, 87)
    print("Full, recursive, nonzero embedding entries", direct_checks, recursive_checks, ones)


def check_minors():
    """Check the two input orderings using the small polynomials and merged series."""
    for a in range(3, 11):
        width = 1 << (4*a)
        cut = 3*a
        n = 1 << a
        triangular = [sum(1 << (2*j) for j in monomials(z)) for z in range(n)]
        assert triangular == sorted(set(triangular))
        assert all((z << (2*a)) < 1 << cut for z in range(n))
        assert all((v << (4*a)) < width**2 for v in triangular)
        count = 1 << (a-2)
        values = [1]+[0]*(count//2)
        keep = (1 << count)-1
        for _ in range(cut):
            squares = [sum(1 << (2*i) for i in monomials(v)) for v in values]
            values = [combine(squares[r-d] << d for d in range(r+1)
                              if not d & ~(2*r+1)) & keep for r in range(count//2+1)]
        assert values == [v & keep for v in merged_basis(count)[:count//2+1]]
        assert rank(values) == count//2+1 and rank([v >> 1 for v in values]) == count//2
        assert ((count+1) << cut) < width
        high = {(2*width**2-(2 << (2*cut))-(w << (cut+2))) >> (4*a)
                for w in range(1, count)}
        assert len(high) == 1
        print("a, triangular order, retained merged rank", a, n, count//2)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    heights = raw_powers()
    base = base_table(heights)
    check_embedding(base, heights)
    check_minors()
    a = 10_381_024
    depth = 8*a
    assert 166_096_401-2*depth-7 == 10
    print("Target split, binary log lower bounds", depth+3, 4*a, a-3)
    print("CPU seconds", round(process_time()-start, 4))

