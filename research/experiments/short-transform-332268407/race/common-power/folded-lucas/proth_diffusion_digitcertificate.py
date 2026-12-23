"""A finite mod-three certificate excluding entire inverse columns.

All arrays refer to the small auxiliary polynomials. No 100-million-digit
input is constructed. The accompanying derivation gives the integer lift.
"""

from collections import Counter
from math import gcd

from flint import nmod_mat, nmod_poly

T = 55_365_473
M = 332_192_807
assert 6*T == M+31


def powers_mod_three(highest):
    """Reduce r^b to degree <2 in r. Index x^a r^d by m=2a+d."""
    current = Counter({(0, 0): 1})
    following = Counter({(0, 1): 1})
    for _ in range(highest+1):
        yield current
        new = Counter()
        for (i, m), value in current.items():
            new[i-1, m+4] += value
            new[i-2, m+6] += value
            new[i-2, m] -= value
        for (i, m), value in following.items():
            new[i-1, m] += value
            new[i-2, m+2] += value
        current = following
        following = Counter({k: v % 3 for k, v in new.items() if v % 3})


def locations(w):
    """All possible output locations, including terms that vanish mod 3."""
    cancel = []
    remainder = []
    for h in range(w, -4*w-1, -3):
        for i in range(-2*w, h//2+1):
            m = h-2*i
            if i >= 0 or (3*w-4)*i+(w-2)*m > 0:
                cancel.append((i, m))
            else:
                remainder.append((i, m))
    return cancel, remainder


def check_rank(w, cancel):
    keys = []
    columns = []
    for b, reduced in enumerate(powers_mod_three(w)):
        for h in range(w, -1, -3):
            for a in range(3):
                shift = h-b-2*a
                if shift < 0 or shift % 2:
                    continue
                i = shift//2
                keys.append((i, a, b))
                columns.append([reduced[j-i, m-2*a] for j, m in cancel])
    assert len(cancel)+2 == len(keys)
    matrix = nmod_mat(columns, 3).transpose()
    basis, dimension = matrix.nullspace()
    assert dimension == 2
    variable = nmod_poly([0, 1], 3)
    polynomials = []
    for index in range(2):
        poly = nmod_poly([0], 3)
        for j, (i, a, b) in enumerate(keys):
            if i == 0 and basis[j, index]:
                assert (w+a-b) % 3 == 0
                poly += int(basis[j, index])*variable**((w+a-b)//3)*(1-variable)**b
        polynomials.append(poly)
    assert polynomials[0].gcd(polynomials[1]).degree() == 0
    assert max(p.degree() for p in polynomials) == w
    return keys, [p.degree() for p in polynomials]


def certify(w, offset_bits=None):
    """For ±1 use the sharper norm. Otherwise bound |c| by 2^offset_bits."""
    cancel, remainder = locations(w)
    keys, degrees = check_rank(w, cancel)
    simple = offset_bits is None
    z = 0 if simple else offset_bits
    per_power = 3 if simple else 3*z+5
    height = sum(29*(b//2)+per_power*b for _, _, b in keys)
    overhead = height+(len(keys)-1).bit_length()+1
    determinant_bits = 2*w*(overhead+(2 if simple else 6*z+7)*w)
    assert determinant_bits < T
    penalty = 0 if simple else z+2
    extra = 2*w*z
    limit = min((-i*T-overhead-extra)//m for i, m in remainder if m)-penalty
    assert 3*limit < T and 4*limit+29 < 2*T and 2*limit+16 < T
    assert max(i*T+m*(limit+penalty)+extra+overhead for i, m in remainder) <= 0
    print("w, z, columns, rank, degrees, H, resultant bits, offset limit",
          w, offset_bits, len(keys), len(cancel), degrees, height, determinant_bits, limit)
    return limit


def small_controls():
    """Verify the exact normalized identity on direct inverses at small powers."""
    checked = eligible = 0
    for t in (7, 9, 11):
        B = 1 << t
        for c in range(-11, 12):
            if gcd(c, 6) != 1:
                continue
            for u in range(-12, 13):
                for a in range(B//4, B//2):
                    d = c+B*u+B**2*a
                    e = pow(d, -1, B**4)
                    if e >= 4*d or e <= d or d*e % 3 != 2:
                        continue
                    b, rem = divmod(c*c*e-c+B*u, B**2)
                    assert rem == 0
                    j, rem = divmod(c*(a+b)-u*u, B)
                    assert rem == 0
                    r, rem = divmod(j+u*(b-a), B)
                    assert rem == 0
                    x = u*u
                    # Multiply the normalized curve by c^6 B^2, using n=d*e.
                    lhs = c*c*(B*r-j)**2
                    rhs = x*(B*j+x)**2+4*c*c*x*r-4*c**4*x*((d*e-1)//B**4)
                    assert lhs == rhs
                    assert (j-x+1) % 3 == 0
                    checked += 1
                    if u % 3 == 0:
                        assert j % 3 == 2
                        eligible += 1
    assert eligible > 0
    print("Small inverse pairs, u divisible by three", checked, eligible)


if __name__ == "__main__":
    small_controls()
    assert certify(60) == 18_241_837
    for degree, bits in ((42, 16), (30, 100), (20, 512), (14, 2048), (8, 16384)):
        certify(degree, bits)
