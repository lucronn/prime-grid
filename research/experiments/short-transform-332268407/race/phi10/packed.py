"""Four folded scalar lanes per field for Phi_10(R^m), W=R^m.

Run nice -n 18 python3.13 -B packed.py to replay the small controls.
The target m is used only for arithmetic bounds and root-order checks.

At offset r put a=(x_r,-x_{r+m},x_{r+2m},-x_{r+3m},0). Each raw
output digit sums m signed differences of two five-point cyclic
convolution coordinates: W^5=-1 and sum_{j=0}^4 (-W)^j=0 allow us
to subtract coordinate 4. An offset wrap rotates the five coordinates
and changes the sign. Differences annihilate constants in either row.

Choose lifts of the five entries modulo R minimizing the squared norm
after removing their mean. A minimum has span < R: moving either
extreme by R toward the mean cannot improve the norm, so each entry
is within 2R/5 of the mean. Thus the five possible cuts of the sorted
residues suffice. Subtract the fifth lift, restoring its zero value.
For the zero-mean row, lowering the largest k entries by R and removing
the new mean cannot improve the norm either. Hence their sum is at most
R*k*(5-k)/10, the sum of the largest k entries of R/5*(-2,-1,0,1,2).

For any linear functional, sort the coefficients. Summation by parts
expresses the result on a similarly sorted, zero-mean row in terms
of the upper partial sums with nonnegative weights. Thus a permutation
of that five-entry bound maximizes the functional. Applying this twice
to each bilinear difference yields at most 18 R^2/25 by enumeration.
The final incoming carries perturb each entry by at most 4. With
|centered entry| <= 2R/5 the ten signed products add at most
10*(2*4*2R/5 + 4^2) = 32R + 160 to that bound per row pair.
"""

from itertools import permutations
import json
from math import isqrt, prod
from pathlib import Path
from random import Random
import sys

M = 1 << 20
RADICES = (713374297265545983033344, 715741689844967042711552)
# Prime, primitive fifth root, primitive M-th root.
FIELDS = (
    (907018241, 34084232, 877090376),
    (938475521, 250557856, 629767060),
    (943718401, 774714036, 48630206),
    (975175681, 664500571, 392662009),
    (985661441, 925019852, 289936572),
    (1053818881, 337334634, 973782742),
)
Q = prod(q for q, _, _ in FIELDS)
SIGNS = (1, -1, 1, -1)


def check(condition, name):
    if not condition:
        raise ValueError(name)


def extremes():
    # Rotate the first output index to zero. For fixed b, pair the
    # sorted differences with increasing a to maximize the dot product.
    vertices = list(permutations(range(-2, 3)))
    winners = []
    for step in range(1, 5):
        best = 0
        for b in vertices:
            diff = [b[-j] - b[(step-j) % 5] for j in range(5)]
            order = sorted(range(5), key=diff.__getitem__)
            value = sum((k-2)*diff[j] for k, j in enumerate(order))
            if value > best:
                best = value
                pair = ([order.index(j)-2 for j in range(5)], b)
        check(best == 18, "cyclic difference bound")
        winners.append(pair)
    return winners[-1]  # Difference of coordinates 0 and 4.


def mix(a, z, q):
    """Four times the 5-point DFT. Only four variable-by-constant products."""
    b, c = z + pow(z, -1, q), z*z + pow(z, -2, q)
    d, e = z - pow(z, -1, q), z*z - pow(z, -2, q)
    p, t = a[1]+a[4], a[2]+a[3]
    u, v = a[1]-a[4], a[2]-a[3]
    h = 2*e*(u+v)
    left, right = h + 2*(d-e)*u, h - 2*(d+e)*v
    mid, delta = 4*a[0]-p-t, (b-c)*(p-t)
    return [x % q for x in (4*sum(a), mid+delta+left, mid-delta+right,
                            mid-delta-right, mid+delta-left)]


def ntt(x, root, q):
    if len(x) == 1:
        return x
    even = ntt(x[::2], root*root % q, q)
    odd = ntt(x[1::2], root*root % q, q)
    twisted = [v*pow(root, i, q) for i, v in enumerate(odd)]
    return [(a+sign*b) % q for sign in (1, -1) for a, b in zip(even, twisted)]


def folded(x, psi, q):
    # Square A(V)+Z B(V) at V=Z^2=psi^(2j+1). Only an m-th root is needed.
    n = len(x)//2
    root = psi*psi % q
    even, odd = [ntt([v*pow(psi, i, q) % q for i, v in enumerate(x[t::2])],
                     root, q) for t in range(2)]
    a = [(u*u+pow(psi, 2*i+1, q)*v*v) % q for i, (u, v) in enumerate(zip(even, odd))]
    b = [2*u*v % q for u, v in zip(even, odd)]
    out = [0]*len(x)
    for t, row in enumerate((a, b)):
        inv = ntt(row, pow(root, -1, q), q)
        out[t::2] = [v*pow(psi, -i, q) % q for i, v in enumerate(inv)]
    return out  # Scaled by n.


def field_square(x, q, z, root):
    # Map the digit variable to z^(s/m) Z, Z^m=-1, for s=1,2,3,4.
    m = len(x)//4
    beta = pow(m, -1, 5)
    rows = []
    for r in range(m):
        a = [0]*5
        for j, sign in enumerate(SIGNS):
            a[(j+beta*r) % 5] = sign*x[r+j*m]
        rows.append(mix(a, z, q)[1:])
    lanes = [folded(lane, pow(root, M//m, q), q) for lane in zip(*rows)]
    out = [0]*len(x)
    scale = pow(4*4*4*5*(m//2), -1, q)
    for r, row in enumerate(zip(*lanes)):
        a = mix([0, *row], pow(z, -1, q), q)
        fifth = a[(4+beta*r) % 5]
        for j, sign in enumerate(SIGNS):
            out[r+j*m] = sign*(a[(j+beta*r) % 5]-fifth)*scale % q
    return out


def joint(row, radix):
    values = [(x*sign) % radix for x, sign in zip(row, SIGNS)] + [0]
    cuts = [[x + (radix if x < c else 0) for x in values] for c in values]
    best = min(cuts, key=lambda a: 5*sum(x*x for x in a)-sum(a)**2)
    centered = sorted((5*x-sum(best) for x in best), reverse=True)
    for k in range(1, 5):
        check(2*sum(centered[:k]) <= radix*k*(5-k), "joint centering")
    return [(x-best[4])*sign for x, sign in zip(best, SIGNS)]


def shift(x):
    # Multiplication by the digit variable, using W^4=-1+W-W^2+W^3.
    out = [0]+x[:-1]
    for j, sign in enumerate(SIGNS):
        out[j*(len(x)//4)] -= sign*x[-1]
    return out


def carry(y, radix, multiplier):
    """Apply the multiplier after CRT, with no restriction on its prime factors.

    Split multiplier*y = u+R*v+R^2*h with u,v centered. Since |y|<mR^2,
    |h|<=|multiplier|*m<R/4. Each shifted coordinate adds at most two
    terms (including the second shift for m>=2). Thus |z|<2R. The joint
    lift w satisfies |w|<R, giving |k|<=2 for z=w+R*k. Shift k once.
    """
    m = len(y)//4
    check(4*m*abs(multiplier) < radix, "multiplier out of range")
    u, v, h = [], [], []
    for c in y:
        upper, low = divmod(multiplier*c+radix//2, radix)
        high, mid = divmod(upper+radix//2, radix)
        u.append(low-radix//2)
        v.append(mid-radix//2)
        h.append(high)
    z = [a+b+c for a, b, c in zip(u, shift(v), shift(shift(h)))]
    w = [0]*len(z)
    for r in range(m):
        w[r::m] = joint(z[r::m], radix)
    k = [(a-b)//radix for a, b in zip(z, w)]
    check(max(map(abs, k)) <= 2, "large outgoing carry")
    return [a+b for a, b in zip(w, shift(k))]


def bound(radix, m):
    return m*(18*radix**2+25*(32*radix+160))//25


def integer(x, radix):
    result = 0
    for digit in reversed(x):
        result = result*radix + digit
    return result


def controls(radix, pair, weights):
    limit = (radix-1)//(4*M)
    check(2*bound(radix, M) < Q, "ambiguous CRT lift")
    rng = Random(radix)
    cases = 0
    peak = 0
    lengths = (2, 4, 8, 16, 32, 64)
    for m in lengths:
        w = radix**m
        modulus = w**4-w**3+w*w-w+1
        for orientation in (1, -1):
            # Force both extremal signed coefficients at position m-1.
            a, b = pair
            x = [sign*(row[t]-row[4])*scale*(radix//5)
                 for t, sign in enumerate(SIGNS)
                 for row, scale in ((a, 1), (b, orientation)) for _ in range(m//2)]
            for step, multiplier in enumerate((limit, -limit, 1, 3, 257, rng.randrange(-limit, limit))):
                residues = [field_square(x, *field) for field in FIELDS]
                y = [sum(c*v for c, v in zip(weights, row)) % Q for row in zip(*residues)]
                y = [v-Q if 2*v > Q else v for v in y]
                # Independent ordinary product before the cyclotomic reduction.
                raw = [0]*(9*m)
                for i, left in enumerate(x):
                    for j, right in enumerate(x):
                        raw[i+j] += left*right
                direct = [raw[i]-raw[i+5*m]-SIGNS[i//m]*raw[4*m+i%m] for i in range(4*m)]
                check(y == direct and max(map(abs, y)) <= bound(radix, m), "raw square")
                if step == 0:
                    check(y[m-1] == orientation*m*18*(radix//5)**2, "extremal square")
                peak = max(peak, max(map(abs, y)))
                expected = multiplier*pow(integer(x, radix), 2, modulus) % modulus
                x = carry(y, radix, multiplier)
                check(integer(x, radix) % modulus == expected, "carried residue")
                cases += 1
    return dict(radix=radix, max_abs_multiplier=limit, max_abs_coefficient=bound(radix, M),
                bound_over_Q=bound(radix, M)/Q, lengths=lengths, small_squares=cases,
                peak_small_coefficient=peak)


def evaluate():
    weights = []
    for q, z, root in FIELDS:
        check(2 < q < 2**30 and all(q % p for p in range(2, isqrt(q)+1)), "field prime")
        check(pow(z, 5, q) == 1 and z != 1 and pow(root, M//2, q) == q-1, "root order")
        weights.append((Q//q)*pow(Q//q, -1, q))
    pair = extremes()
    return dict(m=M, fields=FIELDS, Q=Q, cyclic_max_numerator=18, cyclic_denominator=25,
                targets=[controls(r, pair, weights) for r in RADICES])


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "usage: packed.py [--record]")
    result = evaluate()
    path = Path(__file__).with_suffix(".json")
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if sys.argv[1:]:
        with path.open("x") as dest:
            dest.write(data)
    check(data == path.read_text(), "recorded results differ")
    for target in result["targets"]:
        print(target["radix"], target["small_squares"], target["bound_over_Q"])
