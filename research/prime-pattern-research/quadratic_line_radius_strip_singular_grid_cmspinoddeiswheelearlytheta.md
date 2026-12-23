# Reconstructing a supplied theta section from its binary moments

## Question and controls · 2026-12-19

Start from the [tilted product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
at the supplied signed address. Can a fixed number of series
per precision level recover the children of **one specified**
coordinate residue without traversing neighboring residues?
Test the equation of the two squares as well as a general
quadratic section. Require exact equality with direct signed
counts and direct series enumeration on every tested input.
Drop the odd selector, the scalar factors in the moment law,
and the specified leading child as separate controls. After
the first check, test a smaller reconstruction using only
one scalar equation per coordinate on arbitrary normalized
vectors. No labels, ranking or fitted parameters enter the
identities.

## One norm digit consumes an entire four-way lift

Write \(\pi=\sqrt2,\ \mathcal O=\mathbb Z[\pi],\
\epsilon=1+\pi,\ \lambda=3+\pi,\ \alpha=h+t\pi\). Let
\(u=b+a\pi,\ v=g+f\pi\) with \(b,g\) odd. The target is
\[
 F(u,v)=(u^2+3v^2)/2=\alpha,\qquad N=h^2-2t^2>0.
\]
Use \(h=\pm1\bmod8\) and \(t\) odd. Write \(T(h,t)\) for
the integer multiplicity with \(b,g>0\). Every signed solution
has \(a,f\) of opposite parity by the coefficient of \(\pi\).
Thus \(u=\epsilon v\bmod2\), with both residues units. Put
\[
 P=(\epsilon u+3v)/2,\qquad Q=(u-\epsilon v)/2 .
\]
Both coordinates lie in \(\mathcal O\). Since
\(\epsilon^2+3=2\lambda\), the transformed equation and inverse are
\[
 P^2+3Q^2=\lambda\alpha,\qquad
 (u,v)=(\epsilon P+3Q,\ P-\epsilon Q)/\lambda.                 \tag{1}
\]
The inverse is integral precisely on the line
\(P=\epsilon Q\bmod\lambda\). Reduction of (1) modulo \(\pi\)
gives \(P+Q=1\bmod\pi\), so the inverse has \(b,g\) odd.
The line count is \(4T(h,t)\) by independent whole signs on
\(u,v\). When \(7\nmid N\), reduction modulo \(\lambda\)
gives exactly one of the lines \(P=\pm\epsilon Q\) since
\(\mathcal O/(\lambda)=\mathbb F_7\) and their intersection
would force \(\lambda^2\mid\lambda\alpha\).
Changing the sign of \(Q\) exchanges the lines. The unrestricted
integer count then gives \(8T(h,t)\), so its residue modulo
16 gives the desired parity. For \(h=15,t=5\) the intersection
contains \(P=\lambda\pi,\ Q=\lambda\), since
\(\alpha=5\lambda\). Here subtracting the intersection is
essential. A shear with no odd selector works at every slot by taking
\[
 p=Q,\quad q=v,\qquad \alpha=2p^2+2\epsilon pq+\lambda q^2 .
\]
Reduction modulo \(\pi\) forces \(q\) a unit there and
\(u=2p+\epsilon q\) then has the required parity.

Fix a low class \(u,v\bmod L\), \(L=2^s,\ s\ge2\), using
particular representatives. Suppose it passes the target
modulo \(L\). For next digits \(l,m\in\mathcal O/2\),
\[
 F(u+Ll,v+Lm)=F(u,v)+L(ul+3vm)\pmod {2L}.
\]
Every unit of \(\mathcal O/2\) squares to one, so the new
target is equivalent to
\[
 m=\epsilon l+\delta\bmod2,\qquad
 \delta=v(\alpha-F(u,v))/L\bmod2 .
\]
All four allowed choices have the **same** \(P,Q\bmod L\).
Their changes from the initial representatives are
\(L(3\delta,-\epsilon\delta)/2\bmod L\). The four target
digits yield distinct pairs. Conversely the inverse in (1)
has unit denominator modulo \(L\) and recovers the fixed low
class. For any higher representative of the transformed pair,
the inverse gives the prescribed next norm digit by the same
calculation. Use the line at seven to recover integral points,
or use \(p,q\) and the single shift
\(L(-\epsilon\delta,0)/2\bmod L\) for the shear.
The calculation applies to each signed slot before summing a
wheel progression. Its input includes the low class.

## A fixed number of sections for one supplied class

Let \(z\in\mathbb Z^d\) and let \(H(z)\) be an integral
homogeneous quadratic form, or a tuple of such forms with
a positive definite energy. Write \(w^{H(z)}\) for the
monomial, allowing signed address exponents. Work over
\(\mathbb F_2\), with an energy defining finite truncations.
Use \(G=(\mathbb F_2)^d\) and a power of two \(M\ge2\). Set
\[
 U_a(M)=\sum_{z=a\bmod M} w^{H(z)},\qquad
 X_a^M(k)=U_{a+Mk}(2M),\qquad k\in G .
\]
Residue representatives may be any integers. Keep the **same**
integer vector \(a\) throughout the ascent, including its high
bits, so the previous vector already has
\(X_a^{M/2}(j)=U_{a+Mj/2}(M)\).
For \(j\ne0\) define
\[
 D_j=\sum_{\substack{z=j\bmod2\\\text{one of }z,-z}}
          w^{H(z)}
     =\sum_{k\in G/\langle j\rangle}U_{j+2k}(4),\qquad
 B_j(x)=\sum_{k\in G/\langle j\rangle}x_k x_{k+j}.
\]
Use one representative of each coset in either sum. Negation
at modulus four swaps the classes indexed by \(k,k+j\).
A generalization of the [unary rotation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunarytower.md)
is
\[
 \boxed{\quad B_j(X_a^M)=X_a^{M/2}(j)^2 D_j^{M^2/2}.\quad}     \tag{2}
\]
Indeed the left side counts unordered pairs \(m,n\) in
\(a\bmod M\) whose lifts differ by \(j\). The half-sum \(r\)
and half-difference \(s\) have exactly the restrictions
\[
 r=a+Mj/2\bmod M,\qquad s=Mj/2\bmod M,\qquad s\sim-s .
\]
Conversely \(r\pm s\) recover the unordered pair. The energy
and every quadratic marker add to \(2H(r)+2H(s)\).
Write \(s=(M/2)z\) and use Frobenius on both sums. Even if
\(D_j=0\), equation (2) needs no division by \(D_j\).

### Polarization and the missing scalar

For binary group convolution \(*\), write \([k]\) for a basis
element and \(A(x)=\sum_i x_i\) for augmentation. For every
commutative coefficient ring of characteristic two,
\[
 B_j(x*y)=A(x)^2B_j(y)+A(y)^2B_j(x).                            \tag{3}
\]
Expand \(x*y=\sum_i x_i([i]*y)\). Diagonal terms contribute
\(\sum_i x_i^2 B_j(y)\) by translation invariance.
For an unordered pair \(i\ne k\) the cross coefficient is
\(\sum_l y_{l+i}y_{l+j+k}\). It is zero unless \(i+k=j\)
by pairing terms, and then equals \(A(y)^2\).
This proves both scalar factors. In particular on vectors of
augmentation one the moments add under convolution.

Assume the least energy in \(a\bmod M\) is unique and its
lift has label \(k_*\). Divide out the leading monomial of
\(U=U_a(M)=X_a^{M/2}(0)\) before taking its unit inverse.
Then \(x=X_a^M/U\) has constant vector \([k_*]\) and
\[
 R_j=B_j(x)=X_a^{M/2}(j)^2D_j^{M^2/2}/U^2
\]
has strictly positive order. One constructive solution is
\[
 x=[k_*]*\prod_{j\ne0}^{*}
       \big((1+\ell_j)[0]+\ell_j[j]\big),\qquad
 \ell_j=\sum_{r\ge0}R_j^{2^r}.
\]
Each factor contributes only \(\ell_j+\ell_j^2=R_j\) at
its own nonzero moment by (3). The following inverse proves
uniqueness and saves most of these scalar solves.

### Only one scalar solve per coordinate

Identify group elements with subsets of \(\{1,\ldots,d\}\).
Use the superset sums
\[
 z_S=\sum_{k\supseteq S}x_k,\qquad
 C_S=\sum_{j\supseteq S}R_j\quad(S\ne\varnothing).
\]
Here \(z_\varnothing=1\). For \(i\in S\) the exact equations are
\[
 \begin{aligned}
 C_{\{i\}}&=z_{\{i\}}+z_{\{i\}}^2,\\
 C_S&=\sum_{i\in A\subseteq S} z_A z_{S\setminus A}
                                  &&(|S|\ge2).                 \tag{4}
 \end{aligned}
\]
Indeed \(C_S\) counts pairs differing in every bit of \(S\).
Orient the pair by requiring \(k_i=1,l_i=0\) and expand the
other constraints \(\prod_{r\in S\setminus\{i\}}(k_r+l_r)\).
This gives the second sum plus
\(\sum_{i\in A\subseteq S}z_A z_{(S\setminus A)\cup\{i\}}\).
The extra sum cancels by the involution
\(A\mapsto(S\setminus A)\cup\{i\}\) when \(|S|\ge2\).
For the singleton the extra term is its square.

Take the singleton root with constant bit \(1_{i\in k_*}\)
by summing the Frobenius powers of \(C_{\{i\}}\) and adding
that bit. For a larger \(S\), the \(A=S\) term in (4) is
\(z_S\) and the other terms are already known. Applying the
superset transform again recovers \(x\), since this transform
squares to the identity in characteristic two. Multiplying
by \(U\) finishes the step. Over a field the kernel on
augmentation-one vectors consists exactly of \([k]\).
At zero moments the singleton coordinates are bits and
inductively \(z_S=\prod_{i\in S}z_{\{i\}}\), since the
number of proper subsets contributing in (4) is odd.

Starting with \(X_a^2\) and \(D_j\) at modulus four, each
level uses \(d\) scalar Artin–Schreier solves, one common
unit inverse, \(O(2^d)\) normalization and moment products,
\(O(d2^d)\) additions for the two transforms and
\((3^d-2^{d+1}+1)/2\) higher cross products, one in rank
two and 25 in rank four. The live state has \(O(2^d)\)
series, counting the precomputed \(D_j\). These bounds count
series operations, including the roots as operations. Even
a single product may combine many coefficients.

## Applying the recurrence and pricing its inputs

For an individual factor take \(H(b,a)=(b^2+2a^2,ab)\).
A coefficient \((n,x)\) fixes \(b^2,2a^2\) as the two roots
of \(Y^2-nY+2x^2=0\). Test \(n^2-8x^2\) for a square,
check both root assignments and the signed residue. A nonzero
square cannot be twice a square, so the only ambiguity in a
valid pair is whole sign. One can thus supply individual
coefficients at level four directly. Choosing \(b=1\bmod4\)
in place of \(b>0\) selects exactly one sign of each odd pair.

For the full product take the two sums of energy and signed
address with weights \(1,3\). Choosing \(b=g=1\bmod4\)
selects the two signs independently. At a known height branch
the two parities of \(a,f\) are prescribed, leaving four
modulus-four classes. Thus sign handling already works over
the binary field in the original coordinates. In contrast,
the integer counts divided by four or eight in (1) require the
corresponding extra precision before reduction.

For a supplied class with \(b\) odd and \(M\ge4\) the possible
ties in energy can be resolved rigorously. In rank four let
\(H_0=b^2+2a^2+3g^2+6f^2\), put \(\eta=2^{1/5}/16\)
and use an additional energy
\[
 E=H_0+\eta b^2+\eta^2ba+\eta^3bg+\eta^4bf .
\]
Use the first three terms in rank two with its own \(H_0\).
The perturbation has absolute value below \(0.08H_0\) by
\(2|xy|\le x^2+y^2\). The powers through degree four are
rationally independent, so equality fixes \(b^2,ba,bg,bf\)
and thus the entire tuple up to whole sign. The coset excludes
the other sign. This ordered series has finite support below
every bound, as does its leading-monomial normalization.
A minimum can be found in a bounded box in units of \(M\)
using centered representatives and the two energy bounds.
The extra energy can be discarded after reconstruction at a
physical height, where the sum is finite. Its computation,
merging the tags, and precision lost to normalization must
all be charged. In particular the rank-four tags can retain
individual representations.

The step above targets a supplied **coordinate** class.
The supplied height and high address determine a norm class.
The four-to-one digit rule uses that norm, but still takes
a coordinate prefix as input. Finding the needed prefixes
and extracting the joint coefficient without expanding
the series are unresolved. The [joint continuation bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyjoint.md)
applies to methods retaining all next-block tests.
A decisive next test is to commute the supplied norm
coefficient functional through (4), counting the distinct
lower-level coefficient requests for products and inverses,
including unsuccessful requests. Compare those counts with
the [disjoint high lifts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsplithigh.md)
on the same signed targets.

For the [108-call plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular.md), the
conditional lower .5000453933 assumes the reader works
within its error and time allowances. After the 75-day
reserve, setup, proof and independent replay, all reads
together have 15,612,801–17,612,443 T4 seconds, including
input generation, extraction, checking and retries.
Production throughput remains unknown. There is no
measured enrichment or change to the [direct fallback](quadratic_line_radius_strip_singular_grid_shortscan.md)
projection of 202,324–232,570 single-T4 years for 50%.

## Direct checks and replay

The first local run used only integer counts and binary
polynomials represented by bitsets. The two direct energy
cutoffs are exhaustive because the test forms dominate
\(16.5\sum x_i^2\) and \(2.5\sum x_i^2\), respectively.
In the norm comparison \(3h+2t<5h\) and \(2h<5h\), so both
counts fit the same box. Every one of the 216 convolution
identities held. Omitting the two scalar factors changed 167.
All 36 norm-digit bins contained four lifts collapsing to
one pair. Direct enumeration and (2) matched on 54 moments,
52 with a nonzero split, and the first reconstruction
matched all 125,344 truncated coordinate bits. Changing the
leading child failed in all ten cases. All 134 included
signed slots prime to seven matched the unrestricted count.
On the separately tested multiples of seven the unrestricted
rule failed 22 times, while the line rule held throughout.
The run used 0.11 M4 CPU seconds, 0.13 wall seconds and
20,676,608 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B - <<'PY'
from collections import Counter
from itertools import product
from math import isqrt

stats = Counter()

def mul(x, y, mask):
    z = 0
    while x:
        digit = x & -x
        x ^= digit
        z ^= y << (digit.bit_length()-1)
    return z & mask

def power(x, scale, mask):
    z = 0
    while x:
        digit = x & -x
        x ^= digit
        degree = scale*(digit.bit_length()-1)
        if degree >= mask.bit_length():
            break
        z ^= 1 << degree
    return z

def xor(terms):
    value = 0
    for term in terms:
        value ^= term
    return value

def moment(a, j, mask):
    return xor(mul(x, a[i ^ j], mask) for i, x in enumerate(a) if i < (i ^ j))

def conv(a, b, mask):
    return [xor(mul(x, b[i ^ j], mask) for i, x in enumerate(a)) for j in range(len(a))]

def check_group():
    for size in (4, 16):
        for seed in range(12):
            a = [(seed+5*i*i+3*i+7) & 15 for i in range(size)]
            b = [(seed*3+i*i+7*i+seed*i+1) & 15 for i in range(size)]
            a[0] ^= xor(a) ^ (seed % 3)
            b[0] ^= xor(b) ^ ((seed+1) % 4)
            c = conv(a, b, 15)
            for j in range(1, size):
                left = moment(c, j, 15)
                right = mul(power(xor(a), 2, 15), moment(b, j, 15), 15)
                right ^= mul(power(xor(b), 2, 15), moment(a, j, 15), 15)
                assert left == right
                stats["moments"] += 1
                stats["unscaled error"] += left != (moment(a, j, 15) ^ moment(b, j, 15))

def check_lift(dim, cap, bound, form, centers, levels):
    pts = []
    for z in product(range(-bound, bound+1), repeat=dim):
        exponent = form(*z)
        if exponent < cap:
            pts.append((z, exponent))
    def vec(c, m):
        a = [0]*(1 << dim)
        for z, exponent in pts:
            if all((x-y) % m == 0 for x, y in zip(z, c)):
                i = sum((((x-y)//m) & 1) << k for k, (x, y) in enumerate(zip(z, c)))
                a[i] ^= 1 << exponent
        return a
    base = [0]*(1 << dim)
    for z, exponent in pts:
        if z > tuple(-x for x in z):
            base[sum((x & 1) << k for k, x in enumerate(z))] ^= 1 << exponent
    cutoff = (1 << cap)-1
    for c in centers:
        for m in levels:
            parent = vec(c, m//2)
            a = vec(c, m)
            total = xor(a)
            order = (total & -total).bit_length()-1
            assert 0 <= 2*order < cap
            mask = (1 << (cap-2*order))-1
            lead = [i for i, x in enumerate(a) if (x >> order) & 1]
            assert len(lead) == 1
            assert all(x & ((1 << order)-1) == 0 for x in a)
            den = power(total >> order, 2, mask)
            inverse = 1
            residual = den ^ 1
            while residual:
                inverse = mul(inverse, residual ^ 1, mask)
                residual = power(residual, 2, mask)
            assert mul(den, inverse, mask) == 1
            out = [0]*len(a)
            out[lead[0]] = 1
            for j in range(1, len(a)):
                rhs = mul(power(parent[j], 2, cutoff), power(base[j], m*m//2, cutoff), cutoff)
                assert moment(a, j, cutoff) == rhs
                split = mul(rhs >> (2*order), inverse, mask)
                assert split & 1 == 0
                root = 0
                while split:
                    root ^= split
                    split = power(split, 2, mask)
                out = [x ^ mul(root, x ^ out[i ^ j], mask) for i, x in enumerate(out)]
                stats["rotations"] += 1
                stats["zero multiplier"] += base[j] == 0
                stats["nonzero split"] += bool(root)
            out = [mul(x, total >> order, mask) for x in out]
            assert out == [(x >> order) & mask for x in a]
            stats["recovered coefficients"] += len(a)*mask.bit_length()
            stats["wrong leading lift"] += out != [out[i ^ 1] for i in range(len(a))]

def check_digits():
    for L in (4, 8, 16):
        for b, a, g, f in ((1,0,1,1), (3,1,1,0), (1,-1,3,2)):
            bins = {}
            for i,j,k,l in product(range(2), repeat=4):
                B,A,G,F = b+L*i,a+L*j,g+L*k,f+L*l
                key = ((B*B+2*A*A+3*G*G+6*F*F)//2 % (2*L), (B*A+3*G*F) % (2*L))
                val = tuple(x//2 % L for x in (B+2*A+3*G,B+A+3*F,B-G-2*F,A-G-F))
                bins.setdefault(key, []).append(val)
            assert len(bins) == 4
            assert all(len(row) == 4 and len(set(row)) == 1 for row in bins.values())
            assert len({row[0] for row in bins.values()}) == 4
            stats["digit bins"] += len(bins)

def transform():
    n = 64
    bound = 5*n
    pairs = [(b, a, b*b+2*a*a) for b in range(-isqrt(bound), isqrt(bound)+1)
             for a in range(-isqrt(bound//2), isqrt(bound//2)+1) if b*b+2*a*a <= bound]
    original, changed, line = Counter(), Counter(), Counter()
    for (b, a, s), (g, f, r) in product(pairs, repeat=2):
        e = s+3*r
        if e > bound:
            continue
        w = 2*(b*a+3*g*f)
        if b > 0 and g > 0 and b % 2 and g % 2 and w % 2 == e % 2 == 0:
            original[e//2, w//2] += 1
        changed[e, w] += 1
        if (b-3*a+2*g-6*f) % 7 == 0:
            line[e, w] += 1
    for h in range(1, n+1):
        if h % 8 not in (1, 7):
            continue
        for t in range(-h, h+1):
            norm = h*h-2*t*t
            if t % 2 == 0 or norm <= 0 or norm % 3 != 1:
                continue
            key = 3*h+2*t, h+3*t
            old = original[h, t]
            assert line[key] == 4*old
            if norm % 7:
                assert changed[key] == 8*old
                stats["norm slots"] += 1
            else:
                stats["ignored seven"] += changed[key] != 8*old

check_group()
check_digits()
check_lift(2, 4096, 16, lambda b,a: 17*(b*b+2*a*a)+b*a,
           [(1,0),(3,2),(5,-2),(7,4)], (4,8))
check_lift(4, 224, 10, lambda a,b,c,d: 4*(a*a+b*b+c*c+d*d)+2*a*b+b*c+c*d,
           [(1,0,0,1),(1,1,1,1)], (4,))
transform()
print(dict(stats))
PY
~~~

The second run tested (4) directly on 120 normalized
vectors through rank four, using 392 singleton solves and
checking 16,320 recovered bits. The higher-order correction
was nonzero 848 times. Exhausting the 138 binary inputs
of augmentation one through rank three gave exactly the
14 basis vectors in the respective kernels. It used
0.02 M4 CPU seconds, 0.03 wall seconds and 16,171,008
bytes peak RSS. Both runs together used 0.13 CPU and
0.16 wall seconds. These are finite checks of exact
identities with independently enumerated controls.
External replication and full-size extraction costs are
open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B - <<'PY'
from collections import Counter
from itertools import product
from math import isqrt

stats = Counter()

def mul(x, y, mask):
    z = 0
    while x:
        digit = x & -x
        x ^= digit
        z ^= y << (digit.bit_length()-1)
    return z & mask

def power(x, scale, mask):
    z = 0
    while x:
        digit = x & -x
        x ^= digit
        degree = scale*(digit.bit_length()-1)
        if degree >= mask.bit_length():
            break
        z ^= 1 << degree
    return z

def xor(terms):
    value = 0
    for term in terms:
        value ^= term
    return value

def moment(a, j, mask):
    return xor(mul(x, a[i ^ j], mask) for i, x in enumerate(a) if i < (i ^ j))

from random import Random

def supersets(x):
    out = list(x)
    bit = 1
    while bit < len(out):
        for i in range(len(out)):
            if not (i & bit):
                out[i] ^= out[i | bit]
        bit <<= 1
    return out

rng = Random(1962026)
mask = (1 << 12)-1
for d in range(1, 5):
    n = 1 << d
    for lead in range(n):
        for _ in range(4):
            x = [rng.getrandbits(11) << 1 for i in range(n)]
            x[lead] ^= xor(x) ^ 1
            b = [0] + [moment(x, j, mask) for j in range(1,n)]
            c = supersets(b)
            z = [1]+[0]*(n-1)
            for s in range(1, n):
                i = s & -s
                r = c[s]
                if s == i:
                    z[s] = int(bool(lead & i))
                    while r:
                        z[s] ^= r
                        r = power(r, 2, mask)
                    stats["scalar roots"] += 1
                else:
                    a = (s-1) & s
                    while a:
                        if a & i:
                            r ^= mul(z[a], z[s ^ a], mask)
                        a = (a-1) & s
                    z[s] = r
                    stats["cross correction"] += z[s] != c[s]
            assert supersets(z) == x
            stats["recovered bits"] += n*12
            stats["vectors"] += 1
    if d <= 3:
        for v in range(1 << n):
            x = [(v >> i) & 1 for i in range(n)]
            if xor(x) != 1:
                continue
            kernel = all(moment(x, j, 1) == 0 for j in range(1,n))
            assert kernel == (sum(x) == 1)
            stats["binary inputs"] += 1
            stats["kernel"] += int(kernel)
print(dict(stats))
PY
~~~
