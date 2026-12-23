# An exact eta coefficient for the two-exponent rectangle

Write \(E(q)=\prod_{j\ge1}(1-q^j)\). For every positive k,
\[
 \boxed{[q^k]E(q)^4=2
         \quad\Longleftrightarrow\quad
        6k+1\text{ is prime and } k=2u^2\text{ for an integer }u.}
\]
The [rectangle](grid_parallel_pelldiskmiddenserectangle.md) has
\(n=1+2^a3^b\) with a even and b odd, so the square condition holds
at \(k=2^{a-1}3^{b-1}\). One common uniformly random **184-bit prime**
as coefficient modulus gives probability below \(2^{-129}\) of any
composite passing anywhere in the rectangle. The final base-five
order check proves any proposed prime.

The smooth index permits repeated zero sections, keeping every
second or third coefficient. For **every order** of these steps,
forming one intermediate section by a scalar sum of the original
matched Euler and Jacobi sections needs more than
\(2^{132056829}\) distinct products, even with cancellation.
The bound also holds modulo a random 192-bit prime with high
probability. It concerns reconstruction of the intermediate series.
Direct extraction of the final coefficient remains open.

[Replay](grid_parallel_pelldiskmiddenserecteta.py) ·
[Earlier quartic eta screen](grid_order_new_theta36.md) ·
[Gaussian counterpart](grid_parallel_sqjointcm.md)

## Why the coefficient is exact

Let \(A(n)=[q^n]qE(q^6)^4\), \(n=6k+1\). Euler's pentagonal identity
and Jacobi's triangular identity give
\[
 E(q)=\sum_{m\in\mathbf Z}(-1)^m q^{P_m},\quad P_m=m(3m-1)/2,\qquad
 E(q)^3=\sum_{j\ge0}(-1)^j(2j+1)q^{T_j},\quad T_j=j(j+1)/2 .
\]
Each contribution has \(s=|6m-1|,\ d=2j+1,\ s^2+3d^2=4n\).
Its weight is \(\chi_{12}(s)\chi_{-4}(d)d\), using the quadratic
characters of those discriminants. All positive odd solutions
occur once. Allow signs so \(s=d\bmod4\), and choose the common
sign to make \(x=(s+3d)/4>0\). The weight is unchanged by either
sign choice. With \(y=(d-s)/4\), this gives precisely the solutions
\(x^2+3y^2=n\) with x positive and y signed. The weight becomes
\(\chi_{-3}(x)(x+y)\), since \(s=x-3y,\ d=x+y\) and
\(\chi_{12}=\chi_{-3}\chi_{-4}\). The y terms cancel, including
the zero contribution when \(y=0\).

In the Eisenstein integers every ideal of norm n has one generator
\(x+y\sqrt{-3}\) with integral coordinates and \(x=1\bmod3\).
Indeed choose a generator equal to one modulo two, possible and
unique up to sign since the units cover the nonzero residues
modulo two. This gives integral coordinates with odd sum. The
condition on x fixes the sign. Conversely an integral-coordinate
element of odd norm is one modulo two. This normalization is
multiplicative, so \(A(n)\) sums the normalized generators, with
imaginary parts cancelling in conjugate pairs.

An inert prime p contributes zero for odd exponent and \(p^{e/2}\)
for even exponent e. For a split prime \(p=x^2+3y^2\), write
\(\alpha=x+y\sqrt{-3}\) in the normalization above and
\(\beta=\bar\alpha\). The factor at \(p^e\) is
\[
 U_{e+1}=\frac{\alpha^{e+1}-\beta^{e+1}}{\alpha-\beta}.
\]
This is the sum over the allocations of e between the two prime
ideals. It never vanishes, since those ideals are distinct and
\(\alpha/\beta\) cannot be a unit of finite order. In particular,
**every represented n has a nonzero integer coefficient**, even
if some summands cancel.

The Lucas pair has even nonzero trace \(2x\), prime norm \(p>3\)
coprime to the trace, and \(|2x|\le 2\sqrt p\). A term of absolute
value one with index \(j>2\) would be defective, since it has no
primitive divisor. Theorem 2.2 and Lemma 2.1(1) of Balakrishnan,
Craig, Ono and Tsai leave only \(j=3\) for these parameters. But
\(U_3=4x^2-p=3(x^2-y^2)\), excluding a unit. Also
\(|U_2|=2|x|\ge2\). [Classification, page 7](https://arxiv.org/pdf/2005.10354#page=7)

The recurrence \(U_{j+2}=2xU_{j+1}-pU_j\) with \(U_0=0,U_1=1\)
gives odd terms at odd indices. For \(j=2r>2\),
\(U_{2r}=U_r(\alpha^r+\beta^r)\) has magnitude at least four,
since the second factor is even and nonzero. A product of magnitude
two therefore requires exactly one prime to exponent one, with
\(|x|=1\). The normalization makes \(x=1\), so \(p=1+3y^2\)
with y even. Conversely such a prime supplies precisely this pair
of conjugate generators. This also excludes coefficient \(-2\).

## A short randomized read

For all these coefficients \(|A(n)|\le\tau(n)\sqrt n\) by counting
ideals. The elementary estimate
\[
 \tau(n)\le 2^{5\cdot82025} n^{1/20}
\]
uses the 82,025 primes through \(2^{20}\). At larger primes,
\(e+1\le2^e\le p^{e/20}\). At smaller primes writing \(e=20d+r\)
gives \(e+1\le20(d+1)\le20\cdot2^d\le32p^{e/20}\).

Every rectangle label is below \(2^{332277508}\). Thus any nonzero
\(A(n)-2\), and likewise any nonzero coefficient in this range,
has magnitude below \(2^{183162757}\). Each has fewer than
\(2^{20}\) distinct prime divisors of at least 184 bits. There
are more than \(2^{175}\) primes of 184 bits, by subtracting the
upper estimate \(1.25506x/\log x\) at \(2^{183}\) from the
lower \(x/\log x\) at \(2^{184}\).
[Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807)

Choose one such prime uniformly after fixing the grid. A union bound
over \(2^{26}\) labels gives failure probability below
\(2^{26+20-175}=2^{-129}\). This counts accidental congruences in
the modular comparison. It gives no estimate of the time to obtain
that coefficient or of how many entries are prime.

## How many section products can be omitted?

For a series f let
\(\Lambda_{H,r}f=\sum_{w\ge0}[q^{Hw+r}]f\,q^w\).
If H divides k, the desired coefficient is the one at \(k/H\)
in \(\Lambda_{H,0}E^4\). Its usual expansion is
\[
 \sum_{r=0}^{H-1} q^{[r>0]}
    (\Lambda_{H,r}E)(\Lambda_{H,(-r\bmod H)}E^3).
\]
Consider representing the prefix through \(k/H\) by any scalar
linear combination of these H products, including their carry
shifts. The coefficients may depend on H, k and the modulus.

After successive zero sections at two or three, H is the product
of the strides so far. Put \(R=2^{166096403}\). Along every ordering
that removes all factors of k, the first H reaching R has
\[
 R\le H=2^s3^t<3R,\qquad
 2H^2<18R^2<k_{\min}.
\]
Indeed the two rightmost binary logarithms are 332,192,810.16993
and 332,192,810.19692 to five decimal places. Thus the first
\(2H+1\) coefficients of the section are within the requested
prefix. The following bounds use only these early terms.

### Many output positions survive cancellation

For each \(0\le j<H\), there is exactly one even m in
\([-H,H)\) satisfying \(P_m+T_j=0\bmod H\). In fact
\(P_{2u}=u(6u-1)\) permutes residues modulo H by taking differences,
since \(6(u+v)-1\) is a unit. This choice gives
\(P_m+T_j\le(3H^2+H)/2+(H^2-H)/2=2H^2\).
Each of the H choices supplies a representation at some position
\(w=(P_m+T_j)/H\) and thus a nonzero coefficient over the integers.

At any one w the H choices give distinct elements
\((6m-1+(2j+1)\sqrt{-3})/2\) of norm \(n=6Hw+1\).
There are at most \(6\tau(n)\) such elements since there are six
units. Here \(n\le12H^2+1<2^{332192813}\), so
\(\tau(n)<2^b,\ b=17019766\). Hence the section has more than
\(H/(6\cdot2^b)\) occupied positions.

For a uniform 192-bit prime the same estimates give fewer than
\(2^{-163}\) probability of losing any particular nonzero term
to reduction, using more than \(2^{183}\) possible moduli. By
Markov's inequality the probability of losing at least half of
these positions is below \(2^{-162}\). For each s there is at most
one t in the stated H interval. There are fewer than \(2^{28}\)
choices of s. Thus with probability above \(1-2^{-134}\) all such
intermediate sections simultaneously have support exceeding
\(H/(12\cdot2^b)\), even if the ordering depends on the modulus.

### How much can one summand cover?

Only \(|m|<2H\) and \(0\le j<2H\) contribute this early. The odd
branch \(P_{2u+1}=6u^2+5u+1\) is a permutation modulo H by the
same difference test as the even branch. Each residue therefore
has at most four contributing pentagonal terms. Let \(J_r\) count
the triangular indices in this range with \(T_j=r\bmod H\).
The number of possible ordered collisions is
\[
 \sum_r J_r^2\le4H(t+1).
\]
Indeed two indices j and l collide when
\((j-l)(j+l+1)=0\bmod 2H\).
Modulo \(2^{s+1}\), only one factor is even, giving at most two
choices for l per j. Modulo \(3^t\) the two factors give invertible
affine coordinates. Their product vanishes when they are multiples
of \(3^i\) and \(3^{t-i}\) respectively for some \(0\le i\le t\).
Each such pair of conditions accounts for \(3^t\) choices. Combining
the two counts gives the inequality.

By Cauchy–Schwarz any M distinct summands cover at most
\(8\sqrt{MH(t+1)}\) positions. Even allowing the modular losses above,
\[
 M>\frac{H}{9216(t+1)2^{2b}}>2^{132056829}.
\]
At the purely dyadic cut \(H=2^{166096404}\), every \(J_r\le2\).
Each summand then covers at most eight positions, giving
\(M>2^{149076631}\). These bounds also apply over the integers.
They leave room for algorithms using different representations,
or evaluating one coefficient without producing the intermediate series.

## Checks

The Euler product and a separate Eisenstein norm sum agreed at all
262,144 positive indices through \(2^{18}\). Exactly 100 coefficients
were two, matching FLINT on the complete candidate list in this range.
Reduction modulo 13 gave 10,238 passes and modulo 101 gave 1,297.
On 18 reduced smooth indices the signed norm walk, the base-five order
test and FLINT agreed on two primes.

The section replay counted output support, then sorted the numbers
of contributing pairs in each summand. The last column counts how many
of the largest such numbers are needed to cover the output, allowing
no overlap or cancellation in that lower bound.

| H | Selected positions | Output support | Summands required at least |
|---:|---:|---:|---:|
| 256 | 138 | 272 | 68 |
| 32,768 | 14,671 | 26,095 | 6,524 |
| 243 | 146 | 248 | 10 |
| 19,683 | 9,845 | 16,012 | 448 |
| 144 | 77 | 156 | 14 |
| 31,104 | 13,938 | 24,888 | 789 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserecteta.py
~~~
