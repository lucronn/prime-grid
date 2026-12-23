# A five-parameter product mask on a binary cube

## Protocol · 2026-12-19

Replace the common denominator by a product of 23
binomials. Preserve exactly one position per residue
modulo \(2^{23}\) in the projected address. Use only
five independent integers, each 166,098,000 bits long.
Test a lower discovery probability above .54 for the
48-bit circle under Dirichlet GRH. Compare charging
every pair, using only quartets without extra cube
vertices in their affine span, then using all affine
rank-three quartets. Test the sensitivity to 22 and
24 directions. For the latter use the full 48-bit
circle. Debit every possible false mark and charge
one deterministic proof and independent replay.

Use the previous two-start wheel and height. Let
\(R=2^{24}+1,\ L=2^t,\ Q=LR\). For independent
\(u,X_2,\ldots,X_5\) put
\[
       d_i=2^i+Q\sum_{j=2}^5 X_j 2^{ji},\quad 0\le i<t,
       \qquad N_v=C+m(u+\sum_i v_i d_i).
\]
Check all necessary joint prime rates by the lattice
index of an independent set of at most five vertices.
Require a nonzero leading term in a determinant of
powers of two for every such set. Compare the failed
choice \(j=0,1,2,3\). Tally the sizes of the affine
flats by seven possible nonconstant column types.
Use the convex bound \(12/((s-1)(s-2))\) suggested
by an independent reviewer for a quartet spanning
\(s\) vertices, debiting only extensions outside the
flat. Require agreement with direct small-cube counts.

* At dimensions three and four enumerate all quartets,
  their flats and the independent five-vertex minors.
  Check the finite credit inequality on every subset
  of the three-cube and every subset through size six
  of the four-cube. Test the failure of charging all
  rank-three quartets as if they contained no other
  vertices. Verify the same counting formula at five
  and six dimensions by the distribution of column
  sets, without enumerating all vertex subsets there.
* In miniature use \(t=3,4,\ R=17\), the wheel through
  five, and \(D=2^a,\ a=19,21\) then fresh \(23,25\).
  Compare sparse product expansion with direct
  enumeration on the zero and four unit parameter
  vectors and on the all-ones vector, with two
  translations. Confirm all addresses, low residues,
  projected twists and pair decodes. Compare both
  trace ladders and the centered proof with FLINT's
  proved small primality. Use one low-priority local
  thread. Give no compute credit for the input until
  a coefficient algorithm is priced.

Before replay, also test shifting the convex chord
one or two steps toward larger counts. A second
reviewer proposed a stronger degree-five minorant
at mean above one. On a clean quartet it replaces
\(2-K_{\rm out}\) by \(1.4-.4K_{\rm out}\).
Use the corresponding neighboring chords on each
flat size. Compare all three integer choices and
the 46-bit circle, with its singleton ambiguity
debit, at the primary width.

## Five integers specify an entire set of candidates

At 23 directions, **one 48-bit answer** has a
**.555154046426** lower probability of identifying a
prime under Dirichlet GRH, assuming correct acquisition.
One 46-bit answer gives **.555153895708** with a small
ambiguity debit. These numbers price no discovery until
the indicated coefficient and its verification can
actually be obtained on the allotted hardware.

Let \(t=23,\ L=2^t,\ R=2^{24}+1,\ Q=LR\).
Use \(X=2^{332192807},\ D=2^{117510945},\
m=3D P_{25},\ W=m/24,\ J=2^{166098000}\).
Let \(C\) be the first integer above \(X\) equal to
\(-1\bmod D,\ 1\bmod3P_{25}\), where \(P_{25}\)
is the product of primes from five through \(Y=2^{25}\).
Draw five independent uniform integers from \([0,J)\)
\[
   u,\quad X_2,\quad X_3,\quad X_4,\quad X_5.
\]
Use the directions \(d_i\) and labels \(N_v\) of the
protocol. Write \(\iota(v)=\sum_{i=0}^{t-1}2^i v_i\),
\(b_v=\sum_i v_i d_i\), and \(b_*=\sum_i d_i\).
Then \(b_v=\iota(v)\bmod Q\). **Every draw has exactly
one address in every residue class modulo \(L\)**.
There are \(L\) distinct labels, even when all four
direction parameters vanish. The first label has
\(J\) possible values. Also \(d_{i+1}\ge2d_i\).

For all tested \(22\le t\le24\), \(Q<2^{49}\).
Each linear coefficient \(Q\sum v_i 2^{ji}\) is
below \(2^{165}\). Hence \(u+b_v<2^{170}J\).
Using \(m<2^{166085108}\), all labels satisfy
\[
   10^{99999999}<X<N_v<X(1+2^{-300})<D^3/4 .
\]
They are seven modulo 24, pass the entire wheel and
admit the [centered Riesel proof](quadratic_line_radius_strip_singular_riesel_window.md).

### One product with known low digits

Let \(E(q)=\prod_{j\ge1}(1+q^j)\) in characteristic
two, and use an element \(\alpha\) of order \(R\) on
the [48-bit circle](quadratic_line_radius_strip_singular_one_word.md).
With \(N_*=C+m(u+b_*)\), request
\[
 \boxed{\displaystyle
 [q^{(N_*-7)/24}]E(q)^7
      \prod_{i=0}^{t-1}(1+\alpha^{2^i}q^{W d_i})
 =\sum_{v\in\{0,1\}^t}
      \alpha^{L-1-\iota(v)}f(N_v),\quad
 f(N)=\tau(N)/2\bmod2 .}
\]
Expansion takes the complementary subset of directions.
All tags are distinct. The [two-root argument](quadratic_line_radius_code.md)
recovers all supports of size one or two. Use the
returned index bits directly to construct one label.
Allow one proof attempt and independent replay.
Subtract every marked composite and give no credit
to larger prime supports.

For \(c=(C-7)/24\bmod W,\ h=\lfloor(C-7)/m\rfloor\)
write \(G(z)=\sum_{j\ge0} [q^{c+Wj}]E(q)^7 z^j\).
The same output, with \(A=h+u+b_*\), is
\[
 \alpha^A[z^A] G(\alpha^{-1}z)
             \prod_i(1+z^{d_i}).
\]
This identity moves all phase dependence to \(G\)
and one final scalar. The binary polynomial has
multiplicity exactly \(L-1\) at one because
\(v_2(d_i)=i\). Modulo \(1+z^L\) it is the
complete length-\(L\) word of ones. Its distinct
higher addresses carry the actual information
needed for the contraction.

## Controlling up to five labels at once

An affine-independent set of \(k\le5\) vertices
means their rows \((1,v)\) have rank \(k\) over
the rationals. Put \(p=k-1\). Fix any unused high
parameters. The map from \(u,X_2,\ldots,X_{p+1}\)
to the \(k\) indices \(u+b_v\) has nonsingular
integer matrix \(A_k\). Here is why the sparse
choice of powers works.

Subtract the first row from the others and remove
the translation column. The remaining determinant
is \(Q^p\) times a sum over column bases
\(i_1<\cdots<i_p\) of the difference matrix, by
Cauchy–Binet. Each summand is its signed minor
times \(\det(2^{j i_l})_{l=1,\ldots,p;\ j=2,\ldots,p+1}\).
The second determinant has valuation
\[
             \sum_{l=1}^p (p+2-l)i_l
\]
by Vandermonde, factoring \(2^{2i_l}\) from each
row. The earliest greedy independent columns are
componentwise minimal among all bases. Any other
basis increases this valuation by at least two.
Each difference column has one sign, so the first
minor is, up to sign, a nonzero zero-one determinant
of order at most four. Its magnitude is at most
three by the bordered sign matrix Hadamard bound
\((p+1)^{(p+1)/2}/2^p\). Its valuation is at most
one. The earliest term therefore survives. This
argument uses all positive exponents. Starting at
power zero fails on different vertices of equal
Hamming weight. Two prime-researchers independently
checked the basis argument, including the two-bit
separation.

### Cartesian boxes inside the image lattice

Put \(D_0=|\det A_k|\). Every determinant and
cofactor has magnitude below \(2^{670}\) by the
entry bounds and expansion with at most four scaled
columns. For \(p>Y\) dividing \(D_0\) there are at
most 26 such primes. This conservative count suffices.
Partition index space into boxes with sides of length
\(D_0 Z,\ Z=2^{166096800}\). A tile pulls back to
width at most \(5\cdot2^{670}Z\) in each variable
by the adjugate formula. Compare all tiles inside
the image with all tiles meeting it. Counting
integer preimages in the boundary strips of the
original box, the lost or added mass is less than
\(2^{-500}\) relative to \(J^k\). This also controls
the use of full tiles near the endpoints.

The image lattice has index \(D_0\) and contains
\(D_0\mathbb Z^k\). In a complete tile its translate
therefore consists of \(D_0^{k-1}\) residue vectors
modulo \(D_0\), each with exactly \(Z\) choices per
coordinate in a Cartesian product. The translation
column is all ones, so each coordinate is uniform
modulo every prime dividing \(D_0\) across those
residue vectors. The original wheel already protects
all primes through \(Y\). A union bound discards
at most \(26k/Y\) of the vectors for nonunit
coordinates at new primes.

On each remaining vector the \(k\) prime counts
multiply exactly, with modulus \(mD_0\) in each
coordinate. The [explicit GRH endpoint estimate](quadratic_line_radius_strip_grh.md)
costs below \(2^{166096416+30}/Z<2^{-350}\)
per coordinate. The predecessor and enlarged
endpoints stay in \(X(1\pm2^{-300})\).
Use the [outward wheel rates](quadratic_line_radius_strip_singular_homogeneous_margin.md)
\(\ell,h_1\), which already allow endpoint rounding.
The relative inverse totient increase is at most
\((1+1/Y)^{26}\). Thus for every affinely independent
\(2\le k\le5\) the joint prime probability lies in
\[
   L_k=(1-26k/Y)\ell^k-2^{-240},\qquad
   H_k=(1+1/Y)^{26k} h_1^k+2^{-240}.
\]
The same bounds hold after averaging the fixed
parameters. For a single vertex, condition on
the four directions and use the original \(u\)
progression to get \(L_1=\ell,\ H_1=h_1\).
The progression bound on a marked composite
is \(e<2.569\cdot10^{-15}\) as before. This proof
uses uniformity of the common translation in the
image lattice. No heuristic independence assumption
is imposed on the prime labels.

## A correction from four- and five-vertex sets

Write \(K\) for the total number of prime labels.
Starting from \(K-\binom K2\), the available gain
at every \(K\ge4\) is
\[
       \binom K2-K=\binom K4 f_*(K),\qquad
       f_*(k)=12/((k-1)(k-2)).
\]
For an affinely independent quartet of prime vertices
let \(s\) be the number of **all cube vertices** in
its affine span, and \(O\) the number of primes
outside this span. Then \(K\le s+O\). A three-flat
has at most eight cube vertices by projection
onto three independent coordinates. The decreasing
convex function \(f_*\) on integer arguments has
the following affine minorant for any fixed
nonnegative integer \(j\):
\[
    f_*(K)\ \ge\ f_*(s+O)\ \ge\
    f_*(s+j)+j b-b O,\qquad
    b=f_*(s+j)-f_*(s+j+1).
\]
The line through two consecutive integers lies
below the graph at all other integers. Sum these
credits over the prime quartets, omitting dependent
quartets. There are at most \(\binom K4\) of them.
For \(K\le3\) the original bound is already exact.
Most importantly, **every charged fifth vertex
outside the flat raises the rank**, allowing the
joint estimate above. This extension to all flat
sizes was supplied by a prime-researcher.

If \(Q_s\) is the number of eligible quartets
with flat size \(s\), the resulting floor is
\[
 L\ell-\binom L2 H_2-Le+
 \sum_s Q_s\max\{0,(f_*(s+j)+jb)L_4
                                      -b(L-s)H_5\}.
\]
Omitting a class with a negative guaranteed gain
is a fixed choice before sampling. For \(s=4,j=1\)
the coefficients are \(1.4,-.4\), the improved
degree-five comparison proposed by a second
reviewer. The pointwise inequality and lattice
constants were reviewed independently.

### Counting the flats exactly

In an ordered list of four vertices, each bit column
up to complement is constant, one of four singleton
types, or one of three balanced partitions. There
are only 128 subsets of the seven nonconstant types.
For each subset append a column of ones to its
four rows. Retain rank four. Count the binary rows
on the retained columns that still give rank four
when appended with a leading one. Repetition or
complementation of a column determines its value
on the whole span, so the count is exactly \(s\).
This finite rank enumeration gives 93 independent
subsets. Define
\[
 F_k=\frac{2^t}{24}\sum_{i=0}^k(-1)^i\binom ki(k+1-i)^t.
\]
This counts assignments using all \(k\) specified
nonconstant types, allowing the constant, with
complement choices and division by the orderings.
Then
\[
 Q_4=5F_4+9F_5+7F_6+F_7,\quad
 Q_5=12F_5,\quad Q_6=30F_4,\quad Q_8=29F_3 .
\]
The [replay](quadratic_line_radius_strip_singular_cancel_cube.py)
independently obtains these totals through six
dimensions by adding a column at a time.

## Results, cost and limits

| Directions | Pair floor clipped at zero | \(j=0\) | \(j=1\) | \(j=2\) |
| ---: | ---: | ---: | ---: | ---: |
| 22 | .404168747287 | .410096283982 | .409017957035 | .407835170484 |
| 23 | .492259314704 | .550233634285 | .555154046426 | .543595296229 |
| 24 | 0 | 0 | .251617843709 | .304297001707 |

With 23 directions, the \(j=1\) clean-flat bound
alone is .554569714280. The other flat sizes
add .000584332146. For the [46-bit alternative](quadratic_line_radius_strip_singular_cancel_projection.md)
set \(R=2^{23}+1\) also in \(Q\). The same argument
permits \(2^{23}\) distinct tags. Prefer a singleton
over a pair of its cubic companions. Each tag has
at most two companions, so the additional debit
is at most \(L H_2\). This gives .555153895708.

The five inputs consume **103,811,250 bytes**.
The 23 binomials can be generated by shifts and
additions of the five inputs and the fixed multiplier
\(Q\). Their expansion would have 8,388,608 positions.
At 1 ms per position, 75 days for wheel construction,
setup, lookup, gap testing, certification and retries,
and 84.69–108.65 modeled T4-days for one deterministic
proof and independent replay, **15,660,524–17,730,512
seconds** remain. This covers all address formation,
projection, coefficient work and decoding. The
earlier square and linear-operation rates are
assumptions. The projected index is still at least
\(2^{166107699}\). A small formula for the mask
gives no measured evaluation time for the required
Euler contraction.

## Finite controls

The flat counts in dimensions three and four were
58 and 1,720. The 4,786 independent quartets and
quintets all preserved rank, and 38 lost it with
the old exponents. All 15,149 integer subset tests
passed. Treating every extra vertex as if its prime
indicator could be omitted from a clean-flat charge
failed on 2,053 subsets. The small-cube enumeration
uses exact integer matrix ranks.

Take \(m=15D,\ C=8m+D(2D^{-1}\bmod15)-1\), \(u=0,1\),
and the six direction vectors in the protocol.
The 17-element circle permits all the tags. The
sparse product, direct complementary addresses and
binary twisted product agreed in every case.

| Heights | Draws | Visits | Prime visits | Extra marks | Supports through two decoded |
| --- | ---: | ---: | ---: | ---: | ---: |
| 19, 21 | 48 | 576 | 104 | 4 | 28 |
| 23, 25 | 48 | 576 | 63 | 14 | 37 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cancel_cube.py
~~~

One low-priority M4 run took .34 CPU seconds, .43
wall seconds and 34,226,176 bytes peak RSS. No
production powers, GPU, cloud or fitting.
