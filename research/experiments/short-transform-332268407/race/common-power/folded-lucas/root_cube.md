# Can a classifier combine distant square bits?

On a prime in the [Riesel list](paired_band.md), let the input bits be **all**
the binary digits of all 1,024 residues
\(y_j=j^2t^2\bmod p\), for \(t\) uniform modulo \(p\). A single real
polynomial threshold of degree at most 16 predicts the sign of
\(\cos(2\pi t/p)\) with probability at most **\(1/2+2^{-34}\)**.
A degree-20 integer threshold with scores in \([-2^{128},2^{128})\)
has the same bound. This covers dense interactions across the square,
arbitrary fitted coefficients and candidate-specific training on
independent draws.

A decoder may instead use many answers to estimate \(\|t/p\|\).
The following are sufficient degree limits for a success probability
below **6.2502% within \(1/64\)**, and below **0.626% within \(1/640\)**.
The [320-call screen](root_word.md) needs 93% at the latter tolerance.
Each column is a separate model. The decoder may combine the answers
arbitrarily, including when their errors are correlated.

| Number of answers | Real thresholds, adaptive | Integer thresholds, adaptive | XOR polynomials, fixed |
|---:|---:|---:|---:|
| 320 | 9 | 15 | 18 |
| 640 | 8 | 14 | 17 |
| 1,024 | 7 | 13 | 17 |

A threshold tests whether a polynomial is nonnegative, with the integer
version subject to the score range above. XOR means polynomials over
\(\mathbb F_2\). Degree counts input bits in each multilinear monomial
after expansion. Each answer can mix different projections. All randomness
and training are fixed independently of the fresh root. Further layers
that take the original inputs again, unrestricted arithmetic before the
classifier, or learning about the target through other data need their
own accounting. These results bound a particular hidden-root experiment,
not primality testing in general.

[Integer margins and carry replay](root_cube.py) ·
[Independent exact expansion](root_cube_check.py) ·
[Nonlinear quotient experiment](root_feedback.md)

## Keeping carries local

Write \(p=k2^m-1\), \(m=332192808\), \(2^{30}<k<2^{31}\). On the grid
\(0\le z\le p\) include one dummy value \(p\) with zero signal. For
degree \(d\) set \(h=d+1\), \(r=2^h\), and
\[
 s=\left\lfloor(166096419-31h-2)/r\right\rfloor-32,\qquad
 b_i=(s+1)2^i,\quad 1\le i\le h .
\]
From the low end lay out \(h\) blocks of \(b_i\) variable bits, each
followed by 192 guard bits. They fit below bit \(m\) in every table row.
Everything outside the variable blocks is called the outside input.
The grid is a product of the block digits and that outside input.

Put \(w=j^2\), \(q=\lfloor wz/p\rfloor\). For each fixed prefix above
the layout, flag it if \(q\) varies on the whole suffix interval. There
are at most \(w\) flagged prefixes because the quotient is monotone.
The suffix occupies at most \(m-192\) bits in the tabulated cases.
At a cut immediately after a guard, the bottom portion of \(z\) is
\(UH+v\), with \(U\) the 192-bit guard, \(H\) a power of two and
\(0\le v<H\). The outgoing carry of \(wz+q\) lies between
\[
 \left\lfloor wU/2^{192}\right\rfloor,\qquad
 \left\lfloor (w(U+1)-1)/2^{192}\right\rfloor
\]
for \(z<p\). Flag all guards where these differ, at most \(w\) values.
The dummy is in a flagged prefix for \(w=1\).
The fraction of flagged grid points is at most
\((h+1)2^{-192}\sum_{j=1}^{1024}j^2\) with the sum below \(2^{29}\).
Since a square has at most two roots, their total probability under
the actual draws is below \(2^{-155}\).

At every good outside input, the quotient and each outgoing carry are
fixed. As \(y_j=wz+q-qk2^m\), each output bit now depends on the outside
and **at most one** variable block. Thus a monomial of degree \(d\)
misses some block, even when it uses digits of several different
projections. A phase given by a character of a sum of such monomials
factors into \(h\) functions \(U_i\) of absolute value at most one,
each independent of block \(i\). Assign each term to one block it misses.
Absorb the good-outside indicator in the first function and extend the
others arbitrarily to the bad outside inputs with the same dependence.

## Bounding the correlation with a product of functions

For \(K=2\) or \(2^{20}\) consider one bin of
\(\lfloor 2K\|t/p\|\rfloor\). Subtract its exact probability from
its indicator to form \(f(t)\). This has mean zero, absolute value at
most one and additive Fourier absolute sum at most \(2^{31}\) by the
two intervals and the geometric-series estimate \(2+\ln p<2^{29}\).
Let \(F(z)=\sum_{t^2=z} f(t)\) on the field, with \(F(p)=0\).
We claim
\[
 \left|\mathbb E_{0\le z\le p} F(z)\prod_{i=1}^h U_i(z)\right|
 \le 2^{1-s}.                                                     \tag{1}
\]

For \(A_j\) take the average after replacing each of the first \(j\)
digits by a pair of independent copies. Multiply \(F\prod_{i>j}U_i\)
over the \(2^j\) resulting corners, conjugating at odd parity.
Include the indicator that each pair differs, with no renormalization.
Then \(A_0\) is the average in (1). At step \(j\), the product of the
\(U_j\)'s is independent of the digit to be doubled. Apply Cauchy–Schwarz
to the outer average, dropping that product and retaining the old
indicators inside the square. The new diagonal has probability
\(2^{-b_j}\) and each factor has magnitude at most two. Consequently
\[
 |A_{j-1}|^2\le 2^{2^j-b_j}+|A_j|.
\]
If \(|A_h|\le 2^{-sr}\), backwards induction gives
\(2^{s2^j}|A_j|\le 2\) because \(\sqrt{1+2}<2\).
Discarding each diagonal immediately permits the unequal digit lengths.

To bound \(A_h\), group each pair by its signed digit difference
\(\Delta_i\ne0\). The original digit lies in the intersection of its
range with that range translated by \(-\Delta_i\), a single interval.
For a digit ending just below bit \(e\), multiplication modulo \(p\)
by \((p+1)/2^e\) converts its interval test to a field interval.
Indeed for \(0\le z<p\),
\(\lfloor 2^e\{(p+1)z/(2^e p)\}\rfloor=z\bmod2^e\).
The mask therefore costs at most \(2^{29h}\) in Fourier absolute sum.
The number of difference vectors is below \(2^{h+\sum_i b_i}\),
and the probability weight per replacement supplies \(2^{-\sum_i b_i}\).

For each vector the corners are \(z+a_\nu\) where the shifts are
subset sums of the signed digit displacements in their original
positions. They are distinct even modulo \(p\) because the admissible
digit settings differ and span less than \(2^m<p\). On expanding
the \(r\) factors \(F\), the complete sum runs on the curve
\(t_\nu^2=z+a_\nu\). The [multiquadratic curve bound](section_rank.md#every-small-row-set-realizes-both-parities)
gives \(r2^r\sqrt p\) for each nonconstant linear additive phase
in \(z,t_1,\ldots,t_r\). Every term here is nonconstant because
the root frequencies have zero constant coefficient and the distinct
radicands admit independent sign changes. At most \(r\) base labels
can give a dummy corner, costing at most \(r2^r\) in total.
The original dummy base contributes zero. Putting these bounds together,
\[
 |A_h|\le
 \frac{2^h}{p+1}
 \left(2^{29h+31r}r2^r\sqrt p + r2^r\right)
 \le 2^{31h+32r+2-166096419}\le 2^{-sr}.
\]
This argument uses the Weil bound for curves, independently of the
heuristic prime density of the candidate list.

## From one product to a decision rule

* For \(T\) fixed XOR answers, expand an arbitrary output event on
  \(\{0,1\}^T\) in Walsh characters. Its Fourier absolute sum is at
  most \(2^{T/2}\) by Parseval. Each character gives one product in (1).
* For an integer threshold use the nonnegative half of the cyclic
  group of order \(2^{129}\). The indicator and its complement have
  Fourier absolute sum below 64. Apart from the mean, only odd
  frequencies occur and the coefficient at centered frequency \(l\)
  is at most \(1/(2|l|)\). The odd harmonic sum is at most
  \(1+\tfrac12\ln(2^{129})\). Multiplying indicators along each
  adaptive path and summing at most \(2^T\) leaves costs \(2^{7T}\).
* For a real threshold let \(a=39d\). The number \(M_0\) of monomial
  features including the constant is at most \(2^a\) because the input
  has fewer than \(2^{39}-1\) bits. On the finite Boolean domain
  adjust the intercept to resolve ties, then scale to signed margins
  at least one. Keep independent columns spanning the feature matrix.
  The feasible polyhedron has no line and has a vertex. Solve the
  independent tight constraints there, clearing the common determinant
  with positive sign. Hadamard's bound gives integral weights at most
  \(M_0^{M_0/2}\) in magnitude, since all constraint entries and right
  sides have magnitude at most one. The score is at most
  \(M_0^{1+M_0/2}\) in magnitude. A power-of-two cyclic period with
  \(\log_2\) length at most \(2^a(a+4)\) suffices for the sign test.
  Its interval cost is below \(2^{a+11}\). Thus even adaptive paths
  cost at most \(2^{(a+12)T}\).

For a given output event this gives a cost \(2^L\). Return from grid
measure to the square experiment by multiplying (1) by \((p+1)/p\).
For distance tolerance \(\epsilon\), for each bin take the event that
the estimate's interval intersects that bin. Any one estimate can hit
at most \(4K\epsilon+2\) bins, each with probability at most \(1/K+2/p\).
The success bound is therefore
\[
  (4K\epsilon+2)(1/K+2/p)+K2^{L+2-s}+2^{-155}.
\]
Use \(K=2^{20}\) here. For the sign use \(K=2\) and the event of naming
each bin exactly, replacing the first term by \(1/2+2/p\).
The [integer replay](root_cube.py) checks \(s-L-\log_2 K-2\ge35\)
for every row. The screening budget relies on uniform independent
root draws per trial, and the direct proof uses a uniform fresh root.

## Independent controls

Across six small primes, the [exact replay](root_cube_check.py)
compared 30 successive inequalities using complex fourth-root phases.
It enumerated 54,576 replacements, including 6,096 final off-diagonal
cubes. The 332 groups by digit differences agreed with a separate
enumeration of 3,092 affine root tuples, including seven groups
requiring a nonzero dummy correction. The guard replay checked all
58,368 padded labels of two small moduli. On 13,824 good labels
it verified the local dependence of every output digit.

    rtk proxy nice -n 19 python3 -B root_cube.py
    rtk proxy nice -n 19 python3 -B root_cube_check.py
