# Adaptive forward bit products on shifted prime labels

## Scope and result · 2026-12-19

The [reflected products](prime_reflection.md) pair digits in
opposite orders. Consider instead digits read in the same
direction, including long-lag overlaps across the middle of
each actual moving word. Different observations can use
different labels and encounter different carries. The test
below is whether the sign of every nonempty product has
small correlation with arbitrary separated functions of
the two halves. The largest signed lag will supply a set
of orthogonal rows after controlling carries through guard bits.

Fix any grid of the [dyadic draw](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Only the \(n=166096853\) bits of the uniform anchor are
random. Let \(l=83048426\), so \(n=2l+1\). On each label
remove the fixed lowest \(\log_2 S\) bits, where
\(S=2^{166096404-2046}\). Denote the next \(l\) bits by
\(X_e\), and the following \(l+1\) bits by \(Y_e\), each
numbered from zero at its low end. For a lag \(d\), use
\[
 J_d=\{i:0\le i<l,\quad 0\le i+d<l+1\},\qquad
 P_{e,d}=\sum_{i\in J_d}[X_e]_i[Y_e]_{i+d}\pmod2 .            \tag{1}
\]
The physical bit separation is \(l+d\). Both positive and
negative \(d\) are permitted.

Let the selector adaptively query these parities, or the
second lowest bit of the Hamming distance on the same pairs.
Require \(-2^{23}\le d<2^{23}\), with distinct queried lags
separated by at least 128 along a path. This permits
\(2^{17}=131072\) measurements. The chosen slot and lag at
each step may depend on all earlier answers. The selector
can also ask adaptive remainders of the anchor, or obtain
label remainders from them. Charge the lcm \(M\) of the
anchor moduli along the path. Label remainders can equivalently
use the modulus divided by its gcd with the common label step.

The following bounds hold on **each possible transcript**,
including adaptive remainders. They bound the chance of at
least one prime in any list of six labels selected using
that transcript. Computation and training independent of the
fresh anchor are unrestricted. The sieve exponent \(z\)
is used in the proof.

| Upper bound on \(\log_2 M\) | \(z\) | Six-choice probability below |
| ---: | ---: | ---: |
| 0 | 8,000,000 | \(1.37\cdot10^{-5}\) |
| 500,000 | 8,000,000 | \(3.26\cdot10^{-5}\) |
| 8,000,000 | 4,000,000 | \(6.64\cdot10^{-5}\) |

For proof attempts returning a prime or composite bit, follow
the all-failure path up to the attempt cap. Every first success
belongs to its list. Use the transcript of the observation
queries on that path, without conditioning on the hypothetical
failures. Additional proof feedback requires its own accounting.
No independence between labels or prime-distribution hypothesis
is used.

## More allowed queries

The table also applies to the following variations.

* On a given path form a dictionary of pairs \((e,d)\), with
  one slot per lag and the same separation between lags. A
  query may be any binary linear combination of the dictionary
  parities. Require the queried coefficient vectors to be
  linearly independent over \(\mathbb F_2\) on each path.
  The dictionary may grow adaptively. This ensures that every
  nonempty product of query signs retains a largest lag.
* To each parity answer one may add modulo two any function
  of the low side and any function of the high side, and
  **one product** of two such bits. Here the functions must
  separate after the common carry vector below is fixed.
  They enter the same answer. For example, write \(A,B\)
  for the two local weights in (1), and \(D\) for the
  Hamming distance. Then
  \[
       [D]_1=P_{e,d}+[A]_1+[B]_1+[A]_0[B]_0\pmod2 .
  \]
  The sign of a local product \(u(x)v(y)\) is the sum
  \(1_{u=0}+1_{u=1}(-1)^v\) of two separated functions.
* For cyclic forward lags use \(0\le d<2^{23}\) and take
  \(i=0,\ldots,l-1\) with the second index reduced modulo
  \(l\) on the low \(l\) bits of \(Y_e\), or modulo \(l+1\)
  on the entire \(Y_e\). In either choice the wrapped pieces
  have signed lag \(d-l\) or \(d-l-1\), respectively. They
  lie more than 128 below every unwrapped lag. The largest
  unwrapped term still has at least \(l-2^{23}>2^{26}\)
  consecutive positions. Fix the convention for each
  dictionary entry. Negative lags in (1) use its stated
  clipped support.

## A common carry partition

Write the anchor as \(a=x+2^l y\) with
\(0\le x<2^l,\ 0\le y<2^{l+1}\). With the fixed odd
wheel \(W<2^{1590}\) and \(m=SW\), write
\[
    N_e=c+S(C_e+Wa),\qquad 0\le c<S .
\]
All \(C_e\) are known from the grid. Then
\[
 \begin{split}
 X_e&=(Wx+C_e)\bmod2^l,\\
 K_e(x)&=\lfloor(Wx+C_e)/2^l\rfloor,\\
 Y_e&=(Wy+K_e(x))\bmod2^{l+1}.
 \end{split}
\]
Each \(K_e\) changes at most \(W\) times. Partitioning the
low side at every change for every slot therefore uses
\[
             J\le1+W\,2^{24}<2^{1615}                         \tag{2}
\]
intervals. The partition is internal to the proof. On one
interval freeze the **entire** vector \(K\), extend the
displayed formulas using those constants to all \(x,y\),
and put the interval indicator into a low-side test function.
This extension is essential for using uniform complete
words in the next step. The formulas need only agree with
the true labels on the indicated interval.

## Forward translation with a 64-bit guard

Fix a nonempty product of parity signs on the path. After
binary cancellation let \((e_*,d_*)\) be the entry of
largest lag. On a fixed carry interval reindex the extended
complete sides by \(X=X_{e_*}\) and \(Y=Y_{e_*}\).
Both are permutations because \(W\) is odd. Thus \(X,Y\)
are independent uniform words on the extended rectangle,
and every other pair of words is obtained by adding constants
\[
        X_e=X+C_e-C_{e_*}\bmod2^l,\qquad
        Y_e=Y+K_e-K_{e_*}\bmod2^{l+1}.                       \tag{3}
\]
An arbitrary separated test \(f(x)g(y)\), including the
interval indicator or additive phases, remains separated
after reindexing. We use \(|f|,|g|\le1\).

In the valid unwrapped positions of the largest lag select
exactly \(2^{26}\) consecutive \(X\) bits. Split them into
\(2^{19}\) chunks, each with 64 low data bits and 64 high
guard bits. For each relative low shift in (3), use its
canonical residue modulo \(2^l\). Call a guard bad if its
64 bits are the bitwise complement of the shift's 64 digits
at those same positions for at least one slot. Its probability
is at most \(2^{24}2^{-64}=2^{-40}\), independently across
chunks, since the guards use disjoint independent bits.

At a good guard, for each shift some guard bit agrees with
the shift bit. At that position \(0+0\) produces outgoing
carry zero for either incoming carry, and \(1+1\) produces
outgoing carry one for either incoming carry. Consequently
two words agreeing from the beginning of that guard upward
also agree **above** the guard after any of the relative
additions. This includes negative relative shifts via
their canonical residues. Overflow at the end of the word
is discarded in (3).

Fix the guards, all data of bad chunks and all unused low
bits. Let \(s\) be the number of good chunks. Two distinct
remaining rows have a highest differing data bit \(i\).
In each shifted low word the highest difference is no
higher than the end of this chunk, hence at most \(i+127\).
Every smaller unwrapped lag is at most \(d_*-128\). Its
changed products therefore involve high word indices at
most \(i+d_*-1\). The same holds for the allowed wrapped
terms. The bit at index \(j\) after a high addition depends
only on the bits through \(j\). No lower term can introduce
the variable \(Y_{i+d_*}\).

In the maximal unwrapped entry, the translated words are
the reference words themselves. The row difference contains
\(Y_{i+d_*}\) exactly once, plus a function of strictly
lower high bits. Summing its sign over uniform \(Y\) gives
zero. Thus the \(2^{64s}\) sign rows are pairwise orthogonal,
each of normalized squared length one. Cauchy–Schwarz gives
absolute correlation at most \(2^{-32s}\) with any separated
test on this rectangle.

Averaging over the guards, with the interval restriction
still inside the test, gives the bound per carry interval
\[
 \Delta=(2^{-40}+2^{-32})^{2^{19}}
      <2^{-16773120},\qquad
             \log_2(1+2^{-8})<1/128 .                       \tag{4}
\]
No high guard is needed. The calculation keeps the full
number of bad chunks in the average, including the event
that none of the rows remain free.

## Conditioning on an adaptive transcript

Freeze any consistent path of \(t\le2^{17}\) bit observations
and remainder answers. The remainders combine to
\(a=a_0\bmod M\). On this path every query and every
coefficient is fixed. Write \(B\) for the transcript event
and \(\mathrm e(u)=\exp(2\pi i u)\). Expand the \(t\)
binary answer indicators as \(2^{-t}\) times the product
of one plus or minus the corresponding sign. A subset
of \(j\) signs produces at most \(2^j\) separated twists,
including the optional local products. Thus all nonempty
subsets together cost at most \(3^t-1\). For these terms
expand the remainder indicator as the average of \(M\)
additive characters. Each is a product phase on \(x,y\),
so the average costs no factor until normalizing by the
reference mass \(2^{-t}/M\).

The empty subset retains the original progression in the
entire anchor, before any carry split. Its mass differs
from \(1/M\) by at most \(2^{-n}\). For a candidate
\(N_e\), reduced numerator \(h\bmod q,\ q>1\), and
\(\gcd(q,mM)=1\), the geometric sum on that progression
has magnitude at most \(q\), before division by \(2^n\).
Indeed the phase step \(hmM/q\) is at distance at least
\(1/q\) from the integers. Consequently for each such
frequency and every label,
\[
 \begin{split}
  |2^t M\Pr(B)-1|&\le M(2^{-n}+J3^t\Delta)=:\epsilon,\\
  |2^t M\mathbb E[1_B\,\mathrm e(hN_e/q)]|
                 &\le M(q2^{-n}+J3^t\Delta).
 \end{split}                                                \tag{5}
\]
All decisions made adaptively on the path are included
in its fixed constraints. There is no union over possible
paths. The right sides are uniform in the final choice.

## Prime bound and price

Use the [Ramanujan square](prime_popcounts.md) with
\(\mathcal D\) the squarefree \(d\le Z=2^z\) coprime to
\(mM\), and \(G=\sum_{d\in\mathcal D}1/\varphi(d)\).
With \(c_d\) the Ramanujan sum, the majorant is
\[
  \left(\frac1G\sum_{d\in\mathcal D}
       \frac{\mu(d)c_d(N)}{\varphi(d)}\right)^2
       =\frac1G+\sum_{q>1}\gamma_q c_q(N).
\]
It equals one on every prime label. All denominators in
the sum satisfy \(q\le Z^2,\ \gcd(q,mM)=1\). The square
expansion gives \(G|\gamma_q|\varphi(q)\le3^{\omega(q)}\).
Since \(3^{\omega(q)}\) is at most the number of ordered
triples of positive integers of product \(q\),
\[
      G\sum_{q>1}|\gamma_q|\varphi(q)
       \le Z^2(1+\log Z^2)^2 <2^{2z+48}.                     \tag{6}
\]
For the first inequality sum over the first two factors
and bound the third count by \(Z^2\) divided by their product.

By (5)–(6) the prime probability on the transcript is at
most \((1+2^{-9000})/G\). Indeed the relative error is
bounded by
\[
       2^{2z+48}\frac{M(2^{2z-n}+J3^t\Delta)}{1-\epsilon}.
\]
Even in the tightest row, the exponent of the guard term
before the last division is below
\(16000000+48+500000+1615+262144-16773120=-9313\),
using \(3^t<2^{262144}\). The other term and \(\epsilon\)
are smaller than \(2^{-10000}\) in all three rows.

Grouping the harmonic sum by the removed primes and the
remaining radical gives \(1/G\le R_M/(z\log2)\), where
\(R_M=\prod_{p\mid mM}(1-1/p)^{-1}\).
For \(M=1\) use \(R_1<12.59690\). Otherwise the
[explicit inverse product](quadratic_line_radius_strip_square_budget.md)
through \(2^{24}\) is below 30, and the additional primes
have log cost at most \((\log_2 M)/(24(2^{24}-1))\).
Thus \(R_M<30.06\) and \(30.61\) in the last two rows.
The displayed probabilities follow by multiplying by six.

For \(M=1\), even disjoint successes require at least
**220,101 attempts** for half odds under this observation
model, using \(\log2>.693147\). The same logic requires
more than 92,000 and 45,000 attempts in the remainder rows.
These are necessary list lengths on the stipulated draw. With the
[projected trace costs](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
of 38.5825–48.1947 T4-days per full path, one independent
replay, 75 reserve days and two setup hours, the first
lower bound exceeds 23,250 and 29,042 single-T4 years at
the respective endpoints using 365.25 days per year.
The bound grants free selection
and excludes richer proof feedback. This is an analytic
calculation with no arithmetic replay, training, production
prime test or measured acceleration.
