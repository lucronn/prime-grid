# How far can local choices narrow a short affine row?

## Question and control · 2026-12-19

Can 64 to 256 positions of the [affine row](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md)
retain half the prime-hit probability by imposing many
local constraints on the intercept? Grant an exact free
sampler from each specified cell, free choice of the slots
using the cell, free testing of the entire shortlist and
free proofs. Reject if even the probability of a prime
falls below half. The control for a particular slot
requires just that slot to survive the same prime cutoffs.
This is a counting argument. It uses no labels, training,
timing data or independence assumption about prime flags.

The upper for 256 positions is **.02271 unconditionally**
and **.0057 under Dirichlet GRH**. These bounds also
allow adaptive screening as specified below. The full
product of the queried primes can exceed the interval
length by an arbitrary practical margin. The [height
partition bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonfold.md)
on long arithmetic progressions would lose the length
of the parts in this regime.

## Allowed information

Use
\[
 X=2^{332981292},\quad D=2^{111490646},\quad
 K=2^{221490596},\quad P=2^{23},\quad B=2^{4096},
 \qquad M=\prod_{5\le p\le P}p
\]
with products over primes. Draw \(0\le k<K\) uniformly.
Hold the other row data fixed. For each requested index
write \(N_i(k)=C_i+6Dk\), with
\(X/2^{32}<N_i(k)<X\) on the full interval. The
[actual endpoints](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
satisfy this with room to spare. The following cell can
be specified before the uniform conditional draw.

* Fix any integer \(R\) divisible by \(M\), with
  \(\log_2 R\le25,000,000\), and any class \(k=r\bmod R\).
* At every \(P<p\le B\) with \(p\nmid R\), forbid any
  \(H_p\subseteq\mathbb Z/p\) of size \(h_p\le256\).
  Empty sets are allowed. Require simultaneous avoidance.
* Choose at most 256 slots using this information and
  independent coins. Their constants must be fixed inside
  the cell. One can use any mixture of the resulting
  conditional draws.

This permits arbitrary selection using the complete
small-wheel class and up to 256 additional forbidden
positions per prime, including simultaneous sieving of a
shortlist whenever admissible. It also covers local
weights in \([0,1]\) equal to one off at most 256
residues, multiplied across the tail primes. Integrating
their independent level-set indicators expresses the
weighted sample as a mixture of cells after normalization.

## Truncating the sparse conditions

Let \(F=\prod_{p}(1-h_p/p)\) over the tail in the
second bullet. Write \(V(y)=\prod_{p\le y}p/(p-1)\).
The [Rosser–Schoenfeld inequalities](quadratic_line_radius_strip_square_budget.md)
give
\[
 V(B)<5090,\qquad V(B)/V(P)<180,\qquad
 \sum_{P<p\le B}\frac{256}{p-1}
 \le256(1+2^{-23})\log\frac{V(B)}{V(P)}<1400.
\]
For any local rates \(0\le b_p\le256/(p-1)\) in
this range, \(\prod(1-b_p)\ge
\exp(-1400/(1-2^{-15}))>2^{-2022}\).
Truncate inclusion–exclusion after 6999 and 7000
distinct primes. The odd and even partial sums bound
the avoidance indicator from below and above, and the
even sum is nonnegative. For independent local rates
the gap is bounded by
\[
 \frac{1400^{7000}}{7000!}\le(e/5)^{7000}<2^{-6000}.
\]
Expanding each intersection into individual CRT classes
requires at most
\[
 L=7001(256 B)^{7000}<2^{28728014}
\]
terms in either bound. The product of all queried
primes never occurs in this estimate.

For actual integer \(k\), each such term on the fixed
class has error at most one from its interval-length
main term. Thus the cell size is
\[
     (K/R) F(1+\theta),\qquad |\theta|<2^{-3900}.       \tag{1}
\]
The same count handles exceptionally dilute choices of
the small-wheel data, even one specified class. All
intersections here use distinct tail primes coprime to
\(R\).

## An unconditional upper using the larger primes

Set \(z=2^{83000000}\). Let \(\mathcal D\) consist of
squarefree \(d\le z\) coprime to \(R\) with every prime
factor above \(B\), including \(d=1\). Define
\[
 G=\sum_{r\in\mathcal D}\frac1{\varphi(r)},\qquad
 \lambda_d=\frac dG\sum_{\substack{r\in\mathcal D\\d\mid r}}
                 \frac{\mu(r/d)\mu(r)}{\varphi(r)} .
\]
Then \(\lambda_1=1\) and \(|\lambda_d|\le1\).
Indeed the absolute numerator is
\(d/\varphi(d)\) times the sum of \(1/\varphi(m)\)
over \(m\in\mathcal D\) coprime to \(d\) through
\(z/d\). All products \(am\) for \(a\mid d\) occur
in \(G\) without duplication, and
\(\sum_{a\mid d}1/\varphi(a)=d/\varphi(d)\).
By divisor inversion,
\[
 \sum_{d,e\in\mathcal D}\frac{\lambda_d\lambda_e}{[d,e]}
 =\sum_{r\in\mathcal D}\varphi(r)
    \left(\sum_{\substack{d\in\mathcal D\\r\mid d}}
                         \frac{\lambda_d}d\right)^2
 =\frac1G .                                                   \tag{2}
\]
Here \([d,e]\) is the least common multiple. To bound
\(G\), separate every \(n\le z\) into its part supported
on primes through \(B\) or dividing \(R\), and the
remaining part with radical \(r\in\mathcal D\). Dropping
the size restrictions on the powers for each fixed
radical gives
\[
 \log z < \sum_{n\le z}\frac1n
 \le V(B)\prod_{\substack{p\mid R\\p>B}}\frac p{p-1}\ G
 <5091G.
\]
The extra product is at most \(\exp(25000000/B)\).

A prime \(N_i>z\) makes
\((\sum_{d\in\mathcal D,\ d\mid N_i}\lambda_d)^2=1\).
Multiply this nonnegative square by the even avoidance
bound above. In every expanded term the divisibility
condition on \([d,e]\) specifies a unique residue of
\(k\) coprime in modulus to all the earlier conditions,
since each prime of \([d,e]\) exceeds \(B\) and avoids
\(R\). Its density therefore contributes the factor
\(1/[d,e]\) to the CRT main term. By (2), the number
of prime hits in the cell at this slot is at most
\[
       \frac KR\frac{F+2^{-6000}}G + Lz^2 .
\]
The last term, divided by \(K/R\), is below
\(2^{-1700000}\) since
\(28728014+166000000+25000000<221490596-1700000\).
Using (1), the per-slot probability is below
\(5100/\log z\). A union bound gives **less than
.02271 for 256 slots** and **.00568 for 64**.

## A sharper comparison under Dirichlet GRH

If the label class modulo \(6DR\) is a nonunit,
each label has a proper common divisor with this
modulus because \(6DR<X/2^{32}\). Otherwise let
\(\rho_{i,p}\) be the unique zero of \(N_i(k)\bmod p\)
at a tail prime and put
\[
 a_p=\frac{h_p-[\rho_{i,p}\in H_p]}{p-1},\qquad
 F_i=\prod_p(1-a_p),\qquad
 J_i=\operatorname{Li}(C_i+6D(K-1))-\operatorname{Li}(C_i-6D).
\]
Every prime intersection uses the same interval in
\(J_i\), of length \(6DK\) and lower endpoint above
\(X/2^{33}\). The zero residue contributes no primes.
For all other residues the [explicit GRH estimate,
equation (39)](quadratic_line_radius_strip_grh.md)
gives absolute discrepancy below \(2^{90}\sqrt X\)
over both endpoints per class. Indeed the modulus
\(6DR\prod p\) in a truncation is below
\(2^{165162649}<\sqrt X\).

Applying the two truncations to the prime counts gives
\[
 \frac{J_i}{\varphi(6DR)} F_i(1+\theta_i),
 \qquad |\theta_i|<2^{-3900}.
\]
For the error, \(J_i/\varphi(6DR)\ge K/(R\log X)\),
\(\log_2(K/\sqrt X)=54999950\), and
\(L2^{90}R\log X\sqrt X/K<2^{-1270000}\).
Both product bounds from the integer calculation apply
also to \(a_p\).

Divide by (1). Each tail factor satisfies
\[
 \frac{1-a_p}{1-h_p/p}\le\frac p{p-1},
\]
with equality precisely when the slot's zero residue
is forbidden. Thus the single-slot control requiring
just the slot's own survival achieves the maximum
main term. Extra forbidden positions give no further
main-term gain at the same cutoff. The factor
\(6DR/\varphi(6DR)\) supplies the small primes and
those dividing \(R\) exactly once. The full per-slot
upper is therefore \(5100/\log(X/2^{33})\), giving
**less than .0057 for 256 slots** and **.00142 for
64**. The gain over screening the same unit slot only
through \(P\) is below 180, even granting all larger
local tests and conditional sampling for free.

## Adaptive screening and limits

Start from uniform \(k\), reveal \(k\bmod M\), then
adaptively query membership of \(k\bmod p\) in sets
of at most 256 residues total per prime \(P<p\le B\).
Reveal the actual residue on a match. The next query,
stopping rule and final shortlist can depend on this
entire transcript. Stop provisionally when 3000 distinct
primes have matched, charging that branch as a success.
By the [wheel size](quadratic_line_radius_strip_short_center.md),
every stopped or ordinary leaf has
\[
 \log_2 R < 12349271+3000\cdot4096<25000000 .
\]
The remaining negative answers give exactly the
allowed forbidden sets. Condition on coins throughout.

Compare with independent uniform residues at \(M\)
and all the queried tail primes. Every leaf has ideal
probability \(F/R\). Equation (1) gives the same
relative error bound for every leaf and hence any
union of leaves, irrespective of their number. In the
ideal process, expose each prime's possible residues
in the order of first testing each distinct residue at
that prime, breaking ties deterministically within a batch.
An independent uniform rank
in \(1,\ldots,p\) gives the match on the queried
residue at that rank, if reached. This lazy sampling
has the uniform-residue law even for adaptive queries.
The match count is dominated by a sum of independent
Bernoulli variables with parameters \(256/p\), of
mean below 1400. Its probability of reaching 3000 is
at most \(e^{1400}2^{-3000}\) by the moment at
\(\log 2\). The actual stop probability is below
\(2^{-900}\), absorbed in the displayed rounded bounds.

For this adaptive statement a rejected draw consumes
a trial. Arbitrary conditioning on a rare transcript
with more than the allowed modulus requires a fresh
analysis. Additional information about \(k\), including
a nonlocal arithmetic response used to choose the
slots, also falls outside these bounds. The paper
test rules out retaining half the probability with
one such short draw. It supplies no production cost
for computing the [long geometric word](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md).

## Consequence for the cost of a full test

Keep the original limit of 256 total tested residues
per prime. The **number of proposed proof indices**
after the transcript can separately be enlarged to
\(m\). The per-slot calculation is uniform over
the index, so the probability of seeing any prime is
at most
\[
      2^{-900} + m\,\frac{5100}{b\log2},\qquad
 b=83000000\ \text{unconditionally},\quad
 b=332981259\ \text{under Dirichlet GRH}.
\]
The tiny first term allows the exceptional stopped
transcripts. The same argument covers exact yes/no
prime queries until the first yes. Before that answer
one follows the all-no branch, which determines a
fixed list at each allowed transcript. Returned factors
or other extra information are outside this model.

For one half, the necessary hard caps on the number
of tests are at least **5,641** and **22,628** respectively.
At caps one smaller, using \(\log2>.69314718\) gives
upper bounds below .499973 and .499980. Even granting
the screening transcript for free, a fixed per-test
charge on the worst path of a single draw has only
2,767.73–3,122.22 seconds in the first case or
689.97–778.35 seconds under GRH, using the previous
15,612,801–17,612,443-second acquisition envelope.
This is a necessary rate under equal worst-path pricing.
It supplies neither that rate nor an expected running
time for variable-cost algorithms. The mixed field
answer uses information outside the local transcript.
