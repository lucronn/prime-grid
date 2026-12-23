# Ranking the original labels by shared reflected scores

## Protocol · 2026-12-19

Test the same reflection on all \(2^{24}\) actual moving
words of the [dyadic draw](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md), without
the [multiplication by the grid denominator](prime_shared_distance.md).
Use the full integer Hamming distance, the full count of
paired ones, or a weighted score using all slots at once.
The previous [single-diagonal proof](prime_reflection.md)
required distinct lengths. Instead place two cuts at mirror
positions and make **both carry vectors** public. Ask whether
a ranking by the sum of two arbitrary real scores, one
from each region, can contain a prime among its top six.
Allow the scores for every slot to mix information from
all other slots within the same region. Include arbitrary
independent training and adaptive preprocessing.

Test a new bound on the comparison matrices. Use unit-vector
factorizations of signed comparisons, a polynomial for the
top six, and the [corrected square](prime_selector_correction.md)
on unequal windows. Aim for a prime-hit ceiling below .05
with no remainders and below .5 even with 50 million lcm
bits per window. Also test binary linear combinations of
any number of same-length parity scores, including products
of any even number of their signs. Grant 16,000 preliminary
message bits including carries. Check the cut lengths,
all frequency endpoints and the total interpolation cost
with rational inequalities. Stop on any failed inequality.

On reduced rounded grids reconstruct the full words and
every exact count by the two-cut procedure. Compare each
score and the top lists with direct digit calculations,
including ties, all-slot mixtures and dense parity masks.
Challenge omission of each carry vector and treating the
distance as a statistic on the transformed word. Exhaust
the signed threshold decomposition on small alphabets.
Test the nontransitive comparison approximation with
uneven row bins. Check an interpolation norm bound by
exact arithmetic at small degrees. These are arithmetic
and proof controls, with no fitting or prime holdout.

## Result for all 16,777,216 slots

Write \(n=166096853=2l+1\) and \(L=2^{24}\).
For each row of the table fix its two cuts, the rounded
grid, all external training and random coins before the
uniform anchor is drawn. The selector can preprocess
the inputs as described below. Each slot may then use
its own arbitrary real-valued function of the outer
region plus another of the inner region. In addition,
the **inner** function can read a private \(b\)-bit
summary of the **entire outer input**, different for
each scored slot. Give away all arithmetic and take
the six highest scores with a fixed tie rule.

| Private bits \(b\) | Lcm bits \(r\) per window | Outer width \(u\) | Inner width \(v\) | Sieve exponent \(z\) | Prime in six below |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 608,784 | 164,879,284 | 41,222,214 | .039902 |
| 0 | 32,000,000 | 32,608,784 | 100,879,284 | 17,223,187 | .095500 |
| 0 | 50,000,000 | 50,608,784 | 64,879,284 | 3,723,734 | .441711 |
| 32 | 30,000,000 | 32,912,784 | 100,271,284 | 17,571,739 | .457658 |
| 64 | 8,000,000 | 13,216,784 | 139,663,284 | 32,919,733 | .438609 |
| 85 | 0 | 6,728,784 | 152,639,284 | 38,163,748 | .488341 |

These are bounds on actual prime incidence averaged
over the uniform anchor. Failure feedback can stop the
list at the first prime. The argument also allows
reranking after failures if every attempted slot is
in this same top six on the all-failure path. Training
on the fresh anchor with unrestricted access to both
regions is outside the model.

### What fits

Write \(N_e=c+S(C_e+Wa)\) as in the [original
reflection](prime_reflection.md), and \(a=x+2^u y+2^{u+v}h\)
with \(u,v,u+1\) independent uniform bits respectively
in the three words. Give \(h\) to everyone and fix it
temporarily. The outer side has \(x\), the inner side
has \(y\), with \(2u+v=2l\). Allow adaptive remainders
of either input with lcm at most \(2^r\) per input per
path. These determine the anchor remainder, hence the
remainders of all original labels at each common modulus.
Allow a further 16,000 public bits of interaction. These
include the following two messages.

First the outer side sends the index of the joint vector
\(k_e=\lfloor(C_e+Wx)/2^u\rfloor\). Then the inner
side sends the index of the joint vector
\(j_e=\lfloor(k_e+Wy)/2^v\rfloor\). Each vector is
coordinatewise monotone in the sender's input and
has at most \(1+LW<2^{1615}\) states, since each
coordinate changes at most \(W\) times. This costs
at most 3,230 public bits even when all labels differ.
The original moving word now consists of

* the low \(u\) bits of \(C_e+Wx\),
* the low \(v\) bits of \(k_e+Wy\),
* the low \(u+1\) bits of \(j_e+Wh\).

The reflection pairs positions \(i,2l-1-i\), for
\(0\le i<l\). The outer side has both digits for
\(i<u\), the inner side for \(u\le i<l\). The
unpaired last bit is public after the messages.
In particular **all** exact distance and dot counts
are additive, including arbitrary real linear mixtures
across all slots and all positions. Each side may even
score its entire collection of local counts nonlinearly.
A collection of independently chosen parity masks on
all slot totals, one mask per bit, can be evaluated by
sending the outer parities to the inner side. This allows
an arbitrary nonlinear function of up to 85 such bits
per score in the last row. It covers even cancellations
regardless of the rounded offsets. A dense mask can
span every slot. An unrestricted function of the entire
joint vector of totals needs its own bound.

## A comparison bound independent of the score precision

Fix one preprocessing leaf, a rectangle \(\mathcal A
\times\mathcal B\) in the two inputs. Say a matrix has
cost at most \(C\) if it has entries
\(\langle u_x,v_y\rangle\) with the product of the
maximum row and column vector lengths at most \(C\).
This is the usual \(\gamma_2\) factorization bound.
It is subadditive by orthogonal sums after balancing
the two lengths, and submultiplicative for entrywise
products by tensoring the vectors. A constant has
cost its absolute value.

A signed threshold on a \(p\)-bit row index has cost
at most \(p+1\). Compare it to the column cutoff
from most significant to least significant bit.
For each position use orthogonal coordinates for
different higher prefixes. At matching prefixes,
the contribution of the two current digits is
their difference. This \(2\times2\) skew matrix
factors using the two coordinate vectors and their
signed permutation, with unit lengths. Summing
leaves just the first differing digit. Add the
equality kernel, of cost one, to settle ties.
Constant columns at either end are obtained by
altering the equality sign or choosing the extreme
cutoff. The row vectors are unchanged.

For an unordered pair of slots partition the rows
by their two private summaries, at most \(2^{2b}\)
groups. In each group order the rows by the difference
of the two outer real scores. At every column the
comparison is a signed threshold, since the private
summaries are fixed in this group. Sort ties consistently.
Keep the rows exactly if there are at most \(2^{72}\).
Otherwise use that many consecutive bins of sizes
differing by at most one and a representative in each.
At most one bin per column can be wrong, of relative
mass at most \(2^{-71}\). Every column on a fixed leaf
has the same uniform row distribution, including after
restricting to a group.

Use disjoint vector coordinates for the different
groups. The row uses one block and the column all
blocks. Thus each approximate signed comparison has
cost at most \(73\cdot2^b\). Make one comparison
per unordered pair and negate it for the reverse
order. On average over the entire leaf the expected
number wrong is bounded by
\[
                 \eta=\binom L2\,2^{-71}<2^{-24}.           \tag{1}
\]
Approximation can make the tournament nontransitive.
Every wrong edge changes the counts of only two
endpoints. The expected number with fewer than six
defeats is at most \(6+2\eta\). To cover the true
top-six success event, add \(\eta\) separately for
the probability of any mistake.

### From comparisons to selection weights

Write \(t_i\) for the number ahead of slot \(i\)
in the approximate tournament. The matrix
\(M_i=2t_i/(L-1)-1\) averages signed comparisons
and has cost at most \(73\cdot2^b\). Use the
[discrete step polynomial](selector_sieve.md)
of degree at most \(D=35999\) with uniform error
\(\delta=2^{-30}\) for \([t<6]\) on the integers
\(0,\ldots,L-1\). The [rational check](prime_fold_ranking.py)
rechecks the projection estimate with \(d=D+1\),
\(\beta=d^2/L\) and
\(S_d=\sum_{j=0}^5\prod_{s=1}^j
(3+d(d+1)/(s(L-6)))\), namely
\(S_d^2 e^{-\beta}(1+10/(\beta-9))<2^{-60}\).

Add \(\delta\) to the polynomial and write it in
the scaled variable \(M_i\), obtaining a nonnegative
weight \(B_i\) on this finite domain. The weights
dominate approximate membership and have total mean
at most \(s=6+2\eta+2L\delta\).

Set \(g=\lfloor(L-1)/D\rfloor\) and use the \(D+1\)
interpolation nodes \(z_j=2jg/(L-1)-1\). All are
scaled integer arguments, so the polynomial values
there have magnitude below two. Every factor
\(M_i-z_j\) costs at most \(74\cdot2^b\).
The absolute denominator for node \(j\) is
\((2g/(L-1))^D j!(D-j)!\). Summing the Lagrange
formula gives a bound on the cost of **each** weight,
\[
  2\frac{(74\cdot2^b(L-1)/g)^D}{D!}
  \le 2\left(\frac{3\cdot74\cdot2^b(L-1)}{gD}\right)^D
  <2^{1+(b+8)D}.                                           \tag{2}
\]
This estimate uses the **average** comparison matrix
and has no power of the number of competitors left in
its base. Real score precision never enters the bound.

## Sieve on unequal windows

Use the [nonnegative corrected square](prime_selector_correction.md)
at
\[
 A=18000(b+8)+4100,\qquad u=r+4A+16384,\qquad
 v=2l-2u,\qquad
 z=\left\lfloor\frac{(u+v-2r-4A-128)A}{4(A+6)}\right\rfloor .
\]
Here \(A\) is the sieve cutoff exponent called \(a\)
in that proof. All rows have \(z\ge22A\). Keep
squarefree divisors up to \(2^z\) with primes above
\(2^A\) and coprime to the two leaf lcms \(U,V\).
The normalized majorant has constant \(31/30\),
value at least \(G\) on primes, and primitive
frequency coefficients at most \(q^{-1+6/A}\)
for \(2^{2A}<q\le2^{2z}\). The bound
\[
 G^{-1}\le \frac{1.782 A}{z}
      \exp(1.41/(A\log 2)+3\cdot2^{-42}+2^{-60})=:I
\]
includes the removed lcm primes. The two label slopes
on the progressions are \(mU,2^umV\). They are
invertible at the retained denominators.

Write \(p_\ell\) for true leaf mass at fixed \(h\),
\(w_\ell=1/(UV)\). For the frequency band
\(2^j<q\le2^{j+1}\), the additive large sieve on
the two progressions gives a contribution per slot
before dividing by \(G\) bounded by
\[
    2^{E(j)}\sqrt{p_\ell w_\ell}\;2^{1+(b+8)D},\qquad
 E(j)=1-j(1-6/A)+\tfrac12
             \sum_{t\in\{u,v\}}\max(0,2j+3+r-t).            \tag{3}
\]
Indeed each factor vector coordinate is supported
on its side of the leaf. The scalar large sieve
with spacing \(2^{-2j-2}\) applies to each coordinate.
Cauchy–Schwarz over frequencies and coordinates
bounds the product of root mean squares by the
factorization cost times \(\sqrt{p_\ell}\).
The two progression lengths contribute the factors
bounded by \(1/U\) and \(1/V\) in the squared
estimates, each inflated by
\(1+(1+2^{2j+2})2^{r-t}\). This gives (3) including
both endpoints.

By the CRT reference measure,
\(\sum_\ell w_\ell\le2^{16000}\), while
\(\sum_\ell p_\ell=1\). Thus summing the square
roots costs at most \(2^{8000}\). The convex
function \(E(j)\) attains its largest value at
an endpoint of \([2A,2z-1]\). Even after charging
\(2z\) bands and \(2^{24}\) slots, (3) sums below
\(2^{-54}\) in each row. The [replay](prime_fold_ranking.py)
uses exact rational exponents, obtaining at most
\(-143\) in the least favorable row. Consequently
the probability in the table is bounded by
\[
             \eta+I\big((31/30)s+2^{-54}\big).
\]
This also holds after averaging over \(h\) and
the grid, with no assumption of prime independence.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_fold_ranking.py
~~~

The [control](prime_fold_ranking.py) used the same reduced
shift sampler as the [transformed scores](prime_shared_distance.py),
with \((k,n,W,u)=(64,57,3,7),(80,67,105,15)\),
two endpoints and 96 pseudorandom anchors per grid
from seeds \(107000+k\). All 1,568 original words,
paired counts, dense mixtures and 196 top-six lists
agreed with direct evaluation, including 12 lists
with tied scores. Omitting the first and second
carry contributions changed 1,169 and 1,266 count
pairs respectively. The transformed distance differed
in 1,412 cases. The threshold check matched all 5,460
exact comparisons. On 150 reduced columns, uneven
bins gave 387 mistakes within the bound. The second
test found 24 directed cycles, so charging the two
endpoints matters. Interpolation passed at 596 points.

The replay took .57 M4 CPU seconds, .67 wall seconds
and 51,560,448 bytes peak RSS. The mathematical
factorizations are proof devices. A direct scan of
the original distances still examines
\(2^{24}l=1,393,321,381,462,016\) pairs, with extra
costs for grids, offsets, any learned aggregation,
ranking, proof and replay. The probability bound
already grants free access and free processing.
There is no measured enrichment or acquisition saving.
