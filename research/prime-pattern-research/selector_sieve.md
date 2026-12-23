# Prime yield after observing a screened block

## Protocol · 2026-12-17

Use the [TF25 family](zero_queries.md) and historical
[proof price](trit_index.md). Grant the full residues
at every trial prime, all survivor positions, free
training and computation on the permitted information,
and one through five choices of candidate. Target
at least 50% discovery. Aim to rule out entire
observation or ranking classes by bounding actual
prime incidence before any statistical fit.

1. For a uniform remaining start parameter, bound
   arbitrary adaptive ranking when one contiguous
   interval of unknown bits remains. Check truncation
   at the end of the parameter interval and how the
   conclusion changes for short or fragmented gaps.
   For scattered unread bits try transitions in
   dyadic fractions with at most five known bits
   between successive unobserved bits. Include an
   adversarially assembled set of widely spaced bits.
2. Split 170 million bits into two equal halves.
   Permit arbitrary computation on each half and an
   interactive transcript. Try a square majorant of
   the true prime indicator using squarefree moduli
   with prime factors above \(2^a\) and modulus at
   most \(2^z\). Bound the operator norm of its
   nonconstant part using separated frequencies on
   both halves. Test \(a=25,84,10000,1000000,2000000,
   5000000,10000000\) and \(z=21000000\) or higher
   when justified by dyadic summation. Check ordinary
   real rank and approximation to selection matrices.
   Seek a bound covering even nonlinear top-ranked
   selection by low-cost pairwise comparisons.
3. A competing shortcut may combine the halves
   before ranking. Grant the complete XOR of one
   half with a permutation of the other. Test a
   Fourier bound averaged over the joint word, trying
   arbitrary bijections of the whole half. Preserve
   a counterexample to a proposed uniform conditional
   bound if exceptional words exist.
4. Use exhaustive small checks and independently
   computed arithmetic. On reduced grids check the
   sieve coefficients by direct divisor expansion,
   exact rational transforms and numerical singular
   values. Compare selected prime counts with the
   bounds. Check top-five approximation on every
   integer rank in a small population and via
   inequalities across the target interval. On
   words up to eight bits test folded distributions
   by direct enumeration and Walsh transforms for
   identity, reversal and nonlinear permutations.
   Use fixed deterministic grids and the existing
   small census for any proof timing comparison.

Any surviving arithmetic discrepancy rejects the
corresponding bound. Distinguish the actual
probability upper bounds from heuristic cost models.
Charge discovery and independent proof replay. New
holdouts, GPU time and target-sized powers are
unnecessary for these tests.

### Refinements before running the checks · 2026-12-18

Use two additional adversarial tests. Let an adaptive
selector read an arbitrary 25% or 49% of the independent
start bits. For each denominator band seek two disjoint
windows with a high combined density of unread bits.
For real rank allow a pairwise comparison matrix of
rank through \(2^{96}\) for the best five, or \(2^{960}\)
for the winner. Approximate the count of candidates
ahead of a given slot by a polynomial in its rank
position, using the orthogonal projection on consecutive
integers. Check the projection formula exactly on
lengths 6 through 20. Transfer the communication bound
to the physical high and low digits of the candidate
by conditioning separately on trial residues. Check
costs under the ledger's 76-day reserve and under
free setup. Test a folded selector with a bijection
and with bounded fiber size. The accuracy test for
the selector polynomial is uniform error below
\(2^{-37}\) on seven million ranks.

### Transfer to common scores

Before the small score test, also check the case
where two parties independently produce arbitrarily
precise real scores, added before ranking. Approximate
each comparison by grouping its ordered rows. Measure
the fraction of pairs on which rounding changes the
comparison and charge changed selections even when
the approximate comparisons give a cyclic tournament.
Use all pairs of seven candidates on 32 by 32 grids,
at 1, 2, 4, 8 and 16 bins, for both winner and top
five. Include ties. Try a finite packing bound for
signs of low-real-rank score differences. Use the
same formulas at seven choices, the free-overhead
limit at the stated TF25 path cost.

### Direct step projection

The comparison control at seven choices has passed.
An independent prime-researcher review suggested
applying the discrete Laplacian to the projection of
the step itself. Test the stronger pairwise rank
budgets of \(2^{132}\) at five and \(2^{88}\) at
seven with 28,000 and 30,500 basis functions. Require
the same uniform error and recheck the finite
eigenvalue and residual identities on all degrees
at lengths 6 through 20. This reaches a pair of
64-bit candidate summaries on one side at five
choices. Keep the initial proof as an independent
cross-check.

For the physical middle cut, test whether retaining
the degree-dependent endpoint weights in the direct
projection lets us use 64-bit summaries for five
picks and 32-bit summaries for seven. Use 21,400 and
24,500 basis functions and require uniform error
below \(2^{-26}\). Check the finite weighted tail
identity against all the earlier eigenvectors.

## Population and timing

Use \(s=112000000,\ K_0=2^{220192807},\ B=2^{25}\)
and \(J\) the odd primorial through 41.
The [progression](zero_queries.md) is
\[
 N_i=2^s(k_0+J(Bb+i))-1,\quad 0\le i<B,
\]
where \(k_0\) is the first multiplier at least \(K_0\)
making \(N_0=33554527\bmod J\). Use a uniform full
block below \(2K_0\). There are \(W>2^{220000000}\)
such blocks. Condition on \(b=b_0\bmod P\) where
\(P=\prod_{41<p\le B}p\). This gives the complete
trial mask and every trial residue for every slot.
Use the first \(K=7000000\) surviving positions.
A shortage can be counted as failure or conditioned
away since each fixed mask is treated separately.

The remaining parameter \(m=(b-b_0)/P\) is uniform
on an interval starting at zero of length greater
than \(2^{170676284}\), by the [primorial bound](word_sigma.md).
Give away its leading bits above position 169,999,999.
Outside a final incomplete chunk of probability below
\(2^{-676284}\), the low 170 million bits are independent
and fair. The two halves \(x,y\) of 85 million bits
give, for each fixed surviving slot,
\[
 N_i=A_i+H(x+2^{85000000}y),\quad H=2^s JBP .
\]
Any slope below is a unit modulo any integer whose
prime factors exceed \(B\). The results allow arbitrary
preprocessing of public information and independent
randomness. They concern a uniform remaining parameter.
Deliberately targeting a special value of its hidden
digits is a different sampling law.

The historical projection is 42.77103 days for a full
Lucas path or independent Fibonacci replay. A year
with 76 days reserved, one ms per raw position and
one replay leaves room for five full tests. Even free
selection and perfect uptime fit only seven tests
plus replay. All upper bounds grant free scoring
and count a prime in the proposed list as success.
They allow adaptive proof pass/fail feedback by
following the hypothetical all-failure path until
the first success. Other information from the proof
computation would need to be included in the selector.

## A spectral bound for actual prime incidence

The point of the following majorant is that a
procedure can read every bit, spend unbounded time
on either side and combine the results interactively.
The test measures how much combination is necessary.

Set \(X=2^a\ge B,\ Z=2^z\) well below every
candidate. Let \(\mathcal D\) contain 1 and the
squarefree numbers through \(Z\) with all prime
factors above \(X\). Write \(c_d\) for the Ramanujan
sum over primitive additive characters modulo \(d\).
Define
\[
 G=\sum_{d\in\mathcal D}\frac1{\varphi(d)},\qquad
 U(N)=\left(\frac1G\sum_{d\in\mathcal D}
       \frac{\mu(d)c_d(N)}{\varphi(d)}\right)^2 .
\]
Each prime has \(U=1\) and every value is nonnegative.
Grouping the harmonic series through \(Z\) by the
part supported on primes above \(X\), then grouping
that part by its radical, gives
\(G\ge\log Z\prod_{p\le X}(1-1/p)\).
At 25 bits use the lower bound 0.031 for the product.
At \(a\ge84\) the [explicit product bound](probe.md)
gives
\[
 1/G\le 1.782(a/z)\exp(1.41/(a\log 2)+3\cdot2^{-42}).
\]

### Coefficients of the square

Write \(U=\sum_q \gamma_q c_q\). The denominators
are squarefree, at most \(Z^2\), with all prime
factors above \(X\). Since \(c_p^2=(p-1)+(p-2)c_p\),
the constant is exactly \(1/G\).
For a prime in \(q\) there are three choices in a
term of the square. It occurs on just the left,
just the right, or both with the nonconstant part
retained. The absolute factors are respectively
\(1/(p-1),1/(p-1),(p-2)/(p-1)^2\).
The remaining common canceled product \(t\) contributes
\(1/\varphi(t)\), with sum at most \(G\). Thus
\[
 |\gamma_q|\le\frac{3^{\omega(q)}}{G\varphi(q)}
 \le \frac{q^{-1+2/a}}G .
\]
At \(q=p\) all three terms have the same cutoff
on \(t\), so
\[
 \gamma_p=-\frac{p}{(p-1)^2G^2}
 \sum_{\substack{t\in\mathcal D,\ t\le Z/p\\p\nmid t}}
       \frac1{\varphi(t)}.
\]
For composite \(q\) the bound is at most \(9/(GX^2)\).
Consequently \(G\max_{q>1}|\gamma_q|\le (X+1)/X^2\).

### Two independent sides

Use sides of \(2^u,2^v\) consecutive integer indices,
\(u\le v\). Allow arbitrary affine coefficients at
the two sides invertible at the denominators above.
Norms and inner products use uniform probability on
each side. For any retained band \(q\le Q\), each
primitive fraction is carried to another primitive
fraction with the same denominator by either slope.
On each side all frequencies are distinct with
circular separation at least \(Q^{-2}\).
The additive large sieve and Cauchy–Schwarz give
the following operator norm bound on that band's
matrix, omitting \(q=1\):
\[
 \max |\gamma_q|
 \sqrt{(1+Q^2/2^u)(1+Q^2/2^v)} .
\]
Indeed test it against unit functions of the two
variables and bound the two sums of squared exponential
transforms separately. The translation phase has
modulus one. [Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

Take all \(q\le2^{\lfloor u/2\rfloor}\) together,
costing at most \(2(X+1)/(GX^2)\). For each higher
band \(2^b<q\le2^{b+1}\) the base-two exponent of
the bound after multiplication by \(G\) is at most
\[
 1-(1-2/a)b+(b+1-\lfloor u/2\rfloor)_+
                 +(b+1-\lfloor v/2\rfloor)_+ .
\]
This is convex. The [rational checks](selector_bounds.py)
evaluate both endpoints, charging up to \(2z\) bands.
Their combined cost is at most \(1/(4GX)\) at each
reported setting. Thus for each slot
\[
 \|U(N_i)-1/G\|_{\rm op}\le\epsilon=3/(GX).
\]
The bound concerns the oscillating matrix, with the
constant Fourier term removed. It does not assert
the average over the finite rectangle is exactly \(1/G\).

### From operator norm to selection

For nonnegative weights \(A_i(x,y)\) of real rank
at most \(r_i\), singular-value decomposition gives
\[
 \mathbb E\sum_i A_i\,{\bf1}_{N_i\ {\rm prime}}
 \le \frac{\sum_i\mathbb E A_i}{G}
       +\epsilon\sum_i\sqrt{r_i}\|A_i\|_2 .
\]
Here \(\|\cdot\|_2\) is root mean square over the
rectangle. If these weights approximate actual
selection indicators with total mean absolute error
\(\Delta\), add \(\Delta\) to the right. This last
step uses the true binary labels, avoiding dependence
on the maximum height of the majorant.

An interactive protocol exchanging at most \(C\)
bits with public output has at most \(2^C\) leaf
rectangles. For a fixed list of up to \(k\) slots
on each leaf, sum the bound on the rectangle
indicators. Their RMS norms sum to at most \(2^{C/2}\).
The probability of any prime selected is at most
\(k(1+3\cdot2^{C/2-a})/G\) plus the discarded
endpoint. Include the output index in the transcript
if it depends on private information. Random coins
can be fixed before averaging.

| Public bits | \(a\) | \(z\) | Choices | Probability below |
| ---: | ---: | ---: | ---: | ---: |
| 19,800 | 10,000 | 40,000,000 | 5 | 0.223% |
| 1,999,800 | 1,000,000 | 40,000,000 | 5 | 22.276% |
| 2,999,800 | 1,500,000 | 40,000,000 | 7 | 46.778% |
| 3,999,800 | 2,000,000 | 40,000,000 | 5 | 44.551% |
| 19,999,800 | 10,000,000 | 37,000,000 | 1 | 48.163% |

For a single choice whose slot indicators each have
rank at most 1,024, Cauchy–Schwarz gives a total
norm multiplier at most \(\sqrt{1024K}<85000\).
Take \(a=25,z=39000000\). The prime chance is below
\(1.20238\cdot10^{-6}\), under 8.971 times the
TF25 model rate. This ceiling misses even the first
10-fold milestone. If every proposal on the failure
path satisfies this condition, a union bound requires
at least 415,843 tests for 50%, or 48,695.6 T4-years
including one replay at the assumed price. This is
a lower bound within a restricted model.

### Physical input digits

For a binary cut at bit \(c\) in the actual numbers,
write \(N_0=2^{s+25}t+l\), with fixed low word \(l\).
The integer \(t\) runs through a progression of step
\(JP\) once the trial residues are fixed. Its interval
has length \(2^{220192782}\) up to endpoint changes
of order \(JP\). Split \(t\) after \(q=c-s-25\)
low bits. Discard the two incomplete high endpoints
and the low strip of width \(J\) where an offset
might carry across the cut. Indeed the total
increment is less than \(2^{s+25}J\), and \(l<2^{s+25}\).
Fix the low residue modulo \(JP\). The high residue
is then fixed since the modulus is odd. The two
indices run independently on progressions of stride
\(JP\), with every possible high word common across
the block. The available low and high lengths before
rounding have logarithms at least
\(q-\log_2(JP)\) and \(332192807-c-\log_2(JP)\)
up to endpoint terms. Partition each side into full
chunks and give away the chunk indices.

| Physical cut \(c\) | Low bits retained | High bits retained | Minimum spare bits | Five choices with 2,999,800 bits |
| ---: | ---: | ---: | ---: | ---: |
| 166,096,404 | 4,700,000 | 116,700,000 | 72,616 | 46.087% |
| 222,000,025 | 60,000,000 | 60,000,000 | 676,237 | 47.733% |

The two endpoints, carry strip and both incomplete
chunks together cost below \(2^{-128}\) at either
cut. The table uses \(a=1500000\) with \(z=29000000\)
and \(28000000\), respectively. At the physical
middle cut even seven choices with 2,199,800 bits
have probability below 47.316% at \(a=1100000\).
These statements are per uniform block. They charge
all cross-cut information in the transcript beyond
the specified public data.

## Ranking all seven million candidates

A global ordering can require far more communication
than one comparison. Here the restriction is on
each individual comparison. A public tie convention
makes the order total. Let \(t_i\) count slots ahead
of slot \(i\). If each comparison matrix has real
rank at most \(2^R\), then
\(\operatorname{rank}(t_i)\le K2^R\).
For a degree-\(D\) polynomial evaluated entrywise,
\[
 \operatorname{rank}(p(t_i))
 \le \binom{K2^R+D}D
 \le \left(\frac{3(K2^R+D)}D\right)^D .
\]
Expand in the coordinates of a rank factorization
and count monomials. Only integer arguments from
0 to \(K-1\) matter. We need a polynomial uniformly
within \(\eta\) of \([t<k]\) there. Adding \(\eta\)
gives a nonnegative majorant with sum at most
\(k+2K\eta\) and each value at most \(1+2\eta\).
The spectral error is at most
\(\epsilon\sqrt{K r (1+2\eta)(k+2K\eta)}\)
where \(r\) is the displayed rank bound. Below,
even \(2^{-90}/G\) covers this error.

### Endpoint interpolation

For counting measure on \(0,\ldots,n-1\), let
\(P_{n,d}\) be the projection of the indicator of
zero onto polynomials of degree below \(d\).
Write \(D_d(n)\) for the Gram determinant of
\(1,t,\ldots,t^{d-1}\). The squared residual is
\[
 B_d(n)=D_d(n-1)/D_d(n)
       =\prod_{i=1}^d\frac{n-i}{n+i-1}
       \le \exp(-d^2/n).
\]
Indeed removing the zero row and translating the
remaining grid gives the determinant ratio by the
rank-one determinant lemma. Each power sum is a
polynomial in \(n\), giving degree at most \(d^2\)
for the determinant. At \(n=0,\pm1,\ldots,\pm(d-1)\)
the Gram matrix has rank at most \(|n|\), using the
negative of the reversed sum for negative \(n\).
The determinant thus vanishes to order at least
\(d-|n|\), exhausting the degree. It is positive at
\(n=d\). Taking the ratio of these factors gives
the product. Apply
\((1-x)/(1+x)\le e^{-2x}\) with
\(x=(i-1/2)/(n-1/2)\) for the last inequality.

The first construction uses
\[
 \sum_{j=0}^{k-1}\binom tj P_{K-j,d}(t-j).
\]
Terms at \(t<j\) vanish. At \(t\ge j\) the
projection approximates \([t=j]\), multiplied
by 1 at its center and at most \(K^j\) elsewhere.
Uniform error is at most \(kK^{k-1}e^{-d^2/(2(K+d))}\).
At \(k=1,5,7\), take \(d=20000,36000,43000\)
respectively. These give error below \(2^{-37}\)
at degrees 19,999, 36,003 and 43,005, handling
comparison rank bits 960, 96 and 56.

### Direct projection of the step

The independent review supplied a stronger method.
Put \(n=K\) and use the symmetric path Laplacian
with edge weights \(w_j=(j+1)(n-1-j)\) on edge
\(j,j+1\), zero beyond the ends. Acting on \(t^r\)
it preserves degree and has leading coefficient
\(r(r+1)\) for positive \(r\), by binomial expansion.
The orthonormal polynomial of degree \(r\) is thus
an eigenvector \(v_r\) with that eigenvalue, by
symmetry and preservation of lower degrees.

The projection residual for the step \([t<k]\)
has squared norm
\(\sum_{r\ge d}|\sum_{j<k}v_r(j)|^2\).
For \(1\le j<k\), the eigenvector equation at
\(j-1\) expresses \(v_r(j)\) in the previous
two values. The weight ratio is at most one
and \(w_{j-1}\ge j(n-k)\). Consequently
\[
 \left|\sum_{j<k}v_r(j)\right|\le S_r |v_r(0)|,\qquad
 S_r=\sum_{j=0}^{k-1}\prod_{i=1}^j
       \left(3+\frac{r(r+1)}{i(n-k)}\right).
\]
A first bound replaces \(i\) by 1 and uses
\(|v_r(0)|^2\le B_r(n)\). The squared envelope
decreases for \(r\ge d\) if \(d^2>2(k-1)n\).
The resulting uniform error is bounded by
\(k\sqrt n (3+d(d+1)/(n-k))^{k-1}e^{-d^2/(2n)}\).

The sharper version retains every \(i\) and uses
\(B_r(n)=\sum_{\ell\ge r}|v_\ell(0)|^2\).
Set \(m_0=2(k-1)\), \(\beta=d^2/n>m_0\).
For \(r\ge d\), \(S_r^2\le S_d^2((r/d)^2)^{m_0}\).
Integrating this increasing weight against the
endpoint tails gives squared error at most
\[
 S_d^2\left(e^{-\beta}
 +\int_1^\infty m_0 u^{m_0-1}e^{-\beta u}\,du\right)
 \le S_d^2 e^{-\beta}
       \left(1+\frac{m_0}{\beta-m_0+1}\right).
\]
The last bound uses \(\log u\le u-1\). Each
coordinate error is at most the counting norm.
The [integer and rational checks](selector_bounds.py)
give the following ceilings including endpoints.

| Split | Top \(k\) | Pair rank bits \(R\) | Degree | Uniform error below | Prime chance below |
| --- | ---: | ---: | ---: | ---: | ---: |
| Remaining parameter | 1 | 960 | 19,999 | \(2^{-37}\) | 48.168% |
| Remaining parameter | 5 | 132 | 27,999 | \(2^{-37}\) | 44.551% |
| Remaining parameter | 7 | 88 | 30,499 | \(2^{-37}\) | 46.779% |
| Physical middle | 5 | 129 | 21,399 | \(2^{-26}\) | **48.010%** |
| Physical middle | 7 | 78 | 24,499 | \(2^{-26}\) | **48.726%** |

The first three rows use the settings for one,
five and seven choices in the communication table.
The physical rows use \(z=29000000\) and
\(a=1500000,1100000\), respectively.

For example let each candidate have one 64-bit
summary computed from the low side, with arbitrary
public information. Its score can be any function
of **its own summary** and the entire high side.
A comparison sees the two summaries, so at most
\(2^{128}\) distinct rows occur, within the five-pick
bound. The same applies in reverse. At seven picks
two 32-bit summaries fit easily. If every comparison
can inspect all seven million summaries, they could
collectively encode an entire side and this argument
does not apply.

### Real-valued scores without a bit limit

An approximate tournament also suffices. If the
mean per-pair disagreement is at most \(\xi\), the
expected number of changed top-\(k\) indicators is
at most \(\Delta=K(K-1)\xi\). Only the two endpoints
of a wrong comparison can change their counts.
Approximate rankings need not be transitive. Add
\(\Delta\) for changed hits and \(\Delta/G\) for
extra mass. The RMS estimate uses the new expected
mass and still fits the spectral slack.

* For an additive score \(f_i(x)+g_i(y)\), sort
  rows of each comparison by \(f_i-f_j\). Partition
  them into \(2^{56}\) equal bins and use one
  representative per bin. Each column is a threshold,
  so at most one bin per column has errors. This
  gives \(\xi\le2^{-56}\). The same proof applies
  whenever each pair has its own monotone row order.
* A homogeneous two-coordinate comparison is a
  half-circle of row directions for each column.
  Keep the zero row type separate. Order nonzero
  directions by angle and take at most \(2^{56}-1\)
  consecutive bins. Their maximum mass is at most
  \(1/(2^{56}-2)\) including integer rounding.
  At most two bins straddle endpoints. This covers
  products \(f_i(x)g_i(y)\), including signed scores.

For the remaining-parameter split the respective
five-pick caps are **44.626% and 44.700%**. The
seven-pick caps are 46.851% and 46.924%.

More generally, suppose a comparison is the sign
of a real matrix of rank at most \(d_0\). Its rows
are homogeneous halfspace classifications of the
column vectors, VC dimension at most \(d_0\). Fix a
maximal set of \(M\) rows separated in disagreement
fraction by more than \(2^{-56}\). Using
\(n_0=\lceil 2^{56}(2\log M+1)\rceil\) random columns,
the union bound leaves a positive chance of keeping
all these rows distinct. The Sauer bound then gives
\(M\le(e n_0/d_0)^{d_0}\) for \(n_0\ge d_0\).
This implies \(M<2^{64d_0}\): at
\(\log_2(M)/d_0=64\) the right-hand base is already
smaller than \(2^{64}\), and exponential growth
beats the linear base thereafter. Each row can
be replaced within \(2^{-56}\) by one packing row.
Thus even signs of real rank-15 differences obey
the 48.268% one-pick ceiling. The argument also
covers rank-two differences at five picks with
the improved 132-bit comparison bound.

## Adaptive bits and folded words

Fix the observations, random coins and training
data. The unseen bits at any leaf of an adaptive
bit-query tree remain independent and uniform.
The procedure may choose its favorite surviving
slot at that leaf. Each of the following arguments
therefore permits arbitrary joint ranking of all
slots with the information it specifies.

### An interval or an arbitrary scattered mask

If \(h\) consecutive bits remain unread, freeze all
other bits. Each candidate runs through a primitive
progression of length \(2^h\), with stride having
precisely the prime divisors through \(B\). Interval
Brun–Titchmarsh gives at most \(2/(0.031 h\log2)\)
per choice. Thus 187 bits suffice to bound one
choice below 49.775% and 931 bits suffice to bound
five below 49.989%. At shorter gaps this calculation
may leave 50% open.

For a bound depending only on the total fraction
read, apply the square majorant to each terminal
subcube. In band \(2^b<q\le2^{b+1}\), partition
the 170 million bits into complete windows of
length \(L=2(b+1)\), leaving a shorter tail. Choose
the two windows with fewest read positions.
If at most a fraction \(f\) of all bits was read,
the combined read fraction in the chosen windows
is at most \(\alpha=f(1+1/w)\), with
\(w=\lfloor170000000/(4z)\rfloor\ge2\).
Freeze the bits outside these two windows. For a
window with \(t\) read bits the density of the
remaining subcube relative to the whole window
has RMS \(2^{t/2}\). Use the operator bound on
the two window densities. Their product costs
at most \(2^{\alpha L}\). The slopes differ by
powers of two, so the frequency separation persists.
The relative error after summing all bands is
bounded by
\[
 4\sum_{b\ge a}2^{-\lambda b},\qquad
 \lambda=1-2/a-2\alpha .
\]
The pair of windows can vary by band and transcript.
For \(f=1/4\) use \(a=256,z=21000000\).
Five choices give below **0.01095%**.
For \(f=0.49\) use \(a=4096,z=500000\).
Five choices give below **7.303%**. These are
ceilings on actual prime incidence with the trial
residues already supplied.

### Periodic gaps and a counterexample

Suppose at least one bit in every six consecutive
positions is unread. Use the [Fourier Gram bound](digit_sieve.md)
on primitive fractions of denominators through
\(2^{b/2}\) with prime factors above \(B\). The
off-diagonal differences have denominators through
\(2^b\). If the total absolute Fourier mass at the
latter nonzero reduced frequencies is \(E\), then
the prime fraction is at most
\(2(1+E)/(0.031 b\log 2)\) by the same radical sum.

At frequency \(\alpha\), the modulus from the
unobserved positions is the product of
\(|\cos(\pi 2^i\alpha)|\) there. Use disjoint
windows of \(2b+g\) consecutive positions with
\(g=6\). Each adjacent change in the last \(2b\)
binary digits of the shifted frequency gives a
doubling in \([1/4,3/4]\). Assign it to the nearest
preceding available position, including itself.
The distance is at most \(g-1\), so the factor
there is at most
\(\rho_g=\cos(\pi/2^{g+1})\).
Each such position receives at most \(g\) possible
change flags and has at most \(2^g-1\) nonempty
patterns. The shifted \(2b\) digits separate all
the reduced fractions because their spacing is at
least \(2^{-2b}\). Neither constant word is possible.
Counting occupied groups and using Hölder across
\(L_0\) windows gives
\[
 E\le2\left[(1+(2^g-1)\rho_g^{L_0})^{2b}-1\right].
\]
The free positions can vary by window. The same
count bounds each Hölder factor. With \(b=1024\)
and \(L_0=80000\), \(E<9.836\cdot10^{-6}\);
the five-choice bound is **45.449%**.

For very sparse placements a uniform Fourier
cancellation claim fails. Leave exactly positions
\(0,61,122,\ldots\) free. Modulo the Lucas–Lehmer
certified prime \(q=2^{61}-1\), the variable part
is just the weight of 2,786,886 bits. At the
frequency canceling the stride modulo \(q\),
the absolute coefficient is
\(\cos(\pi/q)^{2786886}>1-2^{-98}\). This exhibits
a limitation of the mass estimate. It gives no
demonstrated prime enrichment.

### An 85-million-bit XOR observation

Allow arbitrary ranking from the joint word
\(z'=y\mathbin{\mathrm{XOR}} f(x)\) alone given
the public data. The map \(f\) can be any fixed
bijection on the low half. More generally allow
maximum fiber size \(2^t\). Since \(y\) is fair,
\(z'\) is uniform and \(x\) remains fair at each
word. At a nonzero rational frequency for the
remaining parameter, let \(F(u)\) be the sum of the
low-side phases over \(f(x)=u\) and \(H(y)\) the
high-side phase. The conditioned coefficient is
their normalized XOR convolution. Parseval on the
Boolean cube bounds its mean absolute value by
\[
 \|F\|_2 \max_\lambda|\widehat H(\lambda)|
 \le 2^{t/2}\prod_{i=0}^{84999999}
 \max\{|\cos(\pi 2^i\beta)|,|\sin(\pi 2^i\beta)|\},
\]
where \(\beta\) is the frequency times the high
stride. Indeed the mean square fiber count is at
most \(2^t\) and the Walsh transform of the high
phase factors digit by digit. Whenever
\(2^{i+1}\beta\bmod1\in[1/4,3/4]\), the corresponding
factor is at most \(\cos(\pi/8)\).

Apply the same word count to the high half after
skipping the first bit. Each change can be counted
individually. The code uses the weaker factor of
three per occupied group from \(g=2\), and applies
the fiber penalty once. The conditional Gram bound
holds simultaneously for all offsets since they
only change phases. Averaging after ranking is thus
valid. For bijections use \(b=100000,L_0=424\).
Five choices give below **0.4654%**. Even with
\(t=96\), \(b=50000,L_0=849\) gives below **0.931%**.

This is an average over the folded word. At the
all-ones word with identity \(f\), put \(M=2^{85000000}\).
Then \(x+My=(M-1)(M-x)\). The trial-certified prime
269,089,806,001 divides \(2^{125}-1\) and hence
\(M-1\). A corresponding nonzero Fourier coefficient
has modulus one. An additional private half combined
with an invertible fold would also reveal both halves.

## Verification and decision

~~~sh
/usr/bin/time -l nice -n 15 python3 -B selector_bounds.py
/usr/bin/time -l nice -n 15 python3 -B selector_checks.py
~~~

The [small arithmetic checks](selector_checks.py)
matched 87 Fourier coefficients across three sieve
settings and 384 direct identities. Nine matrices
of side 64 passed the numerical operator checks.
Each setting used \(N=1+h(z+j+t)\) where \(h\)
is the primorial through 2, 3 or 5, \(z=15,21,37\)
respectively, \(j=1,5,11\) and \(0\le t<4096\).
Exact trial division labeled all entries. The
rank-one row and column control selected 9,828
entries with 3,045 prime incidences, against 11,342
among 36,864 in all. The grids overlap and are
arithmetic checks with no independent holdout claim.
No timing extrapolation or statistical inference
uses these labels.

Direct Gram–Schmidt matched 150 projection columns
and 390 rank checks. The path recurrence verified
195 independent eigenvectors and endpoint tails.
All 8,876 window checks and 56,448 folded-word
comparisons passed, including nonlinear permutations
and a two-to-one map. The ordered-row rounding
control included 107,520 pair decisions and 3,595
ties. Among 10,240 output cells, 820 had the wrong
number of selections after rounding. Counting only
valid total orders after approximation would have
missed these errors. The endpoint charge held in
every case.

Prime-researcher agents independently checked the
spectral coefficients, fragmented windows, Walsh
argument, interpolation and physical split. Their
review supplied the prime coefficient cancellation,
discrete Laplacian refinement and the carry strip.
The caps require no conjecture on prime counts.
They apply to the stated inputs, list sizes and
information restrictions. High communication, full
interaction across candidates, deliberate construction
and different proof costs remain open. No measured
speedup changes the [direct TF28 estimate](jacobi_order.md).
The new experiments used an Apple M4, Python 3.14.6
and NumPy on one low-priority core, with no GPU,
Colab, fresh holdouts or target-sized numbers.

Across five pricing and four control runs including
the refinements, the primary commands used 2.76
wall and 2.39 CPU seconds. Peak RSS was below 44 MiB.
Development, source checks and independent audits
are additional.
