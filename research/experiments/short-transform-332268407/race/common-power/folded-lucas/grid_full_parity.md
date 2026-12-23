# Comparing every bit of the candidates in an odd walk

Grant the complete trial-divisibility results through \(2^{50}\) on
all \(2^{28}\) labels in the [independent campaign](grid_rough_budget.md).
A selector using up to **8,100 adaptive comparisons** of functions of
the low and high halves, in the sense below, has probability below
**49.524%** of choosing a prime in 14 attempts. The comparisons can use
every bit of every actual label in the walk. A comparison of two
weighted bit sums with arbitrary real weights takes one such step.
[Offline replay](grid_full_parity.py)

| Comparison depth | 14 choices after 65,536 | 14 after \(2^{28}\) | 14 after \(2^{50}\) | 731 after \(2^{50}\) |
|---:|---:|---:|---:|---:|
| 1 | 0.009905% | 0.011848% | 0.024432% | 1.2757% |
| 64 | 0.16447% | 0.19674% | 0.40572% | 21.185% |
| 128 | 0.32150% | 0.38458% | 0.79311% | 41.412% |
| 1,024 | 2.52089% | 3.01584% | 6.22296% | — |
| 4,096 | 10.0765% | 12.0584% | 24.9297% | — |
| 8,100 | 19.9587% | 23.8937% | 49.5232% | — |
| 16,384 | 40.5288% | 48.5588% | — | — |

All columns are upper bounds. The middle cutoff includes 150 million.
At \(2^{50}\), replacing the comparisons with 4,096 adaptive XOR tests
gives a ceiling of 0.93661% in 14 choices. With 220,000 XOR tests the
ceiling is 49.821%. An XOR test includes an arbitrary parity of bits
of all labels, as well as XOR of arbitrary binary functions on the two
sides. As the model gives free access to trial results, the bounds
quantify selection separately from the cost of generating the results.

## What a comparison may read

Use \(N=332192810,\ X=2^N,\ H=2^{166096405},\ m=2q\), with the
[certified step](grid_select_fourier.md#full-interval), so q is a product
of 216,697 distinct 512-bit primes. Set \(n_0=1+m(\lfloor X/m\rfloor+1)\),
and let M be the largest power of two with \(n_0+m(M-1)\le2X\).
Thus \(M\ge2^{221243944}\) and \(mM>X/3\).
Draw independent walks of length \(L\le65536\) totaling \(2^{28}\)
positions, each with a uniform start a and independent uniform odd
slope b modulo M. The labels are
\[
             n_i=n_0+m((a+ib)\bmod M),\quad 0\le i<L.
\]

Fix random coins, q, one walk's slope, every other walk and all
previous test outcomes to failure. For each slot ask whether it is
ever nominated in at most g trials on that path. At each fixed
partition cell and strike transcript defined below, require that this
indicator be determined by an adaptive tree of the stated depth.
One node compares an arbitrary function of **all** \(n_i\bmod H\)
against another arbitrary function of **all** \(\lfloor n_i/H\rfloor\)
in the walk. Both functions may depend on the fixed information.
For a weighted bit threshold, move the high sum to the other side
of the inequality. Each slot can use a different tree. The condition
concerns the total decision to nominate a slot, including any ranking
or shortlisting needed to make that decision. The indicator of the
first success lies on the all-failure path with binary feedback.

The proof also covers any indicator F which, on each fixed transcript,
extends to a matrix on the rectangle below with entries in \([0,1]\)
and nuclear norm at most \(2^C\sqrt{\text{area}}\). The norm is the
sum of singular values. The comparison and XOR costs give
\(C=27c+e\) for at most c comparisons and e XOR tests on each path.
This form allows a different calculation of C for other selection rules.

## Turning the full labels into two coordinates

Write \(n=n_0+ma=\ell+Hz\), \(0\le\ell<H\).
Partition the base interval \([n_0,n_0+mM)\) at each index wrap
\(a=M-(ib\bmod M)\). There are at most L intervals, each with fixed
shifts \(n_i=n+d_i\). Retain the complete H-wide bins in each interval,
discarding the whole interval if fewer than \(H/2^{128}\) bins remain.
Split the low range at the possible carries \(-d_i\bmod H\) and keep
segments of length at least \(H/2^{128}\). There are at most L segments
since \(d_0=0\). Now every low word is a function of \(\ell\) alone
and every high word a function of z alone.

For each odd residue \(r=\ell\bmod m\), the high word obeys
\[
 z=(1-r)(H/2)^{-1}/2\bmod q .
\]
Here one can divide \(1-r\) by two as an integer. Thus the uniform
remaining addresses are disjoint rectangles in arithmetic coordinates
x,y of steps m in \(\ell\) and q in z. Each side has at least
\(2^h,\ h=55147400\) points since \(m<2^{110948865}\).
Changing x or y adds m or \(Hq\) to every label.

Discarding incomplete bins and short high intervals loses a fraction
at most \(6L/H+3L2^{-128}+2L/M\), by charging lengths
\(2H+X/2^{128}\) and two rounding errors per wrap interval. The low
segments lose at most \(L(2^{-128}+m/H)\) by counting each complete
bin. In total this is below \(6L2^{-128}\) per walk and \(2^{-94}\)
throughout the campaign. The partition, r and all shifts can be given
to the selector for free.

## Free strike data for every position

For a cutoff \(Y=2^b\) in the table, disclose n modulo each odd prime
through \(\min(Y,B)\), \(B=2^{19}\). For \(B<p\le Y\) let \(R_p\)
be the set of distinct \(-d_i\bmod p\), of size at most L. Disclose
the exact residue of n on a hit in \(R_p\), otherwise record a miss.
These observations identify every divisibility decision in the walk.
The proof only uses this information at the two larger cutoffs. At
the smallest cutoff, all trial residues are already given directly.

Consider first the ideal law of independent uniform residues of n.
The mean hit count above B is at most
\(L\log(C_Y/C_B)\), \(C_u=\prod_{p\le u}p/(p-1)\). The
[explicit product bound](https://arxiv.org/pdf/1002.0442#page=11)
gives the upper values \(\mu\) below. Keep transcripts with at most
A hits and let J be an even truncation order.

| b | \(\mu\) | A | J | Fourier denominator bits d |
|---:|---:|---:|---:|---:|
| 16 | 0 | 0 | 0 | 131,072 |
| 28 | 26,000 | 30,000 | 98,000 | 4,632,576 |
| 50 | 64,000 | 70,000 | 238,000 | 16,448,576 |

In the last two rows the ideal probability of exceeding A is at most
\(\exp(A-\mu+A\log(\mu/A))<2^{-300}\) by the exponential moment.
For a kept transcript let E indicate its prescribed exact residues,
including all hits. Let V count violations of the prescribed misses.
The true indicator I, upper approximation U and gap J' satisfy
\[
 I=E[V=0],\qquad U=E\sum_{j=0}^J(-1)^j\binom Vj,\qquad
 J'=E\binom VJ,\qquad U-J'\le I\le U .
\]
At the smallest cutoff take \(U=I=E,\ J'=0\).
If the ideal mass of I is v, then
\[
 \mathbb E_{\rm ideal} J'\le
 v\exp(\mu/(1-L/B))(e\mu/J)^J <2^{-300}v .
\]
Indeed the omitted miss probability is at least
\(\exp(-\mu/(1-L/B))\), and the expected binomial is at most
\(\mu^J/J!\) independently of E. Both U and J' are nonnegative.

Every Fourier denominator in these expressions divides a product of
the disclosed small primes and at most \(A+J\) larger ones. The
[primorial bound](grid_rough_line.md#exact-addresses) gives at most
\(d=2\min(B,Y)+b(A+J)\) bits in the exponent of two. Use frequencies
reduced modulo one. Each coefficient of U or J' has magnitude at
most its ideal mean. Every denominator is coprime to m and \(Hq\).
For each nonconstant frequency its average on either rectangular axis
has magnitude at most \(2^{d-h}\) by the geometric sum. There are
at most \(2^{2d}\) frequencies, so the rectangle mean differs from
the ideal mean by relative error at most \(2^{4d-2h}<2^{-300}\).
Consequently the rectangle mass of omitted transcripts and the sum of
mean excesses \(U-I\) over the kept transcripts are each below
\(2^{-290}\), by summing the two approximations. This transfers the
calculation to the actual simultaneous masks on a finite interval.

## The sieve bound for the chosen candidates

For an integer \(C\ge0\) set
\[
 t=C+80,\qquad
 s=\left\lfloor\frac{(h-2d-t-8)t}{2t+4}\right\rfloor ,
 \qquad s>t .
\]
Use the [Selberg square W](grid_half_selection.md#a-majorant-with-small-correlations-across-the-cut)
on a slot's label \(n_i\), with squarefree denominators through \(2^s\)
supported on primes above \(2^t\) outside q. The square majorizes
the prime indicator. Its mean and the bound on that mean are
\[
 G^{-1}=\left(\sum_{\text{allowed }a}1/\varphi(a)\right)^{-1}
 \le e^\gamma(t/s)(1+0.2/(t\log2)^2)(1+2^{-492}).
\]
A nonconstant coefficient at denominator w is bounded by
\(4^{\omega(w)}/(wG)\) with \(w\le2^{2s}\). The frequencies of U
use primes through Y, disjoint from those of W. Hence each product
frequency has a unique decomposition, and its coefficient gains at
most the factor \(\bar U=\mathbb E_{\rm ideal} U\).

On a rectangle of area R let \(D=U(W-1/G)\). In the band
\(2^k<w\le2^{k+1}\) the combined frequencies have separation at least
\(2^{-2(k+1+d)}\) on both axes because m and \(Hq\) are units there.
Applying the [separated-frequency estimate](grid_circle_vaughan.md#mean-square-for-linear-sums)
on the two axes as in the linked square argument gives
\[
 \frac{\|D\|_{\rm op}}{\sqrt R}
 \le\frac{\bar U}G\sum_{k=t}^{2s-1}
 2^{-k+2(k+1)/t}\big(4\pi+2^{2k+2+2d-h}\big)
 <\frac{\bar U}G 2^{7-t}.
\]
After extracting \(2^{-t}\), the two geometric sums are bounded by
\(16\pi a/(1-a/2)\) with \(a=2^{2/t}\), and \(1/64\).
For the second sum the last term before extraction is at most
\(2^{-t-7}\) by the choice of s.

For a fixed slot and transcript let F be its nomination matrix.
The contribution to the hit probability is at most the rectangle
average of FUW. Pairing the operator and nuclear norms bounds it by
\[
 \frac{\mathbb E[FI]+\mathbb E[U-I]+\bar U\,2^{7-t+C}}G .
\]
Sum over kept transcripts, pay for omitted ones, and average over all
other variables. The true nomination terms across slots sum to at most
g for g choices. The ideal means sum to at most \(1+2^{-300}\) per
slot. Summing over the \(2^{28}\) slots, the success probability is
therefore at most
\[
                        (g+2^{-40})/G+2^{-90}.
\]
Only independence across the original walks is used when conditioning
on every other walk. A sampler with dependent seeds requires its own
conditional estimate.

## Why the cost is 27 per comparison

Sort the rows by the low-side function. For each column the accepted
rows form a prefix. Decompose this prefix into aligned dyadic intervals,
at most one at each level. Give each row a vector marking the intervals
containing it and each column a vector marking its chosen intervals.
Their dot product is the exact comparison matrix. Ties can be included
or excluded by the endpoint rule. The other branch is also a prefix
after reversing order. There are at most
\(\lceil H/m\rceil\) rows, so the number of levels is below
\(2^{26}\) using \(q\ge2^{511\cdot216697}\). The product of the two
maximum vector norms is bounded by this number of levels.
An XOR branch is an equality between bits up to a flip. Unit coordinate
vectors give norm product one.

For a path use tensor products of the row and column vectors, multiplying
the bounds. A matrix of these dot products has nuclear norm at most
the product of the two factor Frobenius norms, hence at most
\(2^{26c}\sqrt R\) for c comparisons. There are at most \(2^{c+e}\)
accepted leaves for c comparisons and e XOR tests per path. Summing
proves the asserted cost even when a comparison matrix has full rank.

## Small checks

With \(X=2^{22},\ q=17,\ M=65536,\ L=8,\ b=15971\) as the slope,
the independent label and split implementations agreed on every
position of the 65,052 starts in 992 retained rectangles. The remaining
484 starts lay at incomplete high bins. The replay tested 413 dyadic
factorizations of comparisons including ties, and checked their nuclear
norms. A separate four-prime example verified the two transcript
inequalities on all 17,017 residues.

On all 65,536 starts, 65,103 had a survivor through 13. Taking the
first gave 23,241 prime choices. Taking the largest number of one-bits
among surviving labels, breaking ties toward the first, gave 22,973.
The comparison uses one reduced progression and one fixed slope.
The full-size ceilings use interval arithmetic and the arguments above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_full_parity.py
~~~
