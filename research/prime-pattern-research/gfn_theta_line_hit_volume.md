# Cost of listing true divisor hits on a sampled prime progression

## Protocol before the numerical and small-panel checks · December 21, 2026

A [clipped list of positions](gfn_theta_line_occupancy.md)
can be large even if the final test leaves very few hits.
Count only actual proper coprime pairs of the
[positive progression](gfn_theta_line_linear.md#two-complete-progressions)
at the chosen start. Consider an evaluator that writes
each smaller factor in ordinary binary at least once to
device memory, with every other field and operation free.
Use the [320 GB/s T4 traffic model](shared.md), with
decimal GB. Test whether this volume alone exceeds a
full year on at least half the starts on each of the
[43-million and 49-million rows](gfn_theta_line_rays.md#physical-choices-and-supply).
Include the [1,562-band design](gfn_theta_line_dyadic.md)
as a short-supply control. Derive a one-sided bound by
summing over common divisors in the second moment.
Count lost noncoprime pairs in the first moment directly.
Do not assume that divisor hits are independent.

Next test the actual all-even path of the 25-answer
interval policy. Include a first-moment upper bound on
finding a prime early and charge an explicit list for
the visited prefix if the algorithm continues. Allow
arbitrary dependence between the cost and the prime
labels. Use the nominal wheel rate as a **marginal
upper bound** only in this comparison. Charge 75 days
for setup, generation, incidents and retries plus proof
and independent replay at twice the existing unit tariff.
Reject this implementation at the one-year target if a
rigorous prefix bound plus the assumed early prime
ceiling is below .5. Try a deterministic subset of
the smaller factors, retaining at most u prime factors
with multiplicity between the wheel and \(2^R\).
This should suppress the common-divisor second moment
faster than the first. Start with \(R=\lfloor L/100\rfloor\),
test ratios 1/40 through 1/400 and integer u from 6
through 20. Vary only proof parameters on the same
population. No fitted probabilities or physical labels.

Check short progressions for wheels through 5, 7, 11
and 13, with the last wheel for transfer. Compare actual
gcd tests with lifted exclusions, first and joint
residue counts with direct division on finite intervals,
and weight and convolution inequalities on the finite
supports. Require failures on dropping the gcd and on
assigning a shared prime to two congruent coefficients.
Target under one low-priority M4 CPU second. No GPU
or cloud. This test addresses explicit output. Scalar
sums, compressed representations, a single witness
per composite and methods skipping a branch can have
different costs.

### Refinement after the two-group pilot

The floating-point pilot suggested that two completed
groups suffice. Test the weaker existing assumptions of
total prime mean at most 1.2 and squared concentration
at most .15, using the other 25 group masses to bound the
first. Include all four 112-million-bit rows. To avoid
a prime-count estimate at enormous arguments, choose
the first prime cutoff giving a harmonic product at least
11,500, below \(2^{\lfloor L/100\rfloor}\). Fix u at 11
for all four rows. Use rational arithmetic throughout
the final bound, including upward rounding for seconds.

## Counting records that survive every test

Fix n slots before drawing w. Write \(N_i=1+Fwk_i\)
where \(w=w_0+6j,\ 0\le j<W\) uniformly and \(k_i\)
are distinct positive coefficients one modulo three
below \(Y=2^{26}\). All prime factors of \(6Fk_i\)
are at most Y, and every prime through Y divides 6F.
In the four 112-million-bit designs and the 1,562-band
control, put \(D=2^L\) with \(2L+128\le\log_2 W\),
\(10^5<L<Y\). In each row below \(D<J\) and \(D^2<N_i\).
Use any fixed subset S of integers in \([2,D]\) with
all prime factors above Y, called rough here. Write
\[
 Z=\sum_i\sum_{d\in S}(\log_2d)
       [d\mid N_i][(d,N_i/d)=1].
\]
Each hit is an actual smaller partner in the unbalanced
branch, satisfying the entire binary and odd conditions,
the particular w and k, orientation and the gcd. Its
ordinary binary encoding takes more than the indicated
weight. Distinct slots cannot share a prime divisor,
since it would divide \(k_i-k_j\). Thus the list of d
is already distinct, even across slots. Output numbers
here concern a list of pairs before any other cancellation
with their groups.

### Harmonic bounds

For real \(x\ge0\) let \(G(x)\) sum \(1/d\) over rough
\(d\le2^x\), including one. Set G to zero at negative x.
For \(\lambda=(\log 2)\prod_{p\le Y}(1-1/p)\), using
natural log without a base,
\[
 \lambda x\le G(x)\le\lambda x+20,\qquad
 .0214987664129=\lambda_-\le\lambda\le
 \lambda_+=.02164004249325 .
\]
The [finite product bounds](cf_sieve.md#a-finite-sieve-calculation-without-constructing-the-primorial)
include the odd primes, so divide by two for p equal to
two. For the lower bound decompose each positive integer
into its smooth and rough parts. The harmonic sum through
\(2^x\) exceeds \(x\log 2\) and is at most G times the full
smooth harmonic product. For the upper bound start at
all integers with additive error one. Removing prime p
changes the current function H to
\[
 (1-1/p)H(x)+[H(x)-H(x-\log_2 p)]/p .
\]
The difference is at most \(1+\log p\) by the ordinary
harmonic interval estimate, including a partial first
interval. The error stays below 20 by convexity.

### First and second moments

Let \(A=\sum_{d\in S}(\log_2 d)/d\). For the entire rough
set \(A=LG(L)-\int_0^LG(x)\,dx\), so
\(A_-\le A\le A_+\) with \(A_\pm=\lambda_\pm L^2/2\pm20L\).
For a subset we retain the upper bound and will lower
\(A_-\) explicitly. For one slot, d gives one class of j
modulo d. A failed gcd requires \(pd\mid N_i\) for some
prime dividing d, including when d itself has a square.
Summing over \(d=pa\) bounds lost weight per slot by
\(LG(L)\sum_{p>Y}p^{-2}\) before endpoint errors.
The sum is at most \(1/Y\), even counting all integers.
Errors for the first moment and these exclusions total
at most \(DL(1+L/26)/W<2^{-64}\) per slot. Thus
\[
 \delta=L(\lambda_+ L+20)/Y+2^{-64},\qquad
 \mathbb E Z\ge n(A-\delta).
\]
This charges individual lost hits directly, with no
panel-wide squarefreeness assumption.

For an upper second moment, allow all hits before the
gcd. Within a slot d,e give one class modulo their lcm.
Across different slots their classes are incompatible
unless they are coprime, in which case the modulus is
de. Total endpoint error is at most \(n^2 D^2 L^2/W\).
Subtracting the squared mean gives
\[
 \operatorname{Var} Z\le n M_2+n^2(2A_+\delta+2^{-64})=V ,
 \quad
 M_2=\sum_{d,e\in S}
     \frac{(\log_2 d)(\log_2 e)}{\operatorname{lcm}(d,e)} .
\]
Here and below an upper bound on \(M_2\) suffices.
Take \(g=(d,e),d=ga,e=gb\) then drop \((a,b)=1\).
For \(y=\log_2 g\), each inner sum is bounded by
\[
 \sum_{a\le D/g,\ {\rm rough}}\frac{\log_2(ga)}a
 = L G(L-y)-\int_0^{L-y}G(x)\,dx
 \le f(y)=\lambda (L^2-y^2)/2+20L .
\]
Sum \(f(y)^2/g\) over rough g. Since f decreases,
partial summation against G bounds this by
\(20 f(0)^2+\lambda\int_0^L f(y)^2\,dy\). More generally
for slope \(\lambda\) and additive error \(\lambda b\)
the result is \(\lambda^3 J(b)\), where
\[
 J(b)=b(L^2/2+bL)^2+2L^5/15+2bL^4/3+b^2L^3 .
\]
Increasing the slope to \(\lambda_+\) with fixed error
20 gives the untrimmed bound used below.

For a traffic limit T in bits, if \(a=n(A_--\delta)>T\),
Cantelli gives \(\Pr(Z\le T)\le V/(V+(a-T)^2)\).
There is no independent-slot assumption in this calculation.

## Suppressing the large common divisors

Keep only d with at most 11 prime factors counted with
multiplicity in \(Y<p\le z\). Use the least prime z
such that \(C=\prod_{Y<p\le z}(1-1/p)^{-1}\ge11500\).
Here \(R=\lfloor L/100\rfloor\ge550480\) on all four
long-start rows. At cutoff \(2^R\) the product is at
least \(G(R)\ge\lambda_-R>11500\), so \(z\le2^R\).
One more prime gives \(C<11501\). We need no explicit
prime list at this scale.

Call the factors from this window smooth, and let
\(G_z\) be the harmonic sum for integers with all primes
above z. Put \(\lambda_z=\lambda/C\). We claim
\[
 0\le E_z(x)=G_z(x)-\lambda_z x
 \le \lambda_z b,\qquad b=4.004R+40/\lambda_- \quad(x\ge0).
\]
The lower bound follows as before. Sample a smooth integer
s with probability \(1/(Cs)\), and let \(T_s=\log_2s\).
Then
\[
 \mathbb E T_s=\sum_{Y<p\le z}\frac{\log_2p}{p-1}
       \le(1+1/Y)(R+2)<1.001R .
\]
For \(m=2^R\), bound \(\log_2(m!)\) above by mR and below
by \(\sum_{p\le m}(m/p-1)\log_2p\).
The product of primes in \((2^{i-1},2^i]\) divides the
central binomial coefficient at \(2^i\). Summing its bit
bound over i gives \(\sum_{p\le m}\log_2 p<2m\).

Extend \(E_z\) by zero on negative arguments. The exact
convolution \(\mathbb E G_z(x-T_s)=G(x)/C\) yields
\(\mathbb E E_z(x-T_s)\le20/C+\lambda_z\mathbb E T_s\).
At \(x=u+2.002R\) with probability at least one half,
\(u\le x-T_s\le u+2.002R\). There \(E_z(x-T_s)\)
is at least the positive part of \(E_z(u)-2.002R\lambda_z\)
by monotonicity of \(G_z\). This proves the claim.

Let \(h_j=\sum_{\Omega(s)=j}1/s\) on the smooth part
and \(H_j=\sum_{i=0}^j h_i\). Put \(m_1=\sum_{Y<p\le z}1/p\).
Then \(\log C-1/Y\le m_1\le\log C\), using
\(\sum_{n>Y}1/(n(n-1))=1/Y\). For \(1\le j\le11\),
\[
 m_1h_{j-1}\le j h_j\le(m_1+(j-1)/Y)h_{j-1}.
\]
Indeed appending p to a product s of length \(j-1\)
and weighting by \(1+v_p(s)\) counts each resulting
length-j product j times. Thus \(9.35^j/j!\le h_j
\le9.351^j/j!\), with \(h_0=1\). Positive Taylor terms
and a geometric remainder certify the endpoints.

For each discarded s, the residual factor of d has
all primes above z. By the inner-sum bound at \(y=\log_2s\),
its weighted contribution before division by s is at
most \(\lambda_z(L^2/2+bL)\). Reduce \(A_-\) by
\[
 (1-H_{11}/C)\lambda_+(L^2/2+bL).
\]
In the second moment, g having j smooth factors leaves
at most \(11-j\) on **each** of a and b. Strip all three
smooth parts. Dropping their logarithms in the argument
of the decreasing inner bound only increases it. For
the remaining factors above z apply the same integral
bound, now with error \(\lambda_z b\). Hence
\[
 M_2\le\lambda_+^3 J(b)
            \sum_{j=0}^{11}h_jH_{11-j}^2/C^3 .
\]
The two scalar multipliers are at most .232352 and
.008384 respectively. This cutoff is used to prove a
lower bound on a full list. Discarding these terms in
a prime decision would require a separate identity.

## Adaptive stop and the annual comparison

The [25-answer policy](gfn_theta_line_linear.py) has 26
groups including the implicit final singleton. Its first
two fixed groups each contain 874,285 slots. An exact
reader that fully lists the hits of a requested group
can win in the first group only if it contains a prime.
Every other win requires both lists. If the first group
has fraction x of total prime mean, the [earlier model](gfn_theta_line_lift.md#supply-and-calibrated-comparison)
requires \(x^2+(1-x)^2/25\le.15\) by Cauchy–Schwarz.
Total mean at most 1.2 therefore bounds the first-group
win probability by \(1.2(1+\sqrt{72.5})/26<.439140\).
With all marginal rates capped at the nominal 26-bit
rate instead, the bound is .121319. The latter is an
additional assumption. Add the two-group fit probability
to each ceiling by union bound, with arbitrary dependence
between cost and marks. The groups and order must be fixed
independently of w. The same argument holds after freezing
an independent random permutation satisfying the model.

Use the [T4 peak rate](https://www.nvidia.com/en-us/data-center/tesla-t4/)
of 320 billion bytes/s as a scenario, allowing free
arithmetic and reads. For the adaptive columns assume
one 365.25-day year less 75 days and two charges of
\((2\cdot332192835-112000000)\cdot2\cdot.0066899224\)
seconds for the proof and independent replay. Round the
reader's budget **up** to 10,295,930.932 seconds. A
faster verifier or different reserve would change this
budget. The full-panel columns give the lists a full
year with no deductions. The supply bounds in bits
come from the one-band and dyadic constructions above.
Each line is a separate design with 5,420,000 eligible
size slots per uniformly sampled start, zero prior
exclusions assumed.

| Shift or bands | Start bits lower | L | Full-year overflow, raw lower | Full-year overflow, trimmed lower | Two groups fit, upper | Adaptive win, upper | With equal rates, upper |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 43M | 123,096,322 | 61,548,097 | .75161 | .99014 | .03058 | .46972 | .15190 |
| 49M | 111,084,374 | 55,542,123 | .71659 | .98549 | .04511 | .48425 | .16642 |
| 52M | 114,096,244 | 57,048,058 | .72794 | .98716 | .03987 | .47901 | .16119 |
| 56M | 110,096,322 | 55,048,097 | .71236 | .98481 | .04721 | .48635 | .16853 |
| 1,562 bands | 668,422 | 334,147 | 0 | — | — | — | — |

For the first two designs the untrimmed expected written
volume is at least 27.58 and 22.46 decimal exabytes.
The short-supply control certifies only .8086 decimal
petabytes in expectation at its smaller D. A zero lower
bound is inconclusive there. The original conditional
.504189345533 / .500894710352 scores require affordable
answers. The ceilings above concern a particular attempt
to deliver those answers in time, under the stated
reserves. Neither scalar parity, compact coding, early
cancellation, start selection by extra information, nor
a different adaptive strategy is covered. Credit 0%
and 1.0000× against the [current campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations).

## Reproduction

The [checker](gfn_theta_line_hit_volume.py) uses rational
bounds at physical sizes. For each small wheel it tested
257 consecutive starts and all allowed coefficients
through the wheel. Literal division matched the single
residue classes. Each ordered pair of classes had the
predicted compatibility and floor or ceiling count.
The actual gcd failures matched the lifted exclusions.
All four out-of-range controls shared a prime between
two different slots. The harmonic decomposition, smooth
multiplicities and common-divisor bounds also passed.

| Wheel | Classes | Ordered joint checks | Coprime hits | Lost to gcd |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 134 | 17,956 | 512 | 36 |
| 7 | 174 | 30,276 | 633 | 24 |
| 11 | 208 | 43,264 | 737 | 17 |
| 13 | 365 | 133,225 | 897 | 19 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_hit_volume.py
~~~

Independent hand review and separate numerical arithmetic
agreed on the moment argument, the 11,500 threshold and
all four adaptive ceilings. The first complete run took
.08 CPU / .10 elapsed M4 seconds, peak 20,447,232 bytes.
No GPU, cloud, trained ranker or target primality tests.
A smaller exact output to check next is the primitive
two-square representation of an actual slot.
