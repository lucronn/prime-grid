# Forecasting from the first two screening bands

On one fresh [two-attempt draw](prime_norm_window_sampler_meter.md)
with 768 segments of 16,384 positions, the chance of choosing a
prime in two tries from the observations below is **under .02243**
with 100,000 visible intercept bits. With a million visible bits
the ceiling is .05544, and with two million it is .4451.
The bound is unconditional. It grants free inference and verification,
independent training and arbitrary joint use of all 12,582,912 slots.
It applies to ranking before acquiring later screening results.

Use the [short cubic process](prime_norm_window_sampler_thin.md)
with \(S=768,\ w=16384,\ N=Sw,\ K=2^{219000000}\). Let
\(W=2^{20}, P=2^{24}, Z=2^{32}\). The predictor receives

* all three initial nonconstant coefficients, all movement words,
  every wrap decision and fixed leading and trailing windows of
  the initial intercept totaling at most \(b\) bits,
* all residues of that intercept at primes in \((W,P]\), and
* the first subsequent strike through \(Z\) on each still-live
  address, or its survival flag.

This includes occupancy masks at both metered cutoffs \(2^{25}\)
and \(2^{32}\). For the actual four-bit stop decisions also charge
the first-wrap bound \(1.328\cdot10^{-10}\). Counts of repeated
strikes above \(P\), arbitrary interior features of the intercept,
and additional information from an unsuccessful proof are outside
the observation law. For adaptive guesses receiving only binary
primality replies, use their list on the all-failure path.

## Cost of a stopped record

As in the [first-strike argument](prime_norm_window_sampler_transcript.md),
freeze the visible coefficients, translations and predictor coins.
The wraps split the intercept range into at most \(S\) intervals.
Including \(b\) window bits yields at most \(S2^b\) progression
cells of power-of-two step. On each, every label is \(A_i+ma\)
in the initial intercept \(a\). Address subscripts below include
the segment. An **index** is the within-segment coordinate alone.

For primes above \(P\) in increasing order, let \(\nu_p\) be
the number of distinct residue classes that hit current live
addresses. Write \(r_p=\nu_p/p,\ t_p=\log_2p\) and \(Y_p\)
for any such hit. A hit fixes one residue and retires all
simultaneously struck addresses. In the reference experiment the
intercept residues are drawn independently, making \(Y_p\) a
Bernoulli variable of conditional mean \(r_p\). Use the running cost
\[
 C=B_0+\sum_{p>P} t_p\{Y_p+2r_p(1-Y_p)\},\qquad
 B_0=22686216 .
\]
Here \(B_0\) bounds the log product of the early primes by
concavity as detailed below. Stop at the first cost over \(C_*\)
or after \(Z\). Overshoot is at most 48 bits since \(r_p<3/4\).

Every stopped path has reference weight
\(D^{-1}\prod_{\rm miss}(1-r_p)\), where \(D\) is the product
of the early primes and the later hit primes. Put
\(E=\sum_{\rm miss}r_p t_p,\ L=\lceil E+e\rceil\).
The missed-residue upper square in the first-strike argument works
unchanged on any prefix. Its retained fraction is the probability
that a sum of independent weights \(t_p\) taken with probabilities
\(r_p\) is at most \(L\). Its variance is at most \(32E\).
Since \(\sum_{P<p\le Z}1/p<.29\) and \(\nu_p\le N\), put
\[
 M=32(.29)N,\qquad
 \alpha=\frac{e^2}{e^2+32M}.
\]
Cantelli gives retained fraction at least \(\alpha\).

For clarity, on a progression of length at most \(J/D+1\)
inside an original cell of size \(J\), the normalized upper square
has squared coefficient cost at most
\(\prod_{\rm miss}(1-r_p)/\alpha\). The frequency denominators
are at most \(2^L\). On a completed path one may multiply the
underlying sum by the normalized prime upper sum for a selected
address, using only primes above \(Z\) and denominator limit
\(2^R\). Its additional squared cost is at most
\(1/(V_{32}R\ln2)\), by the [harmonic lower bound](prime_norm_window_sampler.md),
with \(V_{32}>.02528726\). The supports are disjoint, so the
costs multiply and the new frequency separation is at least
\(2^{-2(L+R)}\).

In either application the absolute completion cost in the
progression length is at most \(1+2^{2(L+R)}(1+2(L+R)\ln2)\).
Since
\[
 \log_2 D+2(L+R)+b
 \le C_*+48+2(e+1)+2R+b<219000000-1000 ,
\]
summing over cells and paths gives the following comparisons.
For a path event bounded by \(\eta\) under the reference law in
each cell, its actual probability is at most
\((1+2^{-450})\eta/\alpha\). For one address selected from the
completed low-cost paths, the chance that it is prime on those
paths is at most
\(c=(1+2^{-450})/(\alpha V_{32}R\ln2)\).
Both statements use the unit total reference weights, thereby
avoiding any assumption that actual residues are independent.

## Cost fluctuations and simultaneous hits

The reference compensator per prime is \(t_p g(r_p)\) with
\(g(r)=3r-2r^2\). The centered increment equals
\(t_p(1-2r_p)(Y_p-r_p)\). It is bounded above by 32 and its
conditional variance is at most \(t_p^2 r_p\). Total conditional
variance is at most \(32M\). For \(s=d/(32M)\),
the reference probability of ever exceeding the compensator by
\(d\) is at most
\[
 \eta=\exp\{M(e^{32s}-1-32s)/32-sd\}.
\]
Indeed the conditional exponential bound follows by bounding
\((e^{sx}-1-sx)/x^2\) at \(x=32\) and stopping the resulting
nonnegative supermartingale. Transfer at the first budget crossing
costs \((1+2^{-450})\eta/\alpha\). It remains to control the compensator
on the **actual** full draw.

Use the tangent at \(v_p=5N/(8p)\) and put
\(c_p=t_p(3-4v_p)>0\). Then \(t_p g(r_p)\le c_pr_p+2t_pv_p^2\).
For \(r=1,2,3\) let \(H_{r,p}\) count unordered \(r\)-sets
of live addresses having distinct indices and agreeing modulo \(p\)
in label value. This agreement is precisely equality of hit roots.
For \(r=2,3\) omit sets involving any segment whose cubic is
constant modulo \(p\). The chance of any such segment on the
whole draw is at most \(S\sum_{p>P}(1/p+1/K)^3<2^{-39}\),
where the sum ends at \(Z\). Write
\[
 Q_r=\sum_{P<p\le Z}(c_p/p) H_{r,p}.
\]
Let \(U\) count triples with exactly two distinct indices using
the same weights and root condition but ignoring survival.
Outside the constant-cubic exception the full compensator plus
\(B_0\) is bounded above by
\[
 B_0+2\sum_p t_pv_p^2+Q_1-Q_2+Q_3+U .                 \tag{1}
\]
Within a nonempty root class of size \(n\), subtract pairs
of different indices and add triples having at least two indices.
If all indices agree the bound is immediate. Otherwise for
\(n\ge3\) there are at least \(\binom{n-1}{2}\) mixed triples
(the minimum occurs at multiplicities \(n-1,1\)).
This pays for subtracting even all \(\binom n2\) pairs.

## Moments on the actual cubic

Write \(A_p=\prod_{W<q<p}(1-1/q)>.624\) and
\[
 B_r=\sum_p(c_p/p)\binom wr S^r A_p^r/p^{r-1}.
\]
At any single prime up to four different indices have independent
uniform values under complete residues, by the Vandermonde
determinant. The following estimates pass to the finite draw with
an additive error below \(2^{-100}\) in each aggregate.

These moments average over **all four initial coefficients** before
the predictor learns three of them. For this comparison freeze
only the translations and cut all four coefficient ranges at
their wraps. For a product \(d\) of at most
202 primes through \(Z\), replacing the four residues in each box
by independent uniforms costs at most \(4Sd/K\) after averaging
over boxes. Each coordinate costs at most \(d\) divided by the
length of its interval. Use Bonferroni through orders 199 and 200
on the earlier-prime survival conditions: at most six specified
addresses per prime give total reciprocal mass below six by the
[early product estimate](prime_norm_window_sampler_occupancy.md).
The complete-period bracket width is at most \(6^{200}/200!\).
There are at most \(2^{6401}\) terms including both parities of
truncation, with at most two further prescribed collision primes.
Even summing over \(N^6Z^2\) ordered choices and weights bounded
by \(96^2\) leaves the stated margin.

Thus \(\mathbb E Q_1=B_1\) within that error. At a fixed segment
the nested survival indicators have total weighted range at most
\(3\cdot32\cdot .29\) per address. Different indices have
negligible covariance by the same two-address calculation.
The [walk norm](prime_norm_window_sampler_thin.md)
\(\lambda<3.014\cdot10^{-9}\) therefore gives
\[
 \mathrm{SD}(Q_1)\le (3\cdot32\cdot.29/2)
 \sqrt{N(1+\lambda)/(1-\lambda)}+2^{-100}.
\]
For \(r=2,3\), ignoring flat segments removes at most \(r/p^3\)
from each complete-residue probability. Consequently
\[
 (1-\beta_r)B_r\le\mathbb E Q_r\le B_r,\qquad
 \beta_r=r/(P\cdot.624^r).
\]

For the second moment at **different** collision primes the
collision constraints cost \(1/(pq)^{r-1}\). Drop survival
conditions at the smaller collision prime itself, costing a ratio
at most \((1-1/P)^{-3}\). At any earlier prime \(l\) keep one
survival condition per distinct index, at most six. For \(k\)
such indices the probability of all misses is at most
\(1-k/l+\binom k2/l^2\le(1-1/l)^k(1+22/l^3)\).
The cumulative ratio including the dropped prime is at most
\(\exp(11/W^2)/(1-1/P)^3<1+4/P\). Dropping a duplicate index
costs a ratio at most \(1/.624\) per overlap. Two uniform
\(r\)-subsets of the \(w\) indices have overlap \(J\) satisfying
\(\mathbb E z^J\le(1+(z-1)r/w)^r\) for \(z\ge1\), by expanding
the product and bounding inclusion of each specified subset.
The off-diagonal second moment is therefore bounded by
\[
           (1+4/P)(1+(.624^{-1}-1)r/w)^r B_r^2 .
\]

For the **same** prime ignore survival and let \(m_x\) count
occurrences of label residue \(x\) outside flat segments.
Cauchy gives
\[
 H_{r,p}^2\le(N/r)\sum_{x\bmod p}\binom{m_x}r\binom{m_x}{r-1}.
\]
Each segment contributes \(0\le Y_s\le3\) to \(m_x\), with
mean at most \(w(1/p+1/K)=u\). For any \(k\) distinct segments
in order, \(\mathbb E\prod Y_s\le u(u+3\lambda)^{k-1}\).
Split each multiplication operator into two square roots around
the intervening walk step. For the constant projection the
sandwiched norm is at most \(u\), and for the centered operator
it is at most \(3\lambda\). The two outer norms are at most
\(\sqrt u\). Since \(S(u+3\lambda)<1.003N/p\) and
\((1+z)^{Y_s}\le1+Y_s(z+z^2+z^3/3)\) coefficientwise,
\[
 \mathbb E\binom{m_x}k\le
 [z^k]\exp\{(1.003N/p)(z+z^2+z^3/3)\}=:b_k.
\]
The products in Cauchy's bound thus cost at most \(2b_2+3b_3\)
or \(3b_3+12b_4+10b_5\), respectively.

For \(U\), two addresses at the same index and segment separation
\(j\) agree modulo \(p\) with probability at most
\(1/p+1/K+\lambda^j\). Sum the walk covariance bound over
the residue indicators using Cauchy. Freeze the translations
and wrap boxes. This agreement is then determined by the box.
The third address, at a different index, requires one extra
independent congruence modulo \(p\), at cost \(1/p\) plus the
averaged box error. Summing over the repeated pair and the third
address yields
\[
 \mathbb E U\le
 \frac{3(1+2Z\lambda/((S-1)(1-\lambda))+2^{-100})}{w\cdot.624^3}
 \sum_p (c_p/p)N^3 A_p^3/(6p^2)<620 .
\]

## Enclosures and checks

The [replay](prime_norm_window_sampler_forecast.py) computes
exact prime power sums of orders zero through three on the
intervals \(Z/(k+1)<p\le Z/k,\ 1\le k\le4095\). It uses the
ordinary quotient count recurrence, subtracting the \(j\)-th
power sum of newly excluded multiples by scaling by \(p^j\).
For \(k\ge256\), upper bound the sum of binary logarithms by
the number of primes times the binary logarithm of their mean.
This gives \(B_0\) after rounding upward.
For \(k\le255\), with \(h=2k+1,\ a=2k(k+1)/Z,\ T(x)=8x^4-8x^2+1\),
\(|T(h-ap)|\le1\) on the interval. Sum
\((T(h)-T(h-ap))/p\) by the four power sums and divide by
\(T(h)\pm1\) to enclose reciprocal mass. For powers two and
three of the reciprocal, bound their mean below by the power
of the mean and above by the endpoint chord evaluated at the
mean. This tightens the pair and tangent terms. Bound remaining
factors at interval endpoints. The Rosser–Schoenfeld bounds on
\(t_p A_p\) use
\(e^{-\gamma}/(V\ln2)\) divided by \(1\pm1/(2\ln^2(Z/(k+1)))\)
as in the early product estimate. The strict endpoint follows
by a left limit.

The mean of (1) before \(U\) is below 216,362,690. The
separate standard deviations sum to less than 231,000.
Markov charges \(U>u\). Apply Cantelli to the other terms at
\(C_*-d-u\). The compensator is nondecreasing, so any budget
crossing outside those two events requires an excess above its
compensator of at least \(d\) at the stopped prefix. Include
flat segments, the stopped path transfer, the finite movement
coupling and the counter wrap charge once. The resulting
bound is the fixed loss plus \(c\) per proposal.

Use \(C_*=219000000-b-2(e+R)-2000\). The first five columns are
in thousands of bits. The first three rows target two proposals.
The last two give a stronger lower bound on the number of
potential proposals required for half odds.

| \(b\) | \(R\) | \(e\) | \(d\) | \(u\) | Fixed loss below | \(c\) below | Two proposals below | Necessary proposals |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 70 | 70 | 260 | 200 | .019555320 | .001436556 | .022428432 | 335 |
| 1,000 | 40 | 60 | 240 | 100 | .049616914 | .002906742 | .055430397 | 155 |
| 2,000 | 20 | 40 | 200 | 20 | .425976637 | .009514571 | .445005778 | 8 |
| 100 | 650 | 160 | 200 | 50 | .125236642 | .000100585 | .125437810 | 3,726 |
| 1,000 | 310 | 120 | 200 | 50 | .180192055 | .000231796 | .180655646 | 1,380 |

The last two columns use the unrounded interval bounds. At
100,000 window bits even ten additional arbitrary binary answers
and two proposals give at most \(2\cdot2^{10}\) potential
proposals per record, below the 3,726 requirement.

The checks include 511 mixed-index groups and 8,008 stopped-path
trials, with 5,631 cost crossings. Each stopped-path weight was
verified by complete enumeration. A low-priority run used 2.20 CPU
seconds, 2.39 elapsed and 117,735,424 bytes peak RSS.
