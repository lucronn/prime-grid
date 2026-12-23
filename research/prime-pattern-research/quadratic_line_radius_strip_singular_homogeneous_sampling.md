# Sampling binary norm points on the actual weighted rows

## Protocol · 2026-12-19

Use the [one-word progression](quadratic_line_radius_strip_singular_one_word.md)
and a sensitivity case with two independent starts at
one shared random stride and 4,973,600 slots per arm.
Allow the sampler the complete start, stride and any
ordering of the positive binary norm points. Compare
omission of individual points with omitting entire slots,
which preserves the exact cancellation of every composite
with even count. Require a certified half chance after
charging every false mark and any lost detections.

* Bound the mean number of representations and a second
  moment on these actual progressions, without assuming
  that the angles at different primes or slots are
  independent. Test point omissions at \(8.2\cdot10^{-15}\)
  and \(1.1\cdot10^{-14}\) on one row. Compare the
  second design at \(9\cdot10^{-9}\) and \(3\cdot10^{-5}\).
  For lower bounds on new false marks specify which
  randomization of the sampler is required. A debit
  larger than the available margin rejects that
  certificate, leaving actual decoder success open.
* Test whole-slot losses of 0.033% and 0.034% in one
  row, and 42.6% and 42.8% with two starts. Check exact
  fixed-size subsets near the threshold. Keep all labels
  on the same wheel and charge both acquisitions.
* Check central divisor ranks on all exponent partitions
  of weights through 16. On the exact toy rows of the
  one-word experiment use \(a=7,8\), then fresh 9,10.
  Compare exact integer norm counts with the split-prime
  formula and all slot subsets with the singleton and
  pair recall formulas. Compare omission of a point with
  deletion of its entire slot. Check the CRT count on
  small prime powers. Reject any failed identity. Use
  one low-priority process and miniature inputs.

## Detection and complete slots

Use the [one-word notation](quadratic_line_radius_strip_singular_one_word.md)
\(L=332192807,\ U=L+24,\ Y=2^{25},\ m=3DP,\ V=\varphi(m)/m\),
\(J=2^{171000000},\ B=2^{166097000},\ n=7460379\).
Write \(r_i\) for the number of positive integer pairs
\(4y^2+3u^2=N_i\). All are odd at these labels. A prime
has one point. A composite with two points gives zero
in the complete word and a false mark if just one is kept.
Call a new mark at a positive **even** count a phantom.

The finite bounds below assume Dirichlet GRH as in the
one-word study. They use no distributional assumption
about angles. The sampler may process the complete random
start and stride. When a deletion probability is specified
per point, it is conditional on that entire input.
For example, points can be assigned to angular bins using
the input and then a random mask can be applied. Assigning
different probabilities according to a predictor requires
its own bound on retention of genuine prime points.

With equal omission probability \(\delta\), a true
singleton is seen with probability \(1-\delta\). For a
true pair it suffices to see one. The probability is at
least \(1-\delta\) even with arbitrary dependence, and
is \(1-\delta^2\) for independent choices on the two
points. To see both in that case costs a factor
\((1-\delta)^2\). For \(d\) uniformly removed whole
slots out of \(s\), the chance to miss both is
\(d(d-1)/(s(s-1))\). These are detection probabilities
before any additional composite marks or decoding errors.

For a retained prefix of \(s\) whole slots, optionally
keep each of these independently with probability \(q\).
Define rounded bounds
\[
 \ell=.999983458842/n,\qquad v=1.000016474535/n,\qquad
 e_0=4.775\cdot10^{-9}.
\]
The original integral rates \(x_i\) lie in \([\ell,v]\).
Apply the first two prime moments to the retained
indicators, with rates \(qx_i\). The probability of one
or two retained primes before the small endpoint errors is
bounded below by
\[
 F(s,q)=\tfrac12+\frac{(sq\ell)^2}{2s}
       -\tfrac12\max(|1-sq\ell|,|1-sqv|)^2 .
\]
Allow \(e_0\) per arm for the original composite marks
and endpoint errors. For a fixed-size retained prefix use
\(q=1\), which also permits any predetermined subset of
that size. A prefix remains a single geometric coefficient
after moving its upper endpoint.

For two independent starts at the **same random stride**,
let \(p_b\) be the conditional probability of one or two
retained primes in an arm given stride draw \(b\).
The conditional marginal estimate gives
\(p_b\le sqv+2^{-90}\). Independent starts and sampling
coins give \(2p_b-p_b^2\) for the conditional union if
both proposals can be tried. A cheaper rule stops at
the first nonzero answer. Let \(z_b\) be the probability
of no retained primes in one arm. Credit only
\(p_b+z_b p_b\), which counts every first-arm case with
three or more primes as a loss even if its word is zero.
Since \(z_b\ge1-sqv-2^{-90}\), this smaller success
event gives the same conservative bound. Average over
\(b\) before using the prime-pair estimate.
The resulting conservative floors are
\[
       F(s,q)-e_0,\qquad
       (2-sqv-2^{-90})F(s,q)-2e_0 .
\]
The second formula prices the possibility of needing
**two** answers. In the
equal-rate limit, the second expression before debits is
\((2-t)(t-t^2/2)\) for mean \(t\) per arm. The lower
crossing of one half is \(t=(3-\sqrt5)/2\).

| Design | Whole slots per arm | Additional omitted probability | Conservative floor |
| --- | ---: | ---: | ---: |
| One | 7,460,379 | 0 | .5000000621067 |
| One | 7,460,379 | .00033 | .5000000021557 |
| One | 7,460,379 | .00034 | .4999999986391 |
| One | 7,457,871 | 0 | .5000000000182 |
| Two | 4,973,600 | 0 | .5925828601425 |
| Two | 4,973,600 | .426 | .5004759262866 |
| Two | 4,973,600 | .428 | .4995547611987 |
| Two | 2,849,701 | 0 | .5000000852746 |

The fixed prefix can drop 2,508 slots for one start or
2,123,899 per arm for two. At one fewer retained slot
the respective bounds are .4999999999709 and
.4999999926603. These are crossings of this particular
certificate.

## Mean mass in the actual angular problem

For any slot and fixed stride, count all the points over
the possible starts. The local count of residue pairs
modulo \(m\) is exactly
\[
      4mC,\qquad C=\prod_{5\le p\le Y}
                       (1-\chi_{-3}(p)/p),
\]
where the product runs over primes and \(\chi_{-3}\)
is the character modulo three. At a power of two at
least eight, each odd \(y\) admits four roots for
\(u\), giving twice the modulus. At a power of three,
each \(u\) admits two roots for \(y\). At \(p\ge5\)
the binary form on any nonzero target gives
\(p-\chi_{-3}(p)\) pairs and lifts smoothly with
factor \(p\) per level. The formula therefore also
holds with \(m\) replaced by \(m(j-i)\) at a later
slot \(j>i\), with the same \(C\), since every prime
dividing the gap is already on the wheel.

In a class modulo \(m'\) the number of positive points
inside the ellipse through \(T\) differs from
\(\pi T/(4\sqrt{12}\,{m'}^2)\) by at most
\(4(1+\sqrt T/m')\). Sum the decreasing vertical
section lengths over the horizontal progression.
Rounding each vertical count costs at most one per
column, and monotonicity bounds the integral error by
one maximal column. Subtract the two ellipses enclosing
an interval of \(W\) consecutive labels in the class.
After summing all residue pairs and dividing by \(W\),
the mean is
\[
       \lambda=\pi C/\sqrt{12}
       \quad\text{within }32 C(m'+2^{\lceil U/2\rceil})/W .
\]
This also works on a fixed angular subinterval in the
scaled ellipse, up to a constant in the boundary error,
by subdivision into monotone pieces.

For explicit constants use the [cyclotomic estimate](quadratic_line_radius_strip_grh.md)
at modulus three. For \(t\ge Y\) its bracket is at most
\(.1\log t\), by substitution at \(Y\) after dividing by
\(\log t\). Partial summation gives, for \(a=1,2\) and
any \(Z>Y\),
\[
 \left|\sum_{\substack{Y<p\le Z\\ p=a\bmod3}}\frac1p
        -\tfrac12\log\frac{\log Z}{\log Y}\right|
 \le\frac{4\log Y+4}{10\sqrt Y}<.00132 . \tag{1}
\]
The character Euler product converges at one by this
same partial summation on tails. Its value is
\(L(1,\chi_{-3})=\int_0^1 dx/(1+x+x^2)=\pi/(3\sqrt3)\).
The omitted factor at two in the inverse product is
\(3/2\), so the limiting value of \(\lambda\) is one.
The absolute log tail is below
\(2(.00132)+1/(Y-1)<.003\).

Consequently the finite means satisfy
\[
      .996<\mathbb E r_i<1.004,\qquad
               \mathbb E r_i r_j<1.02\quad(i\ne j). \tag{2}
\]
For the latter enlarge \(h=u+ib\) to \(0\le h<J+iB\)
as in the one-word pair calculation. At fixed \(h\)
the first count is fixed and the second has the same
mean estimate with \(m'=m(j-i),\ W=B\). The error
is below \(2^{-570}\), since
\(\lceil U/2\rceil=166096416,\ m'<2^{159305131}\).
Average the first count over \(h\) with \(W=J+iB\),
then charge the expansion factor \(1+iB/J<1+2^{-300}\).

For any omission rule whose conditional probability of
dropping each point is at most \(\delta\), subtracting
\(1.004s\delta\) per arm covers even one changed bit.
It allows arbitrary dependence among the deleted points.
At \(8.2\cdot10^{-15}\) the full one-row floor is still
**.5000000006868**. At \(9\cdot10^{-9}\) the two full
arms still give **.5026999609425**. The difference
between these very small loss allowances and whole-slot
losses comes from the even counts.

## A second moment for one slot

The following bound quantifies how often the omitted
points could hide together in unusually large fibers.
For \(N=N_i\) let \(T\) be the divisor count of its
split part, the product of all \(p^e\Vert N\) with
\(p=1\bmod3\). The [binary norm count](quadratic_line_radius_strip_primitive_orbits.md)
gives \(r_i=T/2\) when all inert valuations are even,
and zero otherwise. Here \(N=7\bmod24\) is nonsquare,
and any positive representation by \(x^2+3u^2\)
forces \(x=2\bmod4\) and odd \(u\) by reduction modulo
eight.

Let \(k=\sum e\) over the split part. The coefficients
of \(\prod_e(1+z+\cdots+z^e)\) are symmetric unimodal
by convolution, with central maximum \(A_*\). Equivalently,
each symmetric unimodal sequence is a nonnegative sum
of centered interval indicators, whose pairwise
convolutions have that property. For the rank of a
uniform divisor, add independent uniform jitter in
\([-1/2,1/2]\). Its density is at most \(A_*/T\) and
its variance is \((1+\sum e(e+2))/12\). Among densities
bounded by \(c\), filling an interval of length \(1/c\)
centered at the mean minimizes the second central moment.
Thus
\[
 T/A_*\le\sqrt{1+\sum e(e+2)},\qquad
        T^2\le 2^k A_*\sqrt{1+3k}.
\]
For the second inequality multiply by
\(T/2^k=\prod_e(e+1)/2^e\le1\), using
\((e+1)^2(e+2)\le3\cdot4^e\) in each squared summand.

Pair complementary divisors in the central rank for even
\(k\), or in the two central ranks for odd \(k\).
The smaller divisor is at most \(\sqrt N\). In the even
case at least \(A_*/2\) such divisors have weight
\(4^{\Omega(d)}=2^k\), and in the odd case at least
\(A_*\) have weight at least \(2^{k-1}\).
Here \(\Omega\) counts prime factors with multiplicity.
It follows that whenever \(r_i>0\),
\[
      r_i^2\le \tfrac12
       \sum_{\substack{d\mid N,\ d\le\sqrt N\\
                        p\mid d\Rightarrow p=1\bmod3}}
              4^{\Omega(d)}\sqrt{4+6\Omega(d)} . \tag{3}
\]

Set \(T_0=2^{166096416},\ Z=2^{131072}\).
For each such \(d\le T_0\) require in addition that
inert primes in \((Y,Z]\) either miss \(N\) or have
square dividing \(N\). Bound this by absence of every
one of these primes, plus a union over all their squares.
All those moduli and \(d\) are coprime to the wheel.
An upper inclusion-exclusion truncation at 32 primes
gives the following bound on the probability of
\(d\mid N,\ r_i>0\),
\[
 \frac1d\left(e^{-4.27}
       +\frac{4.3^{33}}{33!}+\frac1{Y-1}\right)
              +\frac{34Z^{32}}{J}
       <\frac{.014}{d}+\frac{34Z^{32}}J .
\]
Indeed (1) puts the inert reciprocal sum between
4.27 and 4.3, and the first neglected elementary
symmetric sum bounds the truncation error in the
product. For actual divisibility each simultaneous
class costs at most \(1/J\) rounding error.

The sum of \(4^{\Omega(d)}/d\) extended to arbitrary
products on split primes in \((Y,T_0]\) is below
\(4.5\cdot10^{13}\). Its logarithm is at most
\(2\log(166096416/25)+.006\), by (1) and the higher
terms in \(-\log(1-4/p)\). Under those normalized
weights the mean rank is \(\sum4/(p-4)<32\).
Jensen's inequality bounds the extra factor in (3)
by seven in the mean. The rounding errors contribute
less than one, multiplying the weighted bound by
\(34T_0 Z^{32}/J\). In particular
\[
                  \mathbb E r_i^2<4.5\cdot10^{12}. \tag{4}
\]

## New false marks on a single row

Index the points of the realized row by \(a\). Let
\(D_a\) indicate omission, \(Z_*=\sum D_a\), and
suppose each has conditional omission probability
\(\delta\). To track dependence within actual sectors,
put
\[
 D_*=\mathbb E\sum_{a\ne b}
      \left[\Pr(D_a=D_b=1\mid\text{input})-\delta^2\right]_+ .
\]
No independence of the observed angles enters here.
If exactly one point is lost, either a prime lost its
unique point, the label was already an odd composite
mark, or a phantom has appeared. Using
\([Z_*=1]\ge Z_*-Z_*(Z_*-1)\) and (2)–(4) gives
\[
 \Pr(\text{at least one phantom})\ge
 \delta n(.996-v)-\delta^2n(4.5\cdot10^{12}+1.02n)
                          -e_0-D_* .
\]
The endpoint error in the prime term fits in \(e_0\).
At \(\delta=1.1\cdot10^{-14}\) this exceeds
**\(7.28987\cdot10^{-8}-D_*\)**. In particular, for
pairwise independent or negatively correlated point
omissions, the chance of a phantom alone exceeds the
entire diagonal surplus \(nv^2/2<6.71\cdot10^{-8}\)
of the one-row certificate. A shared deletion coin for
each angular bin can have \(D_*>0\). Its contribution
under independent bin choices is exactly
\(\delta(1-\delta)\mathbb E\sum_b n_b(n_b-1)\)
for realized bin sizes \(n_b\), counting points across
all slots that share a coin.

For fully independent sampler coins per point, each
positive even count \(r\) becomes a phantom with
probability
\[
               w(r)=\tfrac12(1-(1-2\delta)^r).
\]
Conditional independence across slots and monotonicity
for \(0\le\delta\le1/2\) extend the obstruction from
the tested rate to all higher rates through one half.
There is symmetry at \(1-\delta\) for these even counts.
For arbitrary dependence, the displayed \(D_*\) term
is essential. A whole-label coin always preserves the
even counts.

## A larger contamination test for two starts

Use a single arm of \(s=4973600\) positions and
independent omission coins per point. For
\(\delta=3\cdot10^{-5}\) a different lower bound avoids
the large diagonal estimate (4). Consider only labels
\[
       N_i=dq,\qquad d=p_1\cdots p_t,\qquad 1\le t\le12 ,
\]
with distinct split primes \(Y<p_1<\dots<p_t\le
2^{350000}\) and \(q\) prime. The cofactor \(q\) exceeds
the entire small range and is itself split from the
class of \(N_i\). These events are disjoint at a slot,
and the complete count \(2^t\) is even. Define
\[
      \Phi=\sum_d \frac{w(2^t)}d .
\]
The split reciprocal sum in (1) exceeds
\(\frac12\log(350000/25)-.00132>4.763\).
Choosing primes sequentially loses at most \(11/Y\)
at any step from distinctness. Counting just one deleted
point supplies \(w(2^t)\ge2^t\delta(1-2^t\delta)\).
Thus with \(a_*\) defined below,
\[
       \Phi\ge a_*=\sum_{t=1}^{12}
        \frac{4.76^t}{t!}\,2^t\delta(1-2^t\delta) .
\]

Let \(Z\) count phantom slots from this subfamily.
At fixed stride and \(d\), divide the endpoints of
the label interval by \(d\). The primes \(q\) use
the reduced residue of \(N_i d^{-1}\bmod m\) in an
interval of length \(mJ/d\). Apply the same explicit
prime-count bound as before. The errors summed over
all \(d\le 2^{4200000}\), even after multiplying by
the number of slots, are below \(2^{-100}\), since
\(4200000+\lceil U/2\rceil+30+23+100<171000000\).
The lower main term per slot is at least \(\ell\Phi\).
It follows that
\[
              \mathbb E Z\ge s\ell\Phi-2^{-100}
                          \ge s\ell a_*-2^{-80}>.220884 .
\]

For a pair \(i<j\) use the same enlarged \((h,b)\)
rectangle as for (2). On the first slot the enlarged
mean is at most \(1.014\ell\Phi\) plus the endpoint
error, because \(U v/((L-4200000)\ell)<1.014\).
On the second at fixed \(h\), division by \(d\)
leaves a reduced class modulo \(m(j-i)\), of totient
ratio \(V\), since all primes of \(j-i\) lie on
the wheel. The quotient interval length is
\(m(j-i)B/d\). The [interval Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
gives a contribution at most
\[
             \frac{2w(2^t)}{d V\log(B/d)}
                       \le 4.12\,\ell\,w(2^t)/d .
\]
This use of an upper sieve allows the shorter stride
range. The independent sampler coins at the two slots
permit multiplication of the conditional omission
probabilities for **each given input**. Charging also
the \(1+2^{-300}\) area expansion and endpoint errors
gives
\[
  \mathbb E Z(Z-1)\le4.21(\mathbb E Z)^2,\qquad
  \Pr(Z>0)\ge\frac{\mathbb E Z}{1+4.21\mathbb E Z}
                  > \boxed{.11445}.
\]
This already exceeds the two-start surplus of about
.09259. The bound extends to larger independent
omission rates through one half by the same monotonicity.

These comparisons reject subtracting the probability
of **any** false mark from the stated lower bounds.
Actual success could be higher if the true prime
probability exceeds its lower bound, a phantom occurs
on a row already lost, or a valid mark survives the
decoder and proof. A condition using angular structure
to preserve cancellation would need to control
co-omission within the actual fibers or certify those
decoder outcomes.

## Checks and end-to-end sensitivity

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_homogeneous_sampling.py
~~~

The [replay](quadratic_line_radius_strip_singular_homogeneous_sampling.py)
verified 914 exponent partitions, 109 local norm counts,
the numerical inequalities and all finite singleton
and pair subset counts. The toy rows have
\(D=2^a,\ m=15D\), first label
\(8m+D(2D^{-1}\bmod15)-1+mu\), \(0\le u<8\),
stride \((17+b)m,\ 0\le b<4\), and five positions.
The same wheel through five applies to every control.
Direct norm counts matched the independent character
sum, and trial division checked the prime labels.

| Heights | Labels | Points | Primes | Full composite marks | Positive even slots | Single deletions making a phantom | Subset masks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7, 8 | 320 | 347 | 101 | 0 | 107 | 246 | 1,504 |
| 9, 10 | 320 | 375 | 99 | 2 | 111 | 270 | 1,408 |

The three low-priority M4 runs including both
price calculations used .38 CPU seconds, .56 summed
wall seconds and 19,464,192 bytes peak RSS. The
miniatures test exact arithmetic. The production
inequalities come from the specified draw and
conditional prime bounds. No model fitting, target
powers, cloud or accelerator were used.

At the [provisional fused square price](quadratic_line_radius_strip_singular_one_word.md)
each full trace costs at most 553,654,713 squares at
6.6899224 ms each in the model. Allow 75 days for
sampling, wheel construction, setup, recovery and
contingencies, and 1 ms per retained position. For the
shortened one-row schedule a primary trace plus
independent replay leaves **17,640,727 seconds** for
all coefficient work, 2.36538 seconds per slot. Two
shortened rows with the first-nonzero rule need just
one primary and one replay, leaving **17,642,486
seconds total**, 3.09549 seconds per retained slot.
Trying both decoded proposals if a larger support
causes an erroneous decode would instead allow up to
two primary traces plus one replay and leave
**13,938,579 seconds total**, 2.44562 seconds per
slot, for the larger conditional union event. These
allowances must cover all selector generation, input
reading, discarded points and both answers where
applicable. The additional start takes 21,375,000
random bytes.

There is no measured gain in acquiring even the shorter
rows. A literal [grouped tally](quadratic_line_radius_strip_singular_root_tally.md)
still uses \(2^{110730943}\) low prefixes per retained
position. A decisive next test is a complete-start
partition that keeps all representations of a label
together at substantially less than whole-label cost.
The positive slot reductions depend on the independent
starts and the prime moment estimates. They offer no
guarantee for a learned, label-dependent ranking.
