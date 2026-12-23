# Matching the leading bits and many congruences with prime products

## Protocol · December 21, 2026

The [finite support construction](gfn_symbol_height.md)
finds two-prime alternatives to certain formal tests.
The [size model](gfn_size_conditioning.md#arithmetic-residue-constraints)
assumes uniform or nearly uniform residue marks. Test a
different mechanism for a signal that might emerge after
the screen. Use actual prime products in a narrow size
window and a congruence class. Ask if any such class can
have a much higher frequency of single primes in the
weighted comparison population.

* Use the [shift-four grid](gfn_shift_four.md),
  \(A=2^{24},\ b=\log_2(5\cdot2^{81})\). Require every
  prime q of the comparison product to be at least \(2^b\),
  one modulo A and compatible with the actual quadratic
  character of the base. Weight each occurrence by
  \(A/q\) and divide by each multiplicity factorial.
  Compare all exact classes of a modulus up to 166,000,000
  bits containing the sign modulus. Include the actual
  class of N, a full 256-bit leading prefix, and all
  guaranteed trailing zeros of \(N-1\).
* Assume GRH for Dirichlet characters. First check an
  absolute error \(2^{60-x/2}\) for reciprocal prime sums
  with one character from log size x through a short
  interval. An independent pilot suggested smaller errors.
  Mix characters over a product of large primes rather
  than requiring one large prime to fill a residue class.
  Split at 1,024 bits. Use large-prime cells of width
  \(2^{-300}\) in log base two and admit up to 128 primes.
  Lower-bound small-prime mass within .000030 of
  \(\log(1024/b)\) using the [compatible projection](gfn_quarter_band.md#conditional-check-under-grh).
* Target a uniform singleton fraction below
  \(1.00005\,e^\gamma b/H\) starting at log size H.
  Account for partial cells, repeated primes, small
  primes dividing the modulus, prime powers, exceptional
  high counts and variable signs. Check the constants
  with directed balls and independent arithmetic. Use
  the fastest protected step and shortest chain for
  optimistic union and independent job thresholds.
  Reject an enrichment of 5% from this score if the
  target holds. Give the score free computation.
* On small analogues take \(A=8,d=5,M=80,240\), primes
  from 11 upward. Compare weighted prime products by
  exact residue and log bins 12 through 17, once by
  ordered draws and once by enumeration of multisets.
  Include repeated primes and check the group Fourier
  formula separately. Test the volume sandwich on a
  coarse grid by direct integration at one and two
  large parts. No target labels or accelerator use.

This is a test of a specific weighted reference population.
It cannot transfer to deterministic generalized Fermat
primality without a separate calibration hypothesis.

### Extension specified after the cell test

The 256-bit pilot passes with a ratio of
1.00003000046456. Requiring every large prime to fit
a fine interval spends the leading precision once per
prime. Try to charge that precision once per product.

Allow \(0\le h,\ \log_2 M+h\le166000000\) and any
logarithmic width \(2^{-h}\le\Delta\le1\). Replace
the fine grid by unit log bins and Fourier inversion
in log size with a trapezoid of ramp length
\(2^{-40}\Delta\). Use a uniform Dirichlet character
estimate with real frequency up to \(2^{600000000}\).
Separate the terms containing a continuous density
from the products of only oscillatory errors. Check
the extension with the same mass targets, two independent
derivations and a finite signed-measure example.
Also test the smaller mass debit .000015 observed in
the pilot. Require a final multiplier below 1.000016
there and keep the original 1.00005 for pricing.

## Result and comparison population

Let \(B=16D,\ N=B^{2^{23}}+1\) be a retained shift-four
candidate, \(d\) the odd squarefree kernel of B, and
\(M\) any multiple of \(2Ad\) coprime to N. Write
\(U=(\mathbb Z/M)^\times\). Use the subgroup
\[
 G=\{u\in U: u=1\bmod A,\quad
             (u/d)=(-1)^{(u-1)/A}\}.
\]
On units one modulo A, the parity in this definition
adds on multiplication. It takes both values with a
fixed odd class, by CRT and surjectivity of reduction
on units. Hence \([U:G]=2\varphi(A)=A\).
Every prime divisor of N has order A for the base B.
Raising the defining equation to \((q-1)/A\) and using
quadratic reciprocity puts q in G. In particular the
residue of N belongs to G. The group only enforces the
progression and sign tests.

Use the following parameters, in bits except for natural
logarithms denoted by \(\log\).
\[
 332192806\le H\le333192839,\quad
 2^{-h}\le\Delta\le1,\quad h+\log_2M\le166000000 .
\]
For any \(g\in G\), retain **actual products of ordinary
primes** \(Q=\prod q^{m_q}\) satisfying
\[
 H\le \log_2 Q<H+\Delta,\qquad Q=g\bmod M,\qquad
 q\ge 2^b=5\cdot2^{81},\quad q\bmod M\in G .
\]
One may further exclude any set of at most 333,192,839
primes. Use the weight
\[
 w(Q)=\frac{A^{\Omega(Q)}}{Q\prod_q m_q!}.
\]
The A offsets the progression and sign restriction,
which retains one unit class in A. The reciprocal
prime weights model log-size intensity \(dx/x\).
The factorials arise from ordering the prime occurrences
and dividing by the number of orders of labeled slots.
This specifies the score even where the primes have a
strongly nonuniform distribution among the classes.

Under Dirichlet GRH, including RH, the fraction of this
weight from primes is at most
\[
 \boxed{1.000016\,e^\gamma b/H}.
\]
The fractional increase over the indicated reference rate
is below .0016%. More than \(2^{166189726}\) **distinct
composites** satisfy the displayed tests, even restricting
to at most 128 prime occurrences. The latter count uses
the weighted lower bound and the maximum weight of one
product.

For a concrete test take \(s=v_2(B)\), so \(4\le s\le10\).
Use \(M=2^{s2^{23}+1}d\), \(g=N\bmod M\). This fixes the
entire run of low zero bits of \(N-1\) and the next bit.
Since \(d<2^{36}\), there is room to fix 82,000,000 leading
bits simultaneously. If the desired h-bit prefix is P,
its integer interval has log width \(\log_2(1+1/P)>2^{-h}\)
and its starting log H lies within the stated limits.
For the composite count we may forbid every prime dividing N,
since their number is at most its bit length. Thus all those
alternatives can even be coprime to N. The frequency bound
also holds separately with no forbidden primes.

These alternatives live in a much larger set than the
structured grid. They need not have the form \(B^{2^{23}}+1\)
or satisfy the full order test for B at each q. This result
concerns the specified product score. A rule using the
algebraic form or additional arithmetic evidence can have
different behavior. Even a much shorter fingerprint may
identify an individual member of a finite list.

## Character estimate in a log interval

Let \(x\ge1024,\ x\le333192840,\ 0\le w\le1\),
\(X=2^x,\ Y=2^{x+w},\ T=2^{600000000}\). For a Dirichlet
character \(\chi\bmod M\) and \(|t|\le T\), the estimate used
below is
\[
 \left|\sum_{X\le p<Y}\chi(p)p^{it}/p-
       {\bf1}_{\chi=1}\int_x^{x+w}2^{itz}\frac{dz}{z}\right|
 \le 2^{60-x/2}.
\]
The sum may omit all forbidden primes. We allow an additional
20 bits of slack in the wide-interval argument.

Apply the [two-ramp explicit formula](gfn_sign_tail.md#smooth-explicit-formula)
to the inducing primitive character, with ramp length
\(\epsilon=X^{-1/2}\) in natural log size. Multiplication
by \(n^{it}\) replaces the transform \(F(s)\) by \(F(s+it)\).
Shift the contour for each fixed t. The completed zeta function
has the extra factors \(s(s-1)\) and the pole contributes
\(F(1+it)\). For a zero \(1/2+i\lambda\), put
\(r^2=1/4+(\lambda+t)^2\). At either endpoint \(Z=X,Y\)
the absolute zero term is bounded by
\[
 \frac{\min(1/r,\,2/(\epsilon r^2))}{\sqrt Z\log Z}.
\]
The center for this twist is \(-t\), including for complex
characters.

For conductor f the real completed logarithmic derivative
at \(2+iv\) is
\[
 D(v)=\sum_\lambda\frac{3/2}{9/4+(\lambda-v)^2}
 \le \tfrac12\log(f(|v|+4))+5 .
\]
The real Hadamard constant cancels by the functional equation
on the critical line. The Dirichlet series costs at most 1.2
and the additional zeta terms at most 1.5. For the gamma
factor use \(\Re\psi(z)\le2+\log(|z|+2)\) when
\(\Re z\ge1\). Split the digamma series at
\(m=\lceil |z|+1\rceil\). The prefix costs at most
\(1+\log m\) and the remaining differences cost at most
\(|z-1|/m\). These bounds also justify the zero counts used
when shifting the contour.

Write \(B_0=2^{29}, K=\lceil1+x/2\rceil\).
For the shell \(2^j\le|\lambda+t|<2^{j+1}\), cover the two
sides by \(2^{j+1}\) intervals of length one. At their
centers \(D(v)\le B_0+j\), since
\(|v|+4\le2^{600000000+j+4}\). A unit interval contains at
most \(3D(v)\) zeros by the displayed positive sum.
The central interval \(|\lambda+t|<1\) has at most
\((13/6)B_0\) zeros. The total numerator kernel is at most
\[
 5B_0+6\sum_{j\ge0}(B_0+j)\min(1,2^{K-j})
 \le5B_0+6[(K+2)(B_0+K)+2]<2^{61}.
\]
Both endpoints together cost less than \(2^{53}\epsilon\).
The trivial-zero sums cost less than \(\epsilon\), allowing
a zero at zero even in the zeta bound. The two transition
strips cost less than \(6\epsilon\) by counting integers,
also when they overlap. The pole integral changes by at
most \(2\epsilon/\log X\). The [prime-power removal](gfn_sign_tail.md#recovering-sharp-endpoints-and-rational-primes)
costs less than \(3\epsilon\) using all bases, with no
progression multiplier. At most
\((\log_2 M+333192839)/X<\epsilon\) is lost on imprimitive
or forbidden primes. This proves the estimate.

Any character of G has exactly A extensions to U.
Averaging the extensions gives that character on G and
zero elsewhere. Only the trivial restriction has a
principal extension. Thus for the **A-weighted** prime
measure on G the main term is exactly \(dz/z\) for the
trivial character and zero for the others. The error
increases by a factor of A. Inverting on G itself gives
a single factor \(1/|G|\) in the counts below.

## Small primes and continuous large-part mass

Separate at \(V=1024\) bits. For \(2^b\le q<2^V\)
the [compatible-prime estimate](gfn_quarter_band.md#conditional-check-under-grh)
applies with \(2Ad<2^{61}\). The progression and Jacobi
projection is identical on primes in this interval before
removal of primes dividing M or explicitly forbidden.
For completeness let \(X_0=5\cdot2^{81}\),
\(\tau=.00036,\ Z=2^Ve^{-\tau}\). Apply inward ramps
and the same kernel \(C<133.981428\) to get the following
loss below \(\log(V/b)\).
\[
 \begin{aligned}
 &\frac{\tau}{2}\left(\frac1{\log X_0}+\frac1{\log Z}\right)
 +A\sum_{u=X_0,Z}\left(\frac{C}{\sqrt u\log u}
             +\frac1{u\log u(1-u^{-2})}\right)\\
 &+\frac{2A}{X_0}+\frac2{\sqrt{X_0}}+
   \frac{3A}{X_0^{2/3}}+\frac2{X_0}
   +\frac{A(166000000+333192839)}{X_0}
 <.000014566 .
 \end{aligned}
\]
The last charge includes both kinds of excluded primes.
The individual masses here are \(A/q\), so no conversion
to the larger \(1/k\) is needed. Thin the positive small
measure proportionally to **exactly**
\(S=\log(V/b)-\delta\), first at \(\delta=.000030\)
and then at .000015. This only decreases the total
denominator. It leaves every possible singleton in the
target interval untouched.

For the lower bound take r small primes and
\(\ell\ge1\) large primes, \(r+\ell\le128\), with
ordered draws weighted by \(1/(r!\ell!)\).
This counts repeated primes with the stated factorials.
Fix the small tuple, with log size s and residue u.
The remaining log size y is at least
\(m=332192806-128V\), and the required class is
\(gu^{-1}\in G\).

For continuous large parts use \(dz/z\) on \([V,H+1)\).
At relevant heights the total density over all positive
large counts is
\(\omega(y/V)/V\ge(e^{-\gamma}-1/101!)/V\)
by the [marked-increment recurrence](gfn_size_conditioning.md#finite-error-without-integrating-millions-of-intervals).
For one fixed \(\ell\), multiplying the density by y
marks one of its parts and cancels that denominator.
Consequently this density is at most
\(L^{\ell-1}/(y(\ell-1)!)\), where \(L=\log((H+1)/V)\).
Define
\[
 T(c)=\frac{c^{128}}{128!}\frac{129}{129-c}.
\]
Discard \(r\ge128\) using \(S<3\). For the remaining
omitted terms \(r+\ell-1\ge128\) use \(S+L<18\)
and the binomial theorem. This gives a continuous
density lower bound uniform over the target interval,
\[
 D_*=(e^S-T(3))\frac{e^{-\gamma}-1/101!}{V}
        -\frac{T(18)}m .
\]
The second tail is below \(4.3\cdot10^{-64}\).
No distribution assumption on the small-prime residues
or their association with sizes enters this step.

## First check with fixed 256-bit precision

For \(\Delta\ge2^{-256}\), divide log sizes above V
into cells of width \(w=2^{-300}\), retaining products
of cells contained in the required interval after
adding s. Their union covers the interval trimmed
at both ends by \(128w\) in the sum coordinate.
The relative width loss is at most \(2^{-36}\).
A large cell starting at x has continuous mass
\(I_x=\log(1+w/x)>2^{-329}\). At \(t=0\) the
projected character error divided by \(I_x\) is at
most \(2^{413-x/2}\le2^{-99}\).

The trivial product retains at least \(1-128\cdot
2^{-99}\) of its continuous value. The absolute sum
of nontrivial products relative to that same value
is at most
\[
 2^{166000000+413\ell+512r-332192806/2}\le 2^{-30966}.
\]
Indeed the left endpoints sum to at least \(H-s\).
After inversion the total mass is at least
\((1-2^{-36})(1-2^{-91})D_*\Delta/|G|\).
Applying the character estimate directly to the
singleton interval gives mass at most
\((1+2^{-96034})\Delta/(H|G|)\).
The resulting ratios to \(e^\gamma b/H\) are below
1.000030000465 and 1.000015000128 respectively.

## Charging precision once for the whole product

Use the full range \(h+\log_2M\le166000000\).
Write \(\nu(dz)=dz/z\) on \([V,H+1)\) and let
\(\mu_\chi\) be the A-weighted large-prime measure
times a character of G. On the trivial restriction
write \(\mu_1=\nu+E\). For a nontrivial restriction
the entire measure is an error. From the uniform
character estimate, allowing the additional 20 bits,
each error on a unit log bin starting at x has
transform bounded by \(2^{104-x/2}\) for \(|t|\le T\).
This also holds on any subinterval, including the
last partial bin.

After the shift by s, integrate against a trapezoid
inside the target interval. It is the convolution of
interval indicators of lengths \(\Delta-a,a\),
divided by \(a=2^{-40}\Delta\). Its height is one
and area \(\Delta-a\). Its Fourier transform in
the convention \(2^{-itz}\) has absolute value at most
\[
 \min\{\Delta,4/(a(\log2)^2t^2)\}.
\]
Splitting the integral at \(1/\Delta\) gives total
absolute integral below \(2^{45}\), with tail past T
below \(2^{45}/(T\Delta)\). The inversion factor
\(\log 2/(2\pi)\) is less than one. All measures here
are finite and the trapezoid has an integrable transform.

Multiply all contributions by \(|G|/\Delta\).
The main term from \(\nu\) is at least
\((1-2^{-40})D_*\). There are three errors.

1. **Mixed terms on the trivial restriction.** The
   total interval discrepancy of E is at most
   \(2^{29+104-512}=2^{-379}\) by covering an arbitrary
   interval with at most \(2^{29}\) unit or partial
   bins. Interval endpoints may include atoms by
   taking limits. The density of \(\nu*E\) is an
   integral of \(1/(y-z)\) over \(V\le y-z<H+1\).
   This is monotone in z on that interval and bounded
   by \(1/V\). Integration by parts bounds the absolute
   density by \(2\cdot2^{-379}/V\). The mass of
   \(\mu_1\) is below 14. Bound every remaining
   factor's total variation by 45. The mixed terms
   cost at most \(2\cdot2^{-379}e^{3+90}/V<2^{-250}\)
   including all binomial coefficients, small tuples
   and factorials. Only one character is involved.

2. **All-error products through T.** This includes
   \(E^{*\ell}\) and every nontrivial restriction.
   Split the \(\ell\) measures into disjoint unit bins.
   Ignore tuples of bins missing the target interval
   before Fourier inversion. In any retained tuple
   the left endpoints sum to at least \(H-s-\ell\).
   Hence the absolute product of transforms is at most
   \(2^{104\ell-(H-s-\ell)/2}\).
   Allow \(2^{29\ell}\) bin tuples. With the frequency
   integral and all characters the exponent is at most
   \[
    166000000+45+134\ell+512r-332192806/2\le-31200.
   \]
   The factorial sum adds at most a factor \(e^4\).
   The width cost \(2^h\) enters once here.

3. **Frequencies beyond T.** Sum absolute variations
   on the disjoint bins using \(45^\ell\), including
   the last partial bin. The bound is
   \(e^{48}2^{45+332000000-600000000}\), since
   \(|G|/\Delta^2\le2^{332000000}\).

Together the errors are below \(2^{-240}\). Only
the original positive measure was restricted to the
128-part denominator and to the trapezoid. The signed
expansion was carried out after those restrictions.
This yields the mass lower bound
\[
 \frac{\Delta}{|G|}
 \big[(1-2^{-40})D_*-2^{-240}\big] .
\]
For singletons use the whole interval, the character
estimate at \(t=0\), and \(\log(1+\Delta/H)\le\Delta/H\).
Multiplying the error by \(|G|H/\Delta\) costs at most
\(2^{166000000+104+29-332192806/2}=2^{-96270}\).
Divide the singleton upper bound by the denominator
lower bound. The [driver](gfn_product_frequency.py)
gives the following outward roundings.

| Small mass debit | Total mass lower × \(|G|/\Delta\) | Singleton upper relative to \(e^\gamma b/H\) |
| ---: | ---: | ---: |
| .000030 | .00673823389438550 | 1.000030000451 |
| .000015 | .00673833496865197 | 1.000015000114 |

Even after removing every singleton, the truncated
composite mass exceeds \(2^{-8}\Delta/|G|\).
One product with at most 128 occurrences weighs at most
\(2^{24\cdot128-H}\) by unique factorization. Therefore
the number of distinct composite products exceeds
\[
 2^{332192806-24\cdot128-166000000-8}=2^{166189726}.
\]
This bound counts integers, without treating distinct
orderings as distinct alternatives.

## Implications for ranking

Suppose that after ranking, screening through b and
conditioning on the available information, each chosen
candidate's prime chance is bounded by the stated
frequency ceiling. This is an **additional calibration
assumption**. Even on GRH the comparison set alone
cannot establish it. Use the predeclared, more generous
\(p=1.00005\,e^\gamma b/H\) and give the selector all
residue calculations for free. Under binary pass or
miss feedback a fixed all-miss list bounds discovery
by \(kp\) without label independence. Under conditional
independence the comparison becomes \(1-(1-p)^k\).
For the latter, conditional probability ceilings after
each preceding miss would also suffice.

| Start H | Upper p | Union jobs for 50% | Independent jobs for 50% |
| ---: | ---: | ---: | ---: |
| 332,192,806 | 4.467581e−7 | 1,119,175 | 1,551,505 |
| 333,192,839 | 4.454172e−7 | 1,122,544 | 1,556,175 |

At the favorable endpoint, 15 jobs have gross union
probability below .000006702. Grant every job just
332,192,433 steps at 6.313053088 ms per step. The
two favorable job floors cost **74,374.355** and
**103,104.683 T4-years** in primary work alone.
These are sensitivity floors for this chain and the
stated posterior caps. A better algorithm can change
the per-test price. The [full projection](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check)
still uses 1,570,382 paid tests, the observed shallow
supply and the conditional deep, incident, verification
and audit budgets. No candidate is excluded by this
calculation. No new saving is assigned.

## Validation and reproduction

The small tests used all primes from 11 through the
end of each interval, weighted exactly. Each modulus
gave 2,922 products including 2,787 singletons, 127
products of distinct primes and eight squares. The
smallest allowed prime is 73, so the first interval
suite exercises at most two factors. Ordering every
tuple and dividing by the slot factorial agreed
exactly with unordered enumeration at every product.
The class-one mass floors in units of \(10^{-12}\)
also agreed with a separate integer enumeration.

| M | 12 | 13 | 14 | 15 | 16 | 17 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 80 | 20759868716 | 23167947862 | 19345718052 | 21586347165 | 19583043126 | 21326538195 |
| 240 | 10789638952 | 7689394083 | 10163771201 | 10583297972 | 9003206847 | 11399436751 |

Separately, exact Fourier inversion on the first twelve
prime weights matched all 72 class totals through six
factors. The six cell checks used one and two continuous
parts and shifted endpoints. All 2,106 signed convolution
checks passed. Independent checks used a shifted-zero
bound by unit bands, a 640-bit replay of the first
window, and 90-digit arithmetic for the wider window.
The wide ratios agreed to 14 decimal places. The
numerical certificates check the constants of the
conditional proof. They supply no experimental evidence
of transfer to prime labels at the target scale.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_product_frequency.py
~~~

The first and extended M4 replays used 1.39 CPU /
1.45 wall seconds combined, peak RSS 73,990,144 bytes
at low priority. No physical candidate tests, cloud or
accelerator use. The next question is whether an
observable involving the full base-power identity
can distinguish the target from the compatible
products that pass these size and residue checks.

### Further finite checks specified before enumeration

Test an explicit small structured prime against the enlarged
comparison population. Take the first three primes
\(N=(4d)^4+1\) in increasing squarefree odd d from 101
through 499 coprime to three. Use \(M=2^9d\), the top
eight bits, \(A=8\), and the same sign test. Seek two
distinct compatible primes \(11\le q_1<q_2\) with
\(q_1<5000\), whose product is congruent to N modulo
M and has the same eight-bit prefix. Check exact
primality independently and verify both primes are
coprime to N. Report every miss. Separately exercise
the multiplicity law with up to six occurrences of
the first four toy primes at modulus 80.

All 209 multiplicity patterns matched direct ordered
counts. All three prime examples had an alternative.
FLINT prime checks and separate integer trial division
agreed for the structured input and both comparison primes.

| d | Prime N | Composite Q | \(q_1\) | \(q_2\) | M | Eight high bits as integer |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 109 | 36,136,489,217 | 35,979,333,889 | 41 | 877,544,729 | 55,808 | 134 |
| 119 | 51,336,683,777 | 51,294,277,889 | 89 | 576,340,201 | 60,928 | 191 |
| 139 | 95,565,066,497 | 95,565,778,177 | 73 | 1,309,120,249 | 71,168 | 178 |

Each Q is congruent to N modulo M. Both factors have
the required progression and sign and neither divides N.
The full run with these additional controls took .71 CPU /
.86 wall seconds and 74,432,512 bytes peak RSS.
