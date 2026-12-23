# How often can one Jacobi zero shorten a Proth power?

## Protocol before the target bound · December 21, 2026

A [finite experiment](prime_prefix_character.md) found
that one nonunit decision on \(1-a^{k2^j}\) removes
some composites after a small sieve. Recover the
s=10–15 count by independent powering and trial labels.
Test how much this can save after the actual TF26
sieve even if the test uses a free shared power.
Use the 100 million raw positions of the [same plus
block](overlap.md#an-explicit-budget-for-a-working-evaluator),
conditioning on sufficient supply for 4,972,340 jobs.
No new target arithmetic.

* Up to prime positions of 256 bits, condition on
  the odd part r of the order of a at a prime p
  dividing N. A hit requires r dividing k. Derive
  the exact ideal TF26 rate with the convention
  of the **first** negative Jacobi sign through 127.
  Exclude the rare later choices at full cost in
  the bound. Take care that primes dividing r
  have forced positive signs. Use the height and
  spacing of possible p for each r. Compare j of
  four with the full union through \(s-2\).
* Use height, congruences and a divisor-count sum
  on the outer ranges. Obtain independent review of
  these estimates and a separate bound on primes
  within 80 bits of \(2^s\). Require the overall
  selected fraction below .25% for j=4 and 2.5%
  for any j. Allow every hit to avert the whole
  full-size test even if the actual hit comes late.
  Also price the residual tail at an explicit rate.
* Compare every residue class to exact counts on
  tiny complete periods with interfering factors in r,
  and include deliberately wrong independent-sign
  predictions. Check the two spacing sums and large
  cofactor cancellation on small cases. Replicate the
  initial experiment by a separate implementation.
  Keep the binary ranking confirmation set closed.
  One low-priority M4 thread, aim under one CPU second
  for these controls. No training, GPU or cloud work.

## What a zero reveals

Write \(M=2^s,\ s=166096404,\ N=Mk+1\) for odd
k in the upper half of \([0,M)\). At a prime and
Jacobi-negative a, the order of \(a^k\) is exactly M.
Thus \(1-a^{k2^j}\) is a unit for \(0\le j<s\).
An observed nonunit proves compositeness. One check
at j covers all previous zero signs by
[successive differences of squares](prime_prefix_character.md#a-single-check-for-every-earlier-zero-sign).
When it fires, a prime p dividing N has odd order part
\(r=\operatorname{ord}_p(a)_{\rm odd}\) dividing k.
In particular \(r\mid p-1,\ r\mid N-1\), so also
\(r\mid f-1\) for \(f=N/p\). The proof below only
uses necessary conditions. Checking a nonunit is a
different observation from a [whole-modulus equality](prime_prefix_orders.md).

On the matched list the expected fraction of rows
with an exit is below **.03449%** at depth four and
**.23347%** even for the union of all depths before
the final decision. The estimated upper savings below
give the check, extra memory and resumption for free.
The analysis concerns the first Jacobi nonresidue.
It does not require any random-order heuristic.

## The actual choice of base

Use the common sieve through \(Y=2^{26}\). Let
\(T=2^{256}\) and initially take \(Y<p\le T\).
The first nonresidue is prime by multiplicativity,
and 2 is a residue since \(N=1\bmod8\). For the
thirty odd primes \(\ell_i\le127\), quadratic
reciprocity gives \((\ell_i/N)=(N/\ell_i)\).
Let V be the product of the odd trial survival
probabilities. On a complete period, the joint
probability of sieve survival, \(p\mid N,\ r\mid k\)
and a given first negative base a equals
\[
 \frac{V}{pr}\,B(r)g_r(a),\qquad
 B(r)=\prod_{\ell\le Y,\ \ell\mid r}\frac{\ell}{\ell-1}.
\]
Here p and r are coprime and odd. At every trial
prime dividing r, N equals one, forcing survival
and a positive symbol. At other trial primes the
remaining nonzero residues give independent fair
signs in the period. Thus \(g_r\) is the law of
the first negative in that list after skipping every
divisor of r. It is a subprobability if the list
ends first. Missing every base on an ordinary sieve
survivor has raw mass \(V2^{-30}\). Charge that
whole event once outside the sum.

In the raw multiplier index there are \(X=M/4\)
rows. The complete trial period has log base two
at most \(2Y+26\) by the [binary block estimate](overlap.md#an-explicit-budget-for-a-working-evaluator).
Even multiplying by pr and summing one period of
error over every p and base costs below \(2^{-31000000}\)
in raw probability. There is no need to round each
individual residue separately.

For \(x\ge1\) put \(h(x)=1.36(1+\tfrac12\ln x)\).
Expand \(B(r)=\sum_{d\mid r}\rho(d)\), with
\(\rho(d)=1/\varphi(d)\) on squarefree products
of odd trial primes and zero elsewhere. For all
odd primes allowed, the corresponding larger
function is \(B_\infty\). Then
\[
 \sum_d\rho(d)/d\le
 \exp\left(\sum_{n\ge3,\ n\ {\rm odd}}\frac1{n(n-1)}\right)
 =e/2<1.36.
\]
The odd harmonic sum through x is at most
\(1+\tfrac12\ln x\). Expanding by divisors gives
\(\sum_{r\le x,\ r\ {\rm odd}} B_\infty(r)/r\le h(x)\)
and also \(\sum_{d\le x}\rho(d)\le h(x)\), using
\(\rho(d)\le B_\infty(d)/d\) on the support.
For a nonnegative decreasing F,
\[
 \sum_{r\le x,\ r\ {\rm odd}}B(r)F(r)
 \le h(x)F(0)+.68\int_0^\infty F(t)\,dt .
\]
Indeed for each d charge the first odd multiple
separately and use spacing \(2d\) on the rest.

To exploit smaller first bases let \(L_i=\log_2\ell_i\)
and \(L_0=0\). For any increasing charge in i,
sum its successive increments times the probability
of reaching i. This probability is
\[
 2^{1-i}\sum_{d\mid\ell_1\cdots\ell_{i-1},\ d\mid r}1 .
\]
When summing over r restricted by \(d\mid r\),
write \(r=du\) and use \(B(du)\le B(d)B(u)\).
For an integral or a harmonic sum this introduces
a factor \(B(d)/d\), and for the first isolated
term a factor \(B(d)\). Summing d replaces
\(2^{1-i}\) by the following factors respectively,
\[
 A_i=\prod_{j<i}\frac{\ell_j}{2(\ell_j-1)},\qquad
 C_i=\prod_{j<i}\frac{1+\ell_j/(\ell_j-1)}{2}.
\]
The three sums of \(A_i\Delta L_i,\ A_i\Delta\sqrt{L_i}\)
and \(C_i\Delta L_i\) are below 2.64, 1.61 and 12
respectively. These bounds account for the dependence
of the base on the order constraint. An independent
fair sign at a prime dividing r would give a wrong
answer.

## Sorting the possible divisors before summing

All sums in this section precede multiplication
by V. For depth four, fix r and a and let
\(L=\log_2 a\). The possible p divide
\(a^{16r}-1\), so there are at most \(16rL/26\).
They are \(1\bmod 2r\). Charging the first p at
Y and integrating reciprocals of the remaining
sorted list of spacing at least \(2r\) gives
\[
 \sum_p\frac1{pr}\le\frac1{Yr}+F_L(r),\qquad
 F_L(x)=\frac{\ln(1+cLx^2)}{2x^2},\qquad
 c=\frac{32}{26Y}.
\]
The derivative in L is \(c/(2(1+cLx^2))\), so even
the successive differences used in the preceding
argument are nonnegative and decreasing in x.
Now \(F_L(0)=cL/2\) and integration by parts gives
\(\int_0^\infty F_L(x)\,dx=\pi\sqrt{cL}/2\).
The weighted sum is therefore at most
\[
 h(T)/Y+12h(T)c/2+1.36\pi\cdot1.61\sqrt c/4
 <.000248136801 .
\]

For all depths set \(R=2^{19}\). At \(r\le R\)
group primes by \(u=v_2(p-1)\), from 1 through 256.
There are at most \(2^u rL/26\) such primes for
each r and base because each divides \(a^{2^u r}-1\).
Spacing is at least \(2^{u+1}r\) since the quotient
of \(p-1\) by \(2^u r\) is odd. The reciprocal
charge is bounded by
\[
 \frac1{Yr}+
 \frac{\ln(1+2L(2^u r)^2/(26Y))}{2\cdot 2^u r^2}.
\]
Set \(f(x)=\ln(1+x^2)/x\). The log terms summed
over u are at most
\(5.54\sqrt L/(r\sqrt{2\cdot26Y})\).
Indeed f is unimodal by differentiation, bounded
by one since \(\ln(1+x^2)\le x\), and
\(\int_0^\infty f(x)\,d\ln x=\pi\).
On an equally spaced log grid the sum is at most
the supremum plus the integral divided by the
spacing, by integrating the counts above each level.
Here \(1+\pi/\ln 2<5.54\).

For \(r>R\) use only the spacing \(2r\), giving
\(1/(Yr)+\ln(T/Y)/(2r^2)\). In the latter term
take the first odd multiple of each d above R
at \(1/(2R^2)\), then integrate with spacing
\(2d\). Altogether the pre-sieve sum is bounded by
\[
 \frac{1.61\cdot5.54 h(R)}{\sqrt{2\cdot26Y}}
 +\frac{256h(R)+h(T)}Y+
 \ln(T/Y)\left(\frac{1.36}{4R}+\frac{h(T)}{2R^2}\right)
 <.001702106793 .
\]

As a check, first charging each octave \(P=2^b\)
separately gave .000800564 and .003621758 at
depth four and all depths. Using the actual first-base
weights reduced those to .000492169 and .002298800.
The [checker](prime_prefix_zero.py) uses the smaller
of the height count and \(P/(2r)+1\) on each octave.
For arbitrary u use \(P/(2^{u+1}r)+1\) and the
geometric bound
\(\sum_u\min(A2^u,B2^{-u})\le3\sqrt{AB}\),
by splitting at the crossing. The sorted bounds
improve both calculations.

## Remaining prime sizes

Put \(D=2^{64},\ H=M/2^{80},\ J=1+\ln M<2^{27}\).
The following estimates may ignore trial survival.

* For \(T<p<H\) with \(r>D\), the simultaneous
  requirements on k cost at most \(1/(pr)+1/X\)
  each. Over all bases this is bounded by
  \(30(J/D+4/2^{80})\). Primes with \(2^{80}\mid p-1\)
  cost at most \((J+4)/2^{80}\) by spacing and
  counting. Otherwise when \(r\le D\), all such
  primes divide the product of \(a^{2^{80}r}-1\)
  over these r and bases. It has fewer than
  \(30\cdot7\cdot2^{80}D^2<2^{216}\) distinct prime
  divisors. Their row cost is below \(2^{-39}\).
* At \(H\le p\le 2^{80}M\) the [inverse-box and
  sieve bound](prime_balanced_band.md#result-on-the-target-population)
  costs less than .0000002625 raw including TF26.
  It counts every such prime divisor.
* For \(p>2^{80}M\), \(1<f=N/p<H\). A prime row
  cannot trigger. For \(r>D\) fix \(f=1\bmod r\).
  Then \(p=1\bmod r,\ p=f^{-1}\bmod M\), giving
  at most \(M/(fr)+1\) possibilities by the Chinese
  remainder theorem. The first terms cost at most
  \(4J\sum_{r>D}1/r^2\le4J/D\) in raw fraction.
  The rounding terms cost at most \(4J/2^{80}\)
  by \(\sum_{n\le H}\tau(n)\le H(1+\ln H)\).
  If \(2^{80}\mid p-1\), also \(2^{80}\mid f-1\).
  Counting \(M/f+1\) possibilities per such f
  costs at most \(4(J+4)/2^{80}\). The remaining
  small orders use the same \(2^{216}\) possible
  primes, with at most one position per prime.

Outside the balanced and small-prime sums, adding
the missing-base and period errors gives total
raw probability below \(10^{-9}\).

## Prices and reproduction

Use \(V<.068\), multiply the small-prime sums by V,
then add .0000002625 and \(10^{-9}\). Convert the
raw probability to expected selected fraction with
\(10^8/(.999319\cdot4972340)\), allowing selection
from the entire one-block population as in the
[fixed-volume comparison](prime_early_equality.md#matched-cost-and-probability-of-saving-time).
The binary plus plan assumes 5.6–6.9 million TF26
survivors except for the supply debit, independent
conditional prime density \(e^\gamma26/(2s)\) and
a complete 26.11-day power with one successful
independent replay. Its conditional 50% price is
355,449.208789 T4-years before overhead. Prime
retention is exact for the gate. No target timing
is inferred from the CPU tests.

| Gate | Maximum affected fraction | Whole power ceiling, T4-years | Tail ceiling, T4-years | Maximum time saved | Speedup ceiling |
| --- | ---: | ---: | ---: | ---: | ---: |
| Four | .000344878 | 122.587 | 60.382 | .016988% | 1.000170× |
| Halfway | .002334632 | 829.843 | 204.375 | .057498% | 1.000576× |
| Any depths | .002334632 | 829.843 | 408.749 | .114995% | 1.001152× |

For the tail price charge the saved \(s-1-j\)
squares at 6.6899224 ms each. Give a rule checking
any number of depths savings from j=0. The average
additional charge per primary that exhausts even
these bounds is 383.219, 1,297.089 or 2,594.178
seconds respectively. These are ceilings. A direct
timing would require an actual hit rate, unit-check
cost and protected pause and restart prices.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u prime_prefix_zero.py
~~~

The independent s=10–15 census used Euler tests at
the small prime bases, trial labels and direct powers.
It reproduced 5,824 survivors, five initial exits,
611 early rejections, 1,678 primes, 193,389 original
products and 3,913 saved. The [larger transfer](prime_prefix_character.md#larger-exponents-and-deeper-common-sieving)
failed the 1% forward-work criterion. Small CRT tests
matched all 120 base probabilities. Treating signs
as independent of r gave 93 wrong answers. A separate
prime-researcher checked 81 classes with the actual
odd order part, finding 638 selected rows among
4,279 positions and no selection on all 19 classes
with the base dividing r. The checker also verified
2,309 outer cofactor progressions. Independent scalar
calculations agreed on both sorted sums. Four M4
passes while developing the proof took 2.24 CPU
seconds in total, 2.44 elapsed, peak 45,973,504 bytes.
One low-priority thread and no device or cloud work.
