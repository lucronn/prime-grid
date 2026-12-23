# Quotient intervals in the complete panel sum

## Protocol · December 20, 2026

Use the [whole-label logarithm](prime_norm_window_wheel_factorial.md)
and [square-corrected circuit](prime_norm_window_wheel_orbits.md).
Keep the eleven panels, one-word denominator, \(L=2^{19}\)
ranks, fixed passing wheel through \(Y=2^{25}\), no further
strikes, guarded proof and independent replay. Use exactly
the same odd slope and panel offsets. Test the last Dirichlet
product on a progression \(N_i=N_0+iJ\) in ordinary order.

1. Group by common cofactor progression and endpoint quotient,
   including a coarser modulus \(d\mid J\). Predict no shared
   lower-endpoint key on the smaller side through
   \(T\le\sqrt{N_0-1}\) of any primitive panel. Test the
   normalized endpoint, inclusive endpoints, generic signed
   coefficients, missing residues, omission of empty rows and
   a case beyond the pivot where collisions must occur.
2. Grant all empty groups for free. Count **only genuine**
   smaller-divisor rows through \(2^{20000000}\) and charge
   only the literal larger cofactor once per row. Try to prove
   a ceiling below .50 even with a full Julian year of 320
   decimal GB/s transfers, including the chance of stopping
   in the first three panels. Allow skipping any panel with a
   common divisor. Control the shared long intercept exactly
   by CRT, including offset coincidences and common divisors
   across panels. A result about explicit factor records must
   leave implicit summation and compressed inputs open.
3. Check on the previous 61 labels and every primitive
   miniature panel from the 837-panel control. Compare full
   progressions with a smaller divisor of the step and a
   direct rank-by-rank reference. On fresh examples use the
   even primitive steps through 24, odd starts 101 through
   159 and lengths 2 through 6. For second moments enumerate
   small complete intercept cycles with fixed short draws,
   independent of the outcomes in the first test. Require
   exact agreement, include non-coprime small divisors and
   a deliberately repeated offset. Verify the harmonic and
   gap bounds before pricing. Use one low-priority CPU thread,
   symbolic physical exponents, no fitting or production draw.

## Result

The raw quotient keys cannot be shared on the smaller
side. Even if an oracle locates every nonempty row for
free, transferring the larger cofactor once for each
such row gives a **.408938 upper bound** on the chance
of success in a year at 320 GB/s. This is for a complete
list of geometric factor pairs in the ordinary panel
order. The bound allows success anywhere in the first
three panels for free. It still gives less than .50
at 1.37 years of transfers. A computation that keeps
the cofactor implicit or elides pairs by cancellation
has a different price.

### The transposed sum

Use \(r=166096404,\ T=2^r,\ X=T^2,\ D=2^{110730965}\),
\(P=\prod_{5\le p\le Y}p,\ H=18DP,\ J=Hw\). As in the
[ordinary sampler](prime_norm_window_wheel_concurrent.md),
\[
 N_{s,i}=X+1+D(3+18c)+H(v+o_s+iw),
 \quad 0\le i<L,\quad 0\le v<V=T2^{240}.
\]
Here \(v\) is uniform, independent of all short draws.
The offsets \(o_s<R=T2^{128}\) and odd \(w<2R\)
use one prime denominator \(2^{63}<q<2^{64}\).
In particular \(w=3+2\lfloor(hR+b')/q\rfloor\)
with \(h\ge1\), so \(w>T2^{65}\). The labels satisfy
\(X<N_{s,i}<1.57X\), are nonsquares and are coprime
to \(H\). In one panel write \(A=N_{s,0}\) and
\(B=A+(L-1)J\). If \((A,J)>1\) the entire panel can
be skipped for discovery, since \(J<A\).

For a primitive panel take \(a\le\sqrt B\), \((a,J)=1\).
Choose \(d\mid J\) and \(u=Aa^{-1}\bmod d\). Put
\[
 k_-(a)=\left\lfloor\frac{\lfloor(A-1)/a\rfloor-u}{d}\right\rfloor,
 \qquad
 k_+(a)=\left\lfloor\frac{\lfloor B/a\rfloor-u}{d}\right\rfloor .
\]
Use \(b=u+dk\) with \(k_-<k\le k_+\) and \(b\ge a\).
At a coarser modulus keep \(ab=A\bmod J\) explicitly.
For \(d=J\) the weight is the integer affine function
\[
               i+1=(au-A)/J+1+ak.
\]
Thus zeroth and first moments along the cofactor
progression suffice. Sum the weight times
\(F(a)G(b)+G(a)F(b)\) for the last product \(F*G\),
counting a diagonal once if squares are allowed. A
nontrivial surviving \(a\) exceeds \(Y>L\), so a
full-step row has at most one point. For \(a=1\)
the progression covers every label.

For any \(d\mid J\), an equal residue \(u\) forces two
different smaller factors \(a<a'\) to be at least \(d\)
apart. If \(a'\le T\),
\[
 (A-1)(1/a-1/a')\ge a'-a\ge d.
\]
Their lower quotients consequently differ, even after the
same residue shift and floors. The pair \((u,k_-)\)
is injective. At full modulus \(J>\sqrt B\) the residue
alone is injective on the whole search. These facts price
the method that builds one key per candidate or one
record per distinct such key before cancellation. Changing
the divisor \(d\) between groups preserves injectivity
within each modulus. The [prime count](prime_norm_window_wheel_factorial.md)
on \([T/2,T]\) alone gives more than \(2^{166096375}\)
keys per primitive panel. The right factor of the
scale-315 last gate is 252 at those prime inputs,
so its support alone cannot remove them. This bound
leaves methods that jump directly to occupied intervals
or combine unequal prefixes open.

### Counting actual rows

Consider the much cheaper interface that emits just
the literal larger index \(b\) once for each genuine
unordered pair \(1<a<b\), before coefficient filtering.
Take \(m=3,\ n=mL,\ Z=2^{20000000}\). Condition on
all short draws. Count
\[
 C=\sum_{s=1}^m\sum_{i<L}
       \sum_{\substack{1<a\le Z\\(a,J)=1}}[a\mid N_{s,i}].
\]
When the panels are primitive this counts a subset
of their true rows. Every such cofactor is larger
than \(X/Z\), so even discarding the smaller index,
rank, tags and all overhead leaves at least 312,192,808
bits per row in ordinary binary.

Write \(\rho=\varphi(J)/J\) and
\(U(t)=\sum_{a\le t,(a,J)=1}1/a\). Uniformly for \(t\ge1\),
\[
            \rho\log t\le U(t)\le\rho\log t+400.
\]
Indeed split the ordinary harmonic sum at \(t\) uniquely
as \(\sum_h U(t/h)/h\) over \(h\) supported on primes
dividing \(J\). The weights \(\rho/h\) sum to one.
The loss \(U(t)-U(t/h)\) is at most \(1+\log h\),
whose weighted mean is
\(1+\sum_{p\mid J}\log p/(p-1)\). The wheel part of
the latter sum is at most \(\log Y(1+\log Y)\),
and the extra slope primes contribute at most
\((r+129)\log 2/Y\). This proves both inequalities.

Each row has probability \(1/a\) to within \(1/V\)
because \(H\) is a unit modulo \(a\). With
\(x=\rho\log Z\), the conditional mean satisfies
\(\mu\ge n(x-2)\). Conversely, counting through \(2T\)
on all eleven panels gives a mean below
\(11L(.033(r+1)\log 2+401)<2.195\cdot10^{13}\) for
the primitive panels, even before excluding repeated
factors. Thus the exponential key count greatly
overstates the output size.

### Shared-intercept variance

For two rows at levels \(u=o_s+iw\), \(u'=o_t+jw\)
and trial indices \(a,a'\), put \(g=(a,a')\).
CRT allows both hits only if \(g\mid u-u'\), when
the joint probability is \(g/(aa')\) to within
\(1/V\). Bound the covariance from above by
\[
   \frac1{aa'}\sum_{\substack{d\mid g,\ d>1\\d\mid u-u'}}d
       +\frac3V .
\]
The total endpoint error \(3(nZ)^2/V<2^{-100000000}\).
Every \(d\) in this sum is coprime to \(J\) and larger
than \(Y>2L\). In the same panel only identical ranks
contribute. Their total is bounded by
\[
 n\sum_{\substack{1<d\le Z\\(d,J)=1}}\frac{U(Z/d)^2}{d}
 \le n\left(400(x+400)^2+\frac{(x+400)^3}{3}\right).
\]
For the last step replace the squared factor by
\((\rho\log(Z/d)+400)^2\). In the variable \(\log d\)
this decreases, so partial summation allows the upper
cumulative mass \(400+\rho\log d\), with an atom of
400 at zero.

Across two panels write \(K_h=o_s-o_t+hw\),
\(|h|<L\). First exclude \(K_h=0\). Given \(q,w,o_t\)
each equality requires a single offset whose
[atom](prime_norm_window_wheel_precision.md) is at most
\(2/(q+1)<2^{-62}\). The union costs at most
\(\binom m2(2L-1)2^{-62}\).

For a nonzero gap, \(|K_h|<2^{r+149}\), so
\(b_h=\sum_{p\mid K_h,p>Y,p\nmid J}1/(p-1)
   \le(r+149)/(25Y)<1/5\). The sum of \(1/d\)
over its nontrivial divisors coprime to \(J\) is at
most \(\exp(b_h)-1\le5b_h/4\). A prime in \(b_h\)
can occur at only one gap \(h\) for this panel pair,
since it is coprime to \(w\) and bigger than \(2L\).
The sum of \(1/(p-1)\) through \(2^{48}\) over **all**
gaps is below \(1/Y+23\log 2<16\). Larger primes
cost at most \((2L-1)(r+149)/(48\cdot2^{48})\).
The total reciprocal divisor sum is therefore below
22. There are at most \(L\) ordered rank pairs per
gap. The cross contribution is at most
\(22m(m-1)L(x+400)^2\), giving
\[
 \frac{\operatorname{Var} C}{\mu^2}
 \le\frac1n\left(\frac{x+400}{x-2}\right)^2
       ((x+400)/3+400+22(m-1)+1).
\]
The final unit covers all endpoint errors. No
independence across ranks or panels is used here.

### Rare slopes, stopping and price

The [wheel product](prime_norm_window_sampler_prefixbank.md)
lies between .032 and .033. Put
\(S=\sum_{p\mid w,p>Y}1/p\). At each odd prime
\(Y<p\le2^{48}\), the [first-moment Fourier bound](prime_norm_window_wheel_twobands.md)
averaged over denominators gives
\(\Pr(p\mid w)\le1/p+2/R+1.402\cdot10^{-10}\).
Expand the progression indicator in additive characters,
whose absolute coefficient sum is one. The reference
slope is affine with step two in a uniform summand of
length \(R/2\). The 61-bit error bound also covers
the [63-bit lower exponent](prime_norm_window_wheel_ordered.md).
For larger primes use the bit length of \(w\). Hence
\[
 ES \le \eta=1/Y+16(1.402\cdot10^{-10}+2^{-100})
                 +(r+149)/(48\cdot2^{48})
         <4.434\cdot10^{-8}.
\]
Outside probability \(1000\eta\), \(\rho\ge.032(.999)\)
by the product inequality. A nonprimitive panel costs at
most \(\eta+2^{-100}\) in probability by a union over
the prime divisors of \(w\) using the uniform \(v\).
This charge lets the reader skip all such panels for free.
The variance calculation above conditions on short draws
alone, before the latter exclusions.

The [exact rational replay](prime_norm_window_wheel_quotients.py)
uses \(.693<\log 2<.694\), the lower endpoint for the
decreasing ratio and the upper endpoint for the increasing
factor in the variance bound. On retained short draws
\(\mu\ge696895898910.72\) and
\(\operatorname{Var} C/\mu^2<.097615917\).
At 320 decimal GB/s a Julian year moves
80,787,456,000,000,000,000 bits. The cap in cofactor
rows is at most .37132410 times the mean. Cantelli's
inequality gives probability at most .19806443 that
these rows fit. Success in the first three panels has
probability at most \(3Lp_+<.21082817\) under the
[prime-rate assumptions](prime_norm_window_wheel_twobands.md).
Reaching any later panel requires finishing the earlier
lists. Adding all exceptions below .00004448 gives
**.40893707** rounded up. Evaluating the same inequality
at 1.37 years gives **.49884402**. This grants free
selection of all live rows. An alternative that reads
only selected coefficient supports, recovers \(b\)
in registers, or treats entire series symbolically
does not satisfy this transfer premise.

Keep the same 5,767,168 ranks, over \(2^{166096620}\)
prime lifts per slot under Dirichlet GRH, seed allowance
20,794,572 bytes, all sampler, execution, repeated-factor,
guard and digit losses and conditional .50947669 floor
if every reply is on time. The physical calendar retains
75 reserve days, 9,400 setup seconds, .0010003 seconds
per original \(2^{23}\) slots, one CPU second and
4,981,829.14 projected T4 seconds for proof and independent
replay. This permits 1,825,270.79 seconds per panel for
all terms, transfers, failures, coefficient generation
and empty searches. Both lower bounds above grant all
those stages except the one counted for free. There
is no demonstrated end-to-end saving against the
[direct .50 projection](prime_norm_window_reciprocal.md)
of roughly 138,222 years on a T4 with a concurrent M4
thread. The next test should count smaller-index-only
or difference-coded rows with immediate coefficient
evaluation and no literal cofactor transfer.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_quotients.py
~~~

The replay factors the complete \(2520L_{10}\) into
\(A\) times its degree-nine tail on passing miniature
labels, comparing the transposed sum with both ordinary
divisor traversal and independent trial prime flags.
All 813 primitive panels agreed. There were 18,769
lower keys up to the pivot, 3,296 nonempty and 20,079
empty rows over the full ranges, including the unit.
Halving the step for the intermediate congruence
introduced 4,234 extra points to filter. Fresh signed
inputs passed on 1,510 primitive panels with 7,235
lower keys and 7,818 coarse extras. The endpoint check
caught 604 and 1,015 nontrivial rank-zero contributions
respectively. At \(A=101,d=2\), factors 23 and 25
share a lower key beyond the pivot.

All 18 exact cycles, 7,794 intercepts and 150 harmonic
controls passed. Eight cycles had offset overlaps,
and all 18 contradicted a variance computed from
independent ranks. The other ten passed the cross-gap
bound. Two low-priority M4 runs including the extended
calendar check used .26 CPU and .29 summed wall seconds,
peak RSS 17,432,576 bytes. No production labels, GPU,
cloud or training were used.
