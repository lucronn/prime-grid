# Sharing one dyadic inverse across the search

## Protocol · December 20, 2026

The [binary line](prime_norm_window_wheel_binaryline.md)
shares horizontal data, but each panel still selects
its own residue. Draw one common uniform low word
\(v_0<2^s,\ s=110729000\), and independent uniform
\(t_j<2^{w-s}\) with replacement, \(v_j=v_0+2^s t_j\).
Keep the same ranks, stride, digit bounds, no initial
sieve, post-screen through 65,536, proof, independent
replay, execution losses, reserve and hardware. Charge
the shorter random tape and a high-word lookup. Test
whether dependence permits a .50 bound with a single
horizontal inverse per supplied vertical for **all**
panels. Do not credit an implicit vertical iterator.

1. With \(B=2^{a-2},\ M=B2^s,\ L=2^{2r-6}\),
   write \(F_*=F_0+Bv_0\). Fold the positive horizontal
   coordinate to \(x=3|4n+1|\). Invert \(2n^2+n\)
   modulo \(M\) once per vertical. Require a unique
   centered solution in the physical clip, then divide
   exactly to select the high word, with every repeated
   occurrence, and the rank. Compare to direct positive
   counts on two disjoint miniature sizes with several
   prefixes, ranks at both endpoints and empty classes.
   Test omissions of folding, quotient correction and
   duplicate handling. Include an independent supplied
   coordinate pilot. Count the full vertical search.
2. Extend the [smooth character estimate](prime_norm_window_gap.md)
   to each full intercept interval at fixed rank. Use a
   log taper of width \(2^{-256}\). Restrict Parseval to
   the shared classes and require the total expected
   prime deficit below \(2^{-800}\). Preserve the
   unconditional pair and late-mark estimates by uniform
   marginals. Compare a chord over the whole range of
   pair losses with a chord restricted by a uniform
   conditional two-form Selberg square on \(w-s\) bits.
   Test both against mixtures of prefixes. An illegal
   substitution of the averaged score must fail.
3. Check the independent suggestion to recover discarded
   local mass in both Selberg sums by introducing one
   squarefree factor with local weight \(1/(p(p-2))\)
   at every ordinary prime. Bound its expected log and
   test the harmonic lower bounds in dimensions one
   and two. Require exact local identities for ordinary,
   excluded and coalescing roots. Average across
   triangular gaps including noncoprime roots. Check
   explicit sums over short gaps, local finite ranges
   and the missed-root control. Reprice the earlier
   independent design with identical improvements.
4. At continuation up to \(5/9\), test composite-pair
   penalty \(1/4\), mixed penalty \(1/2\), and the pure
   prime pair penalty one. Also test the smallest
   coefficient at cap .53. Select by the largest seconds
   per rank on the same panel grid as the binary line.
   Compare a full chord, restricted chord, independent
   control and the original independent bound. Verify
   the first crossing and its predecessor, the price
   at fixed matched throughput, shared and 80/20 prices,
   and the price per supplied vertical. Show the cost
   of one full exact lookup and all draws. Preserve
   failure cases. One low-priority M4 thread, under two
   CPU seconds for the parent trials. No GPU, cloud,
   production draw, training or fitting.

## Result

One centered inverse serves every panel for each supplied
vertical. At the best sufficient price on the grid, **110
panels of 509,479 ranks** reach a .500000121194 conditional
floor. The first feasible design uses 108 panels of 519,443.
The [independent pilot](prime_norm_window_wheel_prefixpilot.md)
was 44.35× and 79.59× faster at 108 panels on supplied
miniatures. The literal count of vertical inputs still
exceeds \(2^{166096409}\). The [block calculation](prime_norm_window_wheel_skipblocks.md)
addresses this separate cost.

### Exact common inverse

Here \(M=2^{221459963},\ n_h=w-s=110732835,\ L/M=2^{n_h+4}\).
Use the actual integer \(F_*\), which can exceed \(M\).
Write \(P(n)=2n^2+n=(x^2-9)/72\) for \(x=3|4n+1|\).
The signed convention bijects onto the positive odd multiples
of three. For distinct \(n,n'\), the quotient of differences
is \(2(n+n')+1\), always odd. This proves permutation at
every dyadic width. Newton correction with derivative
\(4n+1\) doubles the number of correct bits because the
residual quadratic term has twice the correction valuation.

For every allowed \(y\), solve \(P(n)=F_*-U_y\bmod M\)
with \(-M/2\le n<M/2\). The omitted values have
\(P(n)\ge M^2/2-M/2>HL\). Reject \(P(n)\ge HL\).
Compute the signed quotient and ordinary remainder
\[
    (P(n)+U_y-F_*)/M=i(L/M)+t,\quad 0\le t<L/M .
\]
Reject unless \(0\le i<H,\ t<2^{n_h}\). Locate **all**
panels with this high word and toggle their rank tag at
\(i\). A negative quotient gives a negative rank. With
\(F_*<L\), a result for the previous rank cannot be used
as a positive hit. Repeated high words repeat the same
panel contribution. The sampling law allows this event.

### Conditional mean

Conditional on the shared low word the panel draws are
independent. The single-panel mean can depend on that word.
For each fixed rank take the same endpoints across all
classes, from \(A_i=X+1+3D+iJ\) through \(A_i+I\)
with \(I=18D2^w=18X/256,\ Y=2^{2r+20}\). Use modulus
\(m=18D2^s\), with \(2^s\) distinct reduced classes,
each containing \(2^{n_h}\) choices in the half-open band.
The endpoints and modulus are below \(Y\).

Put \(\delta=2^{-256}\). Multiplicatively convolve the
indicator of \([A_i,(A_i+I)e^{-\delta}]\) with the log
uniform density on \([1,e^\delta]\). The result is at most
one, vanishes at the endpoints and loses at most \(4\delta
Y/I<2^{-230}\) of the mass. Apply the [smoothed explicit
formula](prime_norm_window_gap.md) under Dirichlet GRH.
The first 257 zero bands and the tail cost at most
\((257\cdot48+194)2^{28}\sqrt Y\). Removing prime powers
costs at most \(\sqrt Y\log Y\) by grouping bases.
Trivial zeros and induced powers of two and three fit
the slack in \(2^{43}\sqrt Y\) per character.

The main term divided by \(2^{n_h}\log Y\) is at least
\(p_-=3/\log Y-2^{-200}\). By Parseval the **sum** of
squared character-expansion errors over the classes is
at most \(2^{86}Y\). Restrict to the specified classes,
divide by their count and normalize. For conditional
prime probability \(p_i(v_0)\),
\[
 \lVert(p_--p_i)_+\rVert_2
 \le 2^{43+10-27+r-w+s/2}=2^{-905}.
\]
Thus the total mean loss over the entire grid is below
\(2^{-877}\). Charge \(2^{-800}\). This argument gives
a random-prefix guarantee. Every unconditioned \(v_j\)
still supplies over \(2^{w-27}\) prime lifts per rank.

### Two upper estimates for one pair

Use the [compatible square roots](prime_norm_window_wheel_binaryline.md)
\(f=c a_1,\ g'=c b_1,\ c=(f,g'),\ c^2\mid l,\ e=l/c^2\)
at rank gap \(l\). As before allow \(1\) for a prime
and roots through 65,536 for early composite marks.
Let \(R\) multiply \(p/(p-1)\) at prime divisors above
three. Use the [Selberg diagonalization](prime_norm_window_translates.md)
with \(h(p)=\rho_p/(1-\rho_p)\), normalizer
\(\sum_{d\le Z}\mu^2(d)h(d)\) and coefficients bounded
by one. In both versions omit impossible nonreduced pairs.

* For the marginal first-prime square retain
  \(Z=2^{27682515}\), the same progression error, and
  \(h(p)=1/(p-2)\) off \(6a_1b_1e\). Omit \(6a_1e\).
  At \(p\mid b_1\) the density \(1/p\) gives
  \(h(p)=1/(p-1)\). The first prime already costs
  \(R(b_1)\). Here \((a_1b_1,e)=1\) for possible pairs.
* For **every** prefix, use a two-form square directly
  on the \(2^{n_h}\) high choices. Each compatible
  class has modulus \(c^2a_1^2 b_1^2\) on this index.
  At \(p\ge5\) the two linear forms have two forbidden
  roots except at \(p\mid a_1b_1e\), where one remains.
  Thus \(h(p)=2/(p-2)\) or \(1/(p-1)\). Omit two and
  three. Use \(Z'=2^{55366217}\). A simultaneous prime
  pair exceeds the sieve cutoff in both slots. Each
  divisor pair \(d,d'\) requires at most
  \(2^{\omega(d)}2^{\omega(d')}\) residue counts.
  The floor error after summing over roots is at most
  \(2^{32}Z'^2(1+\log Z')^2/2^{n_h}<2^{-318}\) per
  rank pair, since \(2^{\omega(d)}\le\tau(d)\).

### Recovering the harmonic factors

Use dimension \(d=1\) or 2, and write \(Z_d=Z,Z'\)
respectively. At every ordinary prime put
\(c_p=1/(p(p-2))\). A squarefree auxiliary factor \(k\)
on ordinary primes may overlap with any of the \(d\)
harmonic variables. The identity
\[
 (1+c_p)(1-1/p)^{-d}=1+d/(p-2)
\]
shows that grouping by the radical of their product
never exceeds the normalizer. At an exceptional allowed
prime retain just one harmonic variable. Strip excluded
primes from the harmonic sum, costing \(3R(a_1e)\) in
dimension one and \(9R(a_1b_1e)\) in dimension two.
This follows by expanding the removed geometric series
without the product cutoff. Before stripping, the sums
through product \(U\) are at least \((\log U)_+^d/d!\)
by integrating reciprocals over the product region.

Normalize the squarefree weights by \(\prod(1+c_p)\).
Under this law
\[
 E\log k\le\sum_{j=4}^{\infty}\log(j+1)/j^2
 \le \log(5)/16+\log(5)/4+\log(5/4)<1 .
\]
Jensen on \((\log Z_d-\log k)_+^d\) therefore replaces
\(\log Z_d\) by \(\log Z_d-1\) and retains the whole
product. The inverse product supplies
\(\omega_p=1-1/(p-1)^2\) at ordinary primes. At a prime
outside \(6a_1b_1\) the remaining gap weight is
\(\omega_p+(p/(p-1)-\omega_p)[p\mid e]\). Its average
majorant is **one**. Expand in nonnegative coefficients
and use the triangular gap bound for \(c^2d'\mid l\),
including divisors \(d'\) sharing primes with \(c\).
The factor \(c^2\) cancels. Finite truncation of the
ordinary product gives the same upper bound when the
cutoff includes the prime divisors of the gaps. At a
prime dividing \(a_1b_1\) keep \(p/(p-1)\).

The three Euler products now have \(A_p=1\) in the
binary-line formulas. With its same conservative log
tails through 65,536, \(C_0=1,\ C_1<1.113577104802,\)
\(C_2<1.238749036752\). At the .53 cap, the score
\(j-\binom j2-jk/2-\gamma\binom k2\) requires
\(\gamma=59/282\) at one prime and three early composites.
At total four the other scores are no higher, and adding
marks cannot raise them. The alternative \(\gamma=1/4\)
allows \(5/9\). Set \(C=C_1+\gamma(1+C_2-2C_1)\).

### Averaging the continuation bound

Let \(b\) denote the conditional expected pair penalty
at a given prefix, \(A=Hp_-\). The two estimates give
\[
 E b\le B_0=\binom H2\left(\frac{3p_+ C}{\log Z-1}
  +2^{-300}\right),\qquad
 0\le b\le B_*=\binom H2\left(\frac{18 C}{(\log Z'-1)^2}
  +2^{-300}\right)<A.
\]
For \(g\) conditional independent panels and cap \(d\)
put \(F(x)=\min(d,1-(1-x)^g)\). The score gives conditional
success at least \(F(A-b)\) less \(g\) times the conditional
mean deficit, since the capped continuation is \(g\)-Lipschitz.
At a negative score bound one may always use zero. Concavity
gives the averaged lower bound
\[
 (1-B_0/B_*)F(A)+(B_0/B_*)F(A-B_*)-2^{-800}.
\]
Inserting \(B_0\) directly inside \(F\) has the wrong
Jensen direction. The wider chord uses \(B_*=A\).
Deduct .002002 and \(gH(b_{\rm late}+2^{-67}+2^{-293})\)
from the [original charge](prime_norm_window_wheel_binaryline.md).
The restricted chord has constant mixing weights and is
concave in \(H\). For the wide chord, multiply \(F(A)\)
by a positive decreasing linear function, also giving
concavity. All failed terminal cells were still increasing.
Bisection at passing cells verifies the first integer.

### Matched annual costs

Use the same one T4 and concurrent M4 thread, 75 reserve
days, 4,999,095.757407 seconds for one guarded base-3
proof and independent base-6 replay, 9,411 seconds per
panel including both screens and one reply, .0010043
seconds per position and the previous transfer charges.
Generate \(s+gn_h\) bits at 1 GB/s and transfer at
320 GB/s. Charge sorted offsets of eight bytes per panel
and up to \(2g\lceil\log_2 g\rceil\) full packed key
reads at 1 GB/s, including a possible extra boundary
byte. At 110 panels this is 21,316,073,240 bytes read.
An exact lower-bound lookup can take seven comparisons
of up to 13,841,606 bytes apiece plus the scan through
any equal keys. Every such read, full inverse, square,
correction, retry and transfer must fit the remaining
service price.

| Design | Panels | Ranks per panel | Total ranks | Seconds per rank |
|---|---:|---:|---:|---:|
| Earlier independent | 108 | 519982 | 56158056 | .3384325253 |
| Refined independent | 107 | 522263 | 55882141 | .3402768844 |
| Wide chord | 124 | 456620 | 56620880 | .3329981648 |
| Restricted, \(5/9\) | 110 | 509492 | 56044120 | .3387863932 |
| Restricted, .53 | 110 | 509479 | 56042690 | .3387950634 |

At 107 panels of 524,287 the .53 floor is .499821711684.
At 108 it first passes at 519,443, .499999802574 to
.500000432621. The highest price occurs at 110 panels,
.499999477845 to .500000121194, where \(A=.00663791718047\),
\(B_0=.00029504147965,\ B_*=.00177018633302\).
Tape is 1,536,417,607 bytes. Remaining time is
18,986,986.710332 seconds, 37.267457 per shared row or
29.813966 shared plus .067759013 per individual position.
Matching the original price would save .06438% of a year,
1.00064×. Matching the refined independent price costs
another .26315% of a year. Sharing needs 1.004374×
per-position throughput to break even against that plan.

The vertical count in the common clip has binary logarithm
166096409.894369 to six decimals, using
\((2/3)\sqrt{HL}+O(1)\). The implied allowance per vertical
is below \(2^{-166096385}\) seconds. The model cannot
supply a physical time reduction without a different way
to generate these matches.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_prefix.py
~~~

The [replay](prime_norm_window_wheel_prefix.py) checked
24,384 verticals, 336 counts and 252 matched sites including
126 duplicate contributions. There were 252 negative
quotients. Dropping the signed fold lost 120 hits and
dropping the carry changed 28 panel vectors. The tests
included 48 small normalizers, 72 weighted gap checks,
400 continuation cases and 189 strict counterexamples to
substitution of the average. A separate implementation
checked every panel count from 96 to 512, the optimum,
neighboring cells and proof constants. The second parent
run added the packed-read alignment allowance. Two M4
runs took .42 CPU and .46 wall seconds, peak RSS
23,134,208 bytes. No fitting, GPU, cloud or production draw.
