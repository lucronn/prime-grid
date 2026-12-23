# Entire high-word sums from a short list of Euler powers

## Protocol · 2026-12-20

Use the unsieved [dense family](prime_norm_window_affine.md)
and [ordinary parity](prime_norm_window_gaussian_lifts.md).
Test an alternative to listing the modular Gaussian rows.
Use a single low-priority M4 thread offline. No production
labels, predictive holdouts, GPU or cloud runs.

* Compare the prime-researcher partition identity
  \(H(q)=E(q^6)^3/E(q)\) to canonical square counts
  at \(24n+17\), where \(E\) is Euler's product modulo two.
  Test a dissection according to the exact two-part of the
  even coordinate. Try the first \(J=28,29,30\) terms
  and a common error bound \(2.094396\cdot2^{-J}\) per
  raw slot averaged over the population. Include all
  omitted representations, even those that cancel.
  Compare the infinite expression and each finite stage
  on a fixed prefix of 32,768 coefficients. Require
  counterexamples to freely dropping the valuations,
  changing their shifts or treating all odd marks as primes.
* Draw a fresh uniform low word and include every completion
  of the leading \(w\) bits in each block. Use one
  congruence per question, descending from the least
  significant free bit. Compare every such block and child
  with brute force on miniature dense labels. Test a
  wrong descent and both ends of the geometric sum. Bound
  literal partition access even with cancellation and
  compare the shorter Euler-power expression. Seek a way
  to eliminate the expanded powers before claiming a
  calendar improvement.
* Independently check the agent's pair sieve. Target a
  joint true–true and true–false charge at most \(35.7z^2\)
  for \(z=2^w\rho\), using small-prime corrections through
  1,024. Check every weighted gap and the role of shared
  prime factors on small grids. Price the first odd block
  followed by descent, including a final block with no
  parent query. Charge errors by the number of changed
  positions. Test all three-state words through eight
  positions, including adversarial changes and multiple
  odd descendants.
* For equal widths 14 through 22 find the fewest individual
  scalar calls certified by this bound at each cutoff,
  including exact parity and the shorter \(J=27\) control.
  Require net .50 after the proof and execution debits,
  positive acquisition time, and at most 4,096 blocks.
  Charge 4,660 seconds and 40 seconds per independent
  low word, .0010003 per raw position, 75 reserve days,
  one full proof and a separate replay at the higher
  linear cost. Count all raw slots for the digit cap.
  Keep schedule projections separate from measured times.

### Sharper cutoff before the first parent replay

The independent agent kept the next dyadic bit of the
norm. The actual class is \(1+D\bmod 2D\). This halves
the proposed bound to \(1.047198\cdot2^{-J}\).
Use that constant for the main scan. Keep the original
charge as a sensitivity control and include \(J=26\).
Test the mean number of omitted representations against
the area with explicit lattice error on the toy bands.

For each retained power take a binary section through
its dilation before multiplying. Test whether two
bilateral progressions of pentagonal indices suffice,
with a geometric mask at the divided spacing. Test
omitting one branch and retaining the old spacing.
Charge an explicitly expanded section even when
evaluating a single block.

### Wheel extension after the first checks

Initial parent tests matched the partition coefficients
and the second run matched the sections after correcting
the direction of lookup. The 27-layer bound clears .50.
An agent proposed omitting all slots divisible by small
primes to reduce the false-mark and omitted-point bills.
Put the wheel in the **stride** so that every query is
still one high-completion congruence. For \(W\) the product
of all primes from 5 through 1,024, take
\(U=2^{g-w-\operatorname{bits}(W)}\) as suggested by
the independent sieve calculation. Shorten the underlying
band to \(A=W2^w U\). Compare \(J=20,\ldots,30\)
and exact parity at the same block widths, with at most
4,096 blocks. Require a smaller working cutoff, at most
32.2 for the combined pair multiplier and tests of the
actual wheel density, square tail, random-word cap and
one-congruence descent. Test shortened toy bands with
wheels 5 and 35 against every unconditioned label in the
band. Compare the cost of evaluating all the coefficients
to the available time, including rejected seeds.

## Result

The whole search can use one fixed polynomial in Euler's
series with **25 nonzero terms**. The largest exponent
is \(2^{52}+1\). A question is one coefficient of this
polynomial times a geometric sum. With the small-prime
wheel, 445 independent blocks of \(2^{17}\) positions and
461 such questions suffice for a net **.500729072459**
under Dirichlet GRH and timely evaluation. The price ceiling
is 39,191 seconds per question averaged over the worst
path. Exact, untruncated parity needs 107 questions under
the same proof of success.

The explicit series method exceeds this limit. Even after
taking the low sections and adding every retained term,
the first layer alone contributes at least
\(2^{166096396}\) distinct Euler lookups per position
that no other layer or position repeats in that question.
The achievable discovery time is still unresolved.

## The common series

Write \(E(q)=\prod_{k\ge1}(1+q^k)\) over the binary field
and \(P(i)=i(3i+1)/2\). Euler's identity gives
\(E=\sum_{i\in\mathbb Z}q^{P(i)}\).
For \(N=24h+17\) both coordinates of a representation
are units at three. One is odd, the other divisible by
four. Select their signs uniquely to write \(a=6u+1\)
and \(b=4(3v+1)\). The positive-coordinate count
\(r_2(N)/8\) has parity
\[
 [q^h]H,\qquad H=E(q)\sum_{v\in\mathbb Z}q^{6v^2+4v}
              =\frac{E(q^6)^3}{E(q)} .
\]
Indeed the second series is the Jacobi triple product
\(E(q^{12})\prod_{k\equiv\pm1\bmod6,\ k>0}(1+q^{2k})\).
Removing factors at multiples of two and three and using
Frobenius gives \(E(q^6)^3/E(q^2)\). Another exact formula
is \(\sum_{k\ge0}p(h-3k(k+1))\bmod2\), with \(p\) the
ordinary partition count, zero on negative inputs.

Alternatively let \(j=\nu_2(b/4)\) and choose the sign
so \(b=4\cdot2^j(6v+1)\). Set
\[
 s_j=16\cdot4^j,\qquad c_j=(s_j-16)/24,\qquad
 H_J=\sum_{0\le j<J}q^{c_j}E(q)^{1+s_j}.
\]
This follows from \(h=P(u)+c_j+s_jP(v)\). For \(F=H/E\)
the full series obeys \(F=E^{16}+q^2F^4\), or
\(E^3H=E^{20}+q^2H^4\). The tail is exactly
\(q^{c_J}E(q)F(q^{4^J})\). The same decomposition at any
cutoff lets one build \(H_J/E\) by doubling the number
of layers with one shift and a Frobenius substitution.
The first changed coefficient is always \(h=c_J\).
Use truncation as a probabilistic search rule only.

### Every question is a complete high-word sum

Use \(r=166096404,\ D=2^{r-175},\ X=2^{2r}\),
\(R=2^g=X/(8D)\) and \(N(x)=X+D(3+6x)+1\).
Without the wheel put \(W=1,\ l=0\). With it let
\(W=\prod_{5\le p\le1024}p\) over primes and
\(l=\operatorname{bits}(W)=1417\). Write \(B=W/\varphi(W)\),
respectively 1 or 4.1332488628999. For \(n=2^w\) put
\[
 U=2^{g-w-l},\quad A=WnU,\quad
 x_i=c+W(y+Ui),\quad 0\le i<n .
\]
Choose \(c\) uniformly among residues modulo \(W\)
with \((N(c),W)=1\), and \(y\) uniformly below \(U\).
Use fresh independent inputs across blocks. Each block
has distinct labels. Across the positions together the
law is uniform over all \(A/B\) admissible labels below
\(A\) in the x coordinate. For the wheel \(A/R>.95738\).
A given position alone occupies just one subinterval.

All labels have 100 million decimal digits. No previous
exclusions. The [two-endpoint estimate](prime_norm_window_affine.md)
on \(X<N<X+6DA\) still has error below \(2^{r+30}\)
and \(A>R/2\). Every prime passes the wheel. Thus under
Dirichlet GRH the expected prime count in a block is at
least \(z=nB\rho\), with
\(\rho=(1-2^{-80})3/\log(2X)\). There are over
\(2^{166096549}\) such primes even after shortening
since \(A\rho>2^{166096549}\) for the stated fraction.

With \(h_i=(N(x_i)-17)/24\) and \(L=DWU/4\), one reply is
\[
 [q^{h_{n-1}}]\ H_J(q)\sum_{i<n}q^{Li}.
\]
Exact replies use \(H\). A descent asks for the even
indices of the current block, choosing them if odd and
the others otherwise. The new spacing doubles. The
first free bit fixed is the **least** significant.
On odd input every chosen child is odd, down to one
marked position. Ask for whole blocks until the first
odd answer, with the final block tried without its
parent bit. Credit the last block only if odd. Thus
\(b\) blocks need at most \(b-1+w\) replies.

### Contracting the Euler powers

At \(h=h_{n-1}\) put \(a=h-c_j\), \(s=s_j\).
For the retained layers \(s\mid L\), including at all
descendants. Project to the coefficients congruent to
\(a\bmod s\) before multiplying by the second Euler factor.
Writing \(e=[a]_s\), the required bit is
\[
 [q^{\lfloor a/s\rfloor}]\ E(q)
 \left(\sum_{P(u)\equiv e\bmod s} q^{\lfloor P(u)/s\rfloor}\right)
 \sum_{i<n}q^{iL/s}.
\]
The middle series has exactly two bilateral progressions
of indices modulo \(2s\). In fact \(P(2t+b)\) for
\(b=0,1\) is a quadratic with even leading and odd
linear coefficient, a permutation modulo \(s\).
All exponents are nonnegative. The original lookup
direction matters because the convolution subtracts
the offset from the target.

For the literal partition version no two indices at
different slots can coincide. It would require
\(3(k-k')(k+k'+1)\) divisible by the two-part of \(L\),
of exponent at least \(2r-5-22-1417>r+1\).
The two factors have opposite parity, and both are
smaller than \(2^{r+1}\) in absolute value. Each position
has at least \(2^{r-4}\) partition indices.

For the projected Euler lookup consider only \(j=0\)
and \(0\le u<2^{r-4}\) with \(P(u)=h_i\bmod16\).
Each position supplies \(2^{r-8}\) indices
\((h_i-P(u))/16\). These exceed every argument from
\(j\ge1\), since \(P(u)<X/128\) and
\((X/24-1-X/128)/16>(7X/96)/64\).
A collision even with an unrestricted first-layer term
requires \(2L\mid (u-u')(3(u+u')+1)\). These factors
have opposite parity. For any contributing \(u'\),
\(P(u')<7X/96\) implies \(|u'|<2^r/4\), so both factors
are smaller than \(2^{r+1}\) in absolute value. Hence
\(u=u'\), and the positions agree. The bound survives
all repeated-address XOR cancellation in this expansion.
It leaves open a direct joint operation on the series.

## Counting false marks and missing layers

For these nonsquares the full mark is
\(\tau(N)/2\bmod2\). The [ordinary mark argument](prime_norm_window_gaussian_lifts.md)
shows that a false mark requires \(N=p f^2\), with
\(p\) prime and \(f>1\) coprime to \(6W\).
For \(f\le2^{60}\) apply the same GRH estimate to the
shorter interval divided by \(f^2\). For larger \(f\)
sum \(1/f^2+1/A\) up to \(\sqrt{2X}\) before conditioning.
The upper bound on false density divided by \(B\rho\) is
\[
 \frac{1}{\rho}\left[
 \left(\frac{\pi^2}{9}\prod_{p\mid W}(1-p^{-2})-1\right)
 \frac{3}{(2r-120)\log2}
 +2^{-141}(1+60\log2)+2^{-60}+2^{-170}\right].
\]
Use \(\alpha=.096623\) without the wheel and .00013
with it. Both are rounded upward.

### Tail geometry

Let \(T=2^r,\ Y=X+6DA,\ K=4\cdot2^J\).
Use \(b>0\) divisible by \(K\), and for this count take
the sign \(a=1\bmod8\). For fixed \(b\) the congruence
\(a^2=1+D-b^2\bmod 2D\) selects one class modulo \(D\).
Of the four odd roots modulo \(2D\), two have this sign
and differ by \(D\). Both coordinates must be units
modulo three. The total signed horizontal length
\[
 f(b)=2\left(\sqrt{(Y-b^2)_+}-\sqrt{(X-b^2)_+}\right)
\]
has integral \(3\pi DA\) and variation below \(4T\).
There are two horizontal classes modulo \(3D\) and the
vertical density is \(2/(3K)\). This gives
\(\pi A/(3\cdot 2^J)\) points before the wheel. The
rounding error is bounded by
\(8T/(3D)+4(T/K+1)\), using the two signed intervals,
the discrepancy at most one of vertical counts, and
\(Y<7X/4+1\). For the horizontal roundings the number
of allowed vertical coordinates is at most
\(2\sqrt Y/(3K)+1<T/K+1\).

The wheel is too large for a horizontal error of order
\(W\) at each height. Use upper Bonferroni through order
16 on the forbidden primes. For \(p=1\bmod4\) the
forbidden fraction in a full pair of residues is
\(u_p=(2p-1)/p^2\), otherwise \(u_p=1/p^2\).
For a subset of \(k\) primes of product \(d\), a fixed
height has at most \(2^k\) forbidden roots modulo \(d\)
satisfying all those congruences. The exact mean number
of roots over one period in height is \(d\prod u_p\).
The height progression is coprime to \(d\). Its weighted
prefix discrepancy from the mean times length is at most
\(2d\,2^k\) by a period of \(3d\) on \(b/K\), with two
allowed classes per three. Partial summation against
\(f\) and the factor \(2/(3Dd)\) therefore cost at most
\(16T\,2^k/(3D)\). The horizontal rounding cost is at
most \(4(T/K+1)2^k\). Summing these errors uses
\(\sum_{k\le16}2^k\binom{170}k<2^{92}\).
The main fraction is bounded by
\[
 \prod_{p\mid W}(1-u_p)+\frac{(\sum_{p\mid W}u_p)^{17}}{17!}
 <.23018299606593.
\]
After division by \(A/B\), the expected number of changed
marks per block is at most
\(\epsilon=n B c_*2^{-J}\). Use \(c_*=1.047198\)
without the wheel. With it the replay uses the displayed
product bound times \(\pi/3\) plus \(2^{-65}\), below
.241047069808. This includes every omitted point and
allows several changes in one block. Nothing here
requires independent marks or equidistribution of prime
representations in the annulus.

## Second moments with a common low word

Let \(C,F_0\) count primes and false full marks in the
block. The required upper bound is
\[
 {\mathbb E}\,[C(C-1)+CF_0]\le K_2 z^2.
\]
Take \(K_2=35.7\) without the wheel or 32.064 with it.
Here the pair sieve is used to bound the probabilities.
No primes up to its large formal level are generated.

Fix \(c\), positions with nonzero gap \(h\), and the
square divisor \(f^2\) in the second label, including
\(f=1\) for a pair of primes. First take \(f\le2^{100}\).
The divisibility selects one class of \(y\bmod f^2\).
The two prime forms on that class have strides \(6DW f^2\)
and \(6DW\). If \((h,f)>1\) the first label cannot be
prime. At each \(p\nmid6W\) the number of forbidden
roots is \(\nu_p=1\) for \(p\mid hf\), two otherwise.
The proposed primes exceed \(Z=2^{\lfloor\log_2 U/2\rfloor-200}\).
Here \(\lfloor\log_2 U/2\rfloor\) means half the bit
exponent rounded down. The [additive large sieve](prime_norm_window_mobius.md)
bounds the count by
\[
 \frac{U/f^2+1+Z^2}{G(Z)},\qquad
 G(Z)=\sum_{\substack{d\le Z,\ (d,6W)=1\\d\ {\rm squarefree}}}
              \prod_{p\mid d}\frac{\nu_p}{p-\nu_p}.
\]
The numerator is at most \((1+2^{-190})U/f^2\).

Expand each local weight as \(\sum_{a\ge1}(\nu_p/p)^a\).
For product \(ab\le Z\), require \((a,6W)=(b,6Whf)=1\).
The harmonic weights \(1/(ab)\) on these pairs fit inside
\(G\) by grouping on the radical of \(ab\). At a two-root
prime \(2^k\ge k+1\) covers all splits of exponent \(k\).
At a one-root prime only the first factor is allowed.
Stripping the forbidden prime parts from the unrestricted
harmonic sum costs at most
\[
 (3B)^2 \prod_{\substack{p\mid hf\\p\nmid6W}}\frac{p}{p-1}.
\]
The unrestricted sum exceeds \(\log^2 Z/2\) by integrating
the decreasing harmonic summands. For \(h>0\) the relative
weights of gaps are \(2(n-h)/(n(n-1))\). The chance that
\(d\mid h\) is at most \(1/d\) by balanced residue counts.
Expanding the product in positive divisibility indicators
therefore charges at most \(\exp(1/1024)\) for primes
above 1,024 in \(h\). For the wheel, summing \(f^{-2}\)
with its extra factors costs at most
\[
 \prod_{p>1024}\left(1+\frac{p}{(p-1)(p^2-1)}\right)
 \le\exp((1+1/1024)/1024).
\]
For larger \(f>2^{100}\) use
\(B(2^{-100}+2^{-170})\) averaged over the whole band.
Indeed each second position has \(n-1\) possible partners
and all second positions together are uniform over the
admissible population. This avoids applying a single-label
tail estimate conditionally on \(c\). With the smallest
allowed \(Z\) these bounds give \(K_2<32.063236\)
before rounding up to 32.064.

Without a wheel, fully expand the squarefree local factors
from 5 through 1,024 first. Reserve 10,240 bits of \(Z\)
to fit their product and exclude them from both harmonic
factors. After inversion the local multiplier is
\(p(p-\nu_p)/(p-1)^2\). At \(f=1\) it is
\(p(p-2)(1+1_{p\mid h}/(p-2))/(p-1)^2\). The same
divisibility bound gives a combined average at most one.
A prime in \(f\) costs an additional factor of at most
\(p/(p-1)\) relative to this **average bound**. To see
this, omit its gap factor entirely and use \(p/(p-1)\)
for every gap, including impossible ones. The sum over
all \(f\) is bounded by
\((\pi^2/9)\prod_{p\ge5}(1+1/(p^2(p-1)))<1.113529\).
The leading constant including large gap primes is
below 32.039263. Together with the tail this yields
35.676633 before rounding.

## Decision rule and price

In a block with full marks let a good outcome mean
odd parity and a prime selected by descent. A bad outcome
means odd parity and a composite selection. The indicator
of a good outcome dominates \(C-C(C-1)-CF_0\), which
is positive only for one prime with no false mark.
The bad indicator is at most \(F_0\). Their probabilities
are bounded below by \(G_0=z-K_2 z^2\) and above by
\(B_0=\alpha z\), respectively.

Suppose truncation removes a good outcome with probability
\(u\) and creates a bad outcome with probability \(v\).
The intersection needs at least two changed positions,
because parity stays odd while the selected leaf changes.
Either event alone costs at least one. Hence
\(u+v\le\epsilon\). For \(b\) independent blocks with
good and bad probabilities \(t,d\), the credit
\[
 S(t,d)=\frac{t}{q}(1-(1-q)^b),\qquad q=t+d,
\]
increases in \(t\) and decreases in \(d\), by conditioning
on the first block. For a lower bound take
\(t=G_0-u,\ d=B_0+\epsilon-u,\ 0\le u\le\epsilon\).
If \(G_0-\epsilon\le B_0\) this certificate cannot exceed
one half. Otherwise put \(a=G_0-B_0-\epsilon>0\) and
\(H_b(q)=1-(1-q)^b\). Then \(S=(1+a/q)H_b(q)/2\).
The derivative has the sign of
\[
 1-\frac{a}{q}\left(\frac{H_b(q)}{qH_b'(q)}-1\right).
\]
The ratio in parentheses before subtracting one is
the average of \((1-q)^{-j}\) for \(0\le j<b\).
Its Taylor coefficients are nonnegative and its constant
is one. Thus a minimum occurs at one endpoint in \(u\).
Test both and debit .002002 execution risk,
\(2^{-260}\) digit risk and \(2^{-78}\) for wheel seeds.

For each wheel block allow 512 independent 1,417-bit
draws to select the first residue below \(W\) avoiding
the one forbidden class per prime. A draw succeeds with
probability \(W/(B2^{1417})>1/(2B)\). Failure is below
\(2^{-90}\) per block, including every retry in the price.
The \(g-w-1417\) bits of \(y\) are independent. The
[proof digit argument](prime_norm_window_affine.md)
applied before selection has risk at most
\(2Bbn\exp(-2\cdot2^{34}/g)\), since the surviving band
has proportion at least \(1/(2B)\) and all positions
together give its uniform law. Each priced schedule
satisfies the cap. One worst-case input with all retries
uses under 20.86 MB. At the exact wheel crossing the
total cap is 1,876,732,290 bytes. At 25 terms it is
9,279,398,545 bytes. Inputs may be generated one at a time.

The table minimizes **individual congruence questions**
on the declared equal-width grid. The previous block count
is below .50 at each winner. A single sum over unrelated
congruences has a different price.

| Wheel | Layers | Width | Blocks | Questions | Net floor | Seconds left |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| none | 27 | 18 | 877 | 894 | .50009256 | 15,865,142 |
| none | 28 | 19 | 248 | 266 | .50069281 | 18,921,349 |
| none | exact | 20 | 109 | 128 | .50084012 | 19,590,382 |
| 1,024 | 25 | 17 | 445 | 461 | .50072907 | 18,067,167 |
| 1,024 | 26 | 18 | 182 | 199 | .50100874 | 19,313,887 |
| 1,024 | 27 | 18 | 121 | 138 | .50212570 | 19,616,583 |
| 1,024 | 30 | 18 | 93 | 110 | .50068085 | 19,755,525 |
| 1,024 | exact | 18 | 90 | 107 | .50044518 | 19,770,411 |

Without the wheel 26 layers failed. With it 20 through
24 failed. Doubling the original unsieved area charge
moves each truncated crossing up one layer. The wheel
increases the raw prime rate by about 4.13 and reduces
the false-mark debit. The direct prices already include
deeper sieving, so these gains cannot be multiplied
into the direct search model.

Allow 365.25 days, 75 days reserve, 4,660 setup and 40
input seconds per block, one CPU handoff second and
.0010003 seconds per slot. Charge the two separate Euler
proofs at bases 3 and 6 including the discriminant check
and T4 handoffs, each with 332,192,807 squares at
.0066899224 seconds, 83,179,363 small products capped
at two or three .001-second actions respectively.
These are assumed prices. Remaining seconds must cover
acquisition, decoding, rejected work beyond the listed
charges and all transfers. At 320 GB/s even spreading
the one-bit lookups over the whole year gives below
\(2^{67}\) bits. Every explicit expansion above misses
the ceiling.

## Reproduction and challenge

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_fibres.py
~~~

The [replay](prime_norm_window_fibres.py) compared
32,768 direct counts and both expansions, finding 9,117
odd coefficients, including 1,219 composite marks.
Wrong valuation shifts changed 13,980 bits. The first
parent run advanced the coefficient instead of subtracting
the geometric offset in the section check. Correcting
the convolution direction gave 797 complete block checks
and 2,326 section matches. Missing a branch failed 507
checks and keeping the original spacing failed 352.
Omitting low or high endpoints changed 194 or 210 bits.
All 420 toy wheel blocks over nine bands agreed, including
164 odd blocks. All 4,592 protected first-layer and
149,569 partition addresses passed the disjointness checks.

There were 504 gap tests, 1,871 local-root checks, 40
impossible overlaps and 32 annulus tests. The decoder
matched 6,654 words and 59,487 one-step or identical
changes. Reversing the address bits failed 34 times.
Independent prime-researcher calculations checked the
partition and quartic identities on 4,096 coefficients,
36 wrapped masks, 24 annulus examples, all 65,808 paired
masks of sizes 2, 4 and 8, both sieve constants, the
unsieved adjacent crossings and an order-20 wheel bound.
These checks use mathematical identities and exact counts.
No small-sample frequency was extrapolated.

Four timed parent runs including the initial failure
used 3.88 CPU seconds, 4.11 summed wall seconds and
65,699,840 bytes peak RSS. The timed agent checks added
about .36 CPU seconds plus small scalar calculations.
The [direct calendars](prime_norm_window_affine.md)
remain the working estimates. No qualifying discovery
under the December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules).

Next test a direct recurrence for the one requested
coefficient using \(E^3H=E^{20}+q^2H^4\). Push the
geometric polynomial through this equation before
expanding any Euler support. Track all auxiliary shifted
coefficients and the original clip through successive
sections. Compare exact parity to the first-layer
polynomial with the stated error debit.
