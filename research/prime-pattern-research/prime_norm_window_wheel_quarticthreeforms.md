# Three ordinary counts with a shared cutoff

## Protocol · December 20, 2026

The [primitive parity](prime_norm_window_wheel_quarticgaussian.md)
is exact, but requiring coprimality couples the axes. Ordinary
parity admits false positives on squares times primes. Test the
prime-researcher agent's alternative for nonsquares \(N=1\bmod8\).
Use the positive counts for \(x^2+y^2,\ x^2+2y^2,\ x^2-2y^2\),
with \(x\) odd, and \(2y<x\) in the last case. Predict their
sum is three exactly for primes. Combine them as one coefficient
of a triangular series times \(z^{2w^2}+z^{w^2}+z^{-w^2}\)
summed over positive \(w\) with \(w^2\le (N-1)/8\). Derive the
corresponding weighted divisor sum. Test a single cutoff at
\(X^2\) in both signs of the [quartic panel](prime_norm_window_wheel_quarticdual.md).

* Check every nonsquare \(1\bmod8\) from 9 through 65,536.
  Use positive coordinate counts, triangular arithmetic and the
  divisor formula independently, with FLINT primality checks.
  Require a composite counterexample to each two-count subset,
  ordinary parity and loss of the strict real wedge. The agent
  checked through 8,192 and supplied three signed quartic examples
  at \(a=8\). Retain these controls, plus every allowed row at
  \(a=8,9\) with \(v\) in −239, −137, −13, −11, −7, −5, 1,
  3, 5, 7, 11, 13, 137, 239. Use the physical alternating sign.
* Fix \(X=2^a,\ A=X^2+tX/2\). Try a common upper limit
  \(W=\lfloor H/2\rfloor+44\) on \(w\), where
  \(H=\lfloor2^{2a-1}\sqrt2\rfloor+
  t\lfloor2^{a-2}\sqrt2\rfloor\).
  An unintended negative-square term must have positive odd
  \(j=4w-x\le177,\ h=x-2w,\ |h-H|\le88\), and
  \(2h^2=N+j^2\). Compare full fringe enumeration and this
  criterion on every \(v=-239,\ldots,239\) at both signs and
  \(8\le a\le13\). The agent saw two extra terms for a similar
  cutoff at height eight. Retain nonzero controls. Check both
  inequalities and the number of corrections through height 100.
* On the 26-bin physical strip, try to certify zero corrections
  for **all** signs and all 479 multipliers from one binary
  prefix of \(\sqrt2\). First test the necessary congruence
  modulo \(2^{64}\) for every possible \(h\), independent of
  \(v\). Independently check a second necessary condition from
  the fractional part of the linearized real square root if
  feasible. Require at least one exact replay path with no
  misses on injected hits. A remaining possible hit requires
  the exact correction or a reported unresolved case.
* Check a deterministic primorial modulus for each count after
  TF17, and a random single-word modulus for their sum. Bound
  the chance of **any** false acceptance over the entire fixed
  panel without assuming a square-divisor law. Price a single
  retained proof with the full independent replay, preparation
  and reserve, using the observed TF17 and TF18 counts and
  pessimistic primary timing. Solve for the maximum acquisition
  time needed to reach .50 in a year. Give no speed credit
  unless a practical coefficient evaluator exists.

Use a low-priority M4 thread and one temporary GMP constant
for the physical comparison. No GPU, cloud, large prime tests,
holdout fitting or new sieve. Cap the physical work at one
full constant generation, estimate cost on a smaller prefix
first and preserve time, memory and all controls.

## Exact criterion

Take an odd nonsquare \(N=1\bmod8\). Write \(R_1,R_2,R_3\)
for the three counts in protocol order and \(S=\sum R_i\).
Then **\(S=3\) if and only if \(N\) is prime**.

For discriminants \(D=-4,-8,8\), with quadratic character
\(\chi_D\), respectively,

\[
  R_D=\tfrac12\sum_{d\mid N}\chi_D(d)
      =\sum_{d\mid N,\ d<\sqrt N}\chi_D(d).
\]

Indeed the full sum counts ideals of norm \(N\). A split
prime of multiplicity \(e\) contributes \(e+1\), an inert
prime contributes one for even multiplicity and zero for odd.
All three rings have class number one by Minkowski's bound
(the bound is below two in each case). In the imaginary cases
each pair of conjugate ideals gives one positive representative,
using the odd coordinate first for the Gaussian form. For the
real ring, the norm −1 unit \(1+\sqrt2\) permits a positive
norm generator. Make both real embeddings positive. Multiplying
by \(3+2\sqrt2\), the least totally positive unit greater
than one, and conjugating gives exactly one ratio
\(1<(x+y\sqrt2)/\sqrt N<1+\sqrt2\). This is precisely
\(0<2y<x\). The endpoints require a square or twice a square.
An ideal fixed by conjugation also requires a square here.
Complementary divisors agree modulo eight since every odd
unit modulo eight is self-inverse.

Thus all three counts have the parity of \(\tau(N)/2\).
A sum of three forces three positive odd counts, each one.
Exactly one prime then has odd multiplicity. That prime splits
in all three rings and has multiplicity one. Each additional
prime would have to be inert in all three, impossible since
the three character values multiply to one. Conversely every
prime in this class has three singleton counts. The
[quartic height proof](prime_norm_window_wheel_quarticgaussian.md)
supplies the nonsquare condition for every multiplier here
at \(a\ge8\).

### Two shared coefficient formulas

Set \(M=(N-1)/8,\ T_u=u(u+1)/2\). Substituting \(x=2u+1\)
forces \(y=4w,2w,2w\), respectively. In the real case the
wedge is equivalent to \(8w^2<N\). Therefore

\[
 S=[z^M]\left(\sum_{u\ge0,\ T_u\le2M} z^{T_u}\right)
   \left(\sum_{1\le w\le\sqrt M}
          (z^{2w^2}+z^{w^2}+z^{-w^2})\right).
\]

There is also one common Lambert sum for the entire exponent,
including **both** cubic signs. Every factor pair straddles
\(X^2\), \(X=2^a\). Otherwise write the pair as \(X^2\pm u\)
and \(X^2\pm w\) with the same sign and \(u,w>0\).
For plus, \(u+w\le(N-X^4)/X^2<2X\). For minus,
\(u+w\le2(X^2-\sqrt N)<2X\). Thus \(uw<X^2\) while
\(uw=1\bmod X^2\), forcing \(u=w=1\). This requires
\(tX+v=\pm2\), impossible for \(|v|\le239\). Consequently

\[
 S=[q^N]\sum_{\substack{1\le d<X^2\\ d\ {\rm odd}}}
 (4[\,d=1\bmod8\,]-1)\frac{q^d}{1-q^d}.
\]

This extends the [positive cut](prime_norm_window_reciprocal.md).
Weight one gives \(\tau(N)/2\), itself a singleton criterion.
The theta representation removes the coprimality test, while
the divisor version clarifies why the counts agree.

### A common triangular cutoff on the actual panel

Write \(B=A/(2\sqrt2)\). From \(\sqrt{8M}>X^2-X\),

\[
 |\sqrt M-B|\le
 \frac{239.25}{2\sqrt2(2-1.5/X)}<42.47,\qquad
 |H-2B|<2.
\]

Thus \(B+42.5<W<B+45\) (the lower estimate uses the
half-step rounding). For all \(v\) take the triangular
cut at \(2W^2\), and use all \(1\le w\le W\).
Only an out-of-wedge real term can change the answer. For
such a term \(x^2=N+8w^2,\ w>\sqrt M\). Put
\(j=4w-x,\ h=x-2w\). Then \(j>0\) is odd and

\[
 j=\frac{8w^2-N}{4w+x}<2(w-\sqrt M)<177,\qquad
 2h^2=N+j^2,\quad w=(h+j)/2,\quad x=2h+j.
\]

Here \(x>4\sqrt M\). Comparing squares with \(A/\sqrt2\)
bounds \(|h-A/\sqrt2|\) by
\((239.25+(1+177^2)/X^2)/(\sqrt2(2-1.5/X))<86\),
so \(|h-H|<88\). The [small replay](prime_norm_window_wheel_quarticthreeforms.py)
checks all 177 shifts at each sign and exponent 8 through 100,
using \(2h^2-1\bmod X^2\) to recover the only possible
\(j^2\) and then \(v\). Direct enumeration of 253,294 fringe
terms at exponents 8 through 13 agreed. Both methods caught
the two extra terms at \(a=8,t=1\). The triples
\((v,w,j)\) were \((-154,23197,17)\) and \((101,23245,23)\).
A blanket common cutoff at all sizes would fail.

For \(a\ge80\) the [GMP scan](prime_norm_window_wheel_quarticthreeforms.c)
uses just one integer square root. Its leading bits contain
every needed truncation of \(\sqrt2\). A possible \(h=H+r\)
requires \(2h^2-1\bmod 2^{64}\) to be one of the 89 odd
squares through \(177^2\). A second necessary condition uses

\[
 L=\sqrt2(2^{2a-1}+t2^{a-2}+(4v-1)/16).
\]

Putting \(b=v-1/4\) gives
\(h^2-L^2=-btX/4+(1+j^2)/2-b^2/8\). Since \(h+L>X^2\),
\(|h-L|<61/X\). The first two terms in the scaled sum
\(2^{64}L\) are each truncated with error below one, and the
last has error below 957 using \(\lfloor2^{60}\sqrt2\rfloor\).
Even including \(61\cdot2^{64}/X\), the necessary circular
distance to zero in the low word is below 1,024. The two
checks use different bit extractors and share the same root.

The 2,000,064-bit pilot spent .014635 CPU seconds on the root
and .408551 on 1,999,842 centers. Allowing several seconds
for an 83-fold increase in root size, one 166,309,458-bit
generation took 1.681967 CPU seconds and the scan .044170.
The last root word was 4,700,319,038,497,215,882. All 210
endpoint and periodic cross-checks passed, along with 177
injected modular centers and 479 injected fractional centers.
**Zero** modular and **zero** fractional hits on all 212,992
signed centers at \(83{,}048{,}202\le a\le83{,}154{,}697\).
The nearest fractional word was 34,471,977,304 at \(a=83{,}140{,}616,t=1\).
Hence all 479 multiplier choices at each signed center can
share the two truncated series without a correction.

### Modulus size and error

For TF17 survivors \(\Omega(N)\le\lfloor332618789/17\rfloor
=19{,}565{,}811\). For any *individual* \(R_i\), or for
\(\tau/2\), equality to one modulo the primorial \(13721\#\)
forces equality as integers. Indeed the test already implies
oddness, so after dividing one even local factor by two the
positive product has factors \(u\) satisfying
\(\sum(u-1)\le\Omega\). Every nontrivial \(u\) must be at
least 13,723 by coprimality with the primorial. Since
\(\log u/(u-1)\) decreases, the product is at most
\(13723^{1426}\), 19,600 bits versus 19,608 for the
modulus. TF18 similarly uses \(13313\#\) and
\(13327^{1387}\), 19,031 versus 19,005 bits.

A tighter TF17 modulus is \(13691\#\). Each nontrivial
factor then requires multiplicity at least 13,692, and the
first 1,422 primes above \(2^{17}\) have product exceeding
\(2^{24300}\). Since \(24300\cdot13692>332618789\), there
are at most 1,421 factors. Pad with ones and balance their
integer sum to bound their product by
\(13770^{1359}13771^{62}\), 19,538 bits versus **19,539**
for the 1,618-prime modulus. These product arguments apply
separately to the three counts.

For the **sum**, choose one uniform prime in \([2^{62},2^{63})\)
after fixing the entire panel. For a composite,
\(0<|S-3|<2^{\Omega+1}\) since \(R_i\le\tau/2\le2^{\Omega-1}\).
At most 315,577 primes in the interval divide this difference
at TF17. The Rosser–Schoenfeld bounds
\(x/\log x<\pi(x)<1.25506x/\log x\) at these endpoints give
at least 76,533,265,160,282,229 choices. A union bound over
all 9,306,635 eligible inputs costs at most .000038374947
in absolute probability, even with arbitrary dependence.
Up to 2,048 independent uniform odd draws, taking the first
certified prime, adds less than \(10^{-30}\) failure risk.
A fixed-seed FLINT control found 102 primes, first at draw
12. Production requires fresh uniform draws. Prime counts
always pass. A surviving candidate still needs a rigorous
proof and independent verification.

### Controls and price

Positive coordinate enumeration, triangular coefficients and
the half-divisor formula agreed throughout. The separate
prime-researcher replay through 8,192 agreed on 979 nonsquares,
248 primes, 65 ordinary parity errors and 49, 22, 57
single-count errors. The full FLINT controls follow. Dropping
one requires both remaining counts equal one. The extended
wedge allows \(x^2<5N\) instead of \(x^2<2N\).

| Sample | Inputs | Primes | Triple errors | Parity errors | Single errors in order | Omit one in order | Extended wedge errors |
| --- | ---: | ---: | ---: | ---: | --- | --- | ---: |
| Through 65,536 | 8,064 | 1,614 | 0 | 496 | 355, 177, 419 | 115, 288, 60 | 1,509 |
| Quartics with controls | 45 | 7 | 0 | 4 | 2, 3, 3 | 2, 1, 1 | 10 |

At \(a=8\) the physical \((v,s)\) rows \((-132,-1),(-133,1),(179,1)\)
give \((1,3,1),(3,1,1),(1,1,3)\). These are falsification
controls for an identity, with no fitted ranking or inferred
target rates.

Use the [26-bin census](prime_norm_window_wheel_quarticopening.md)
and its witness exclusions, with no deeper sieve. For the
hypothetical reader, assume conditional prime probability at
least \(k e^\gamma/332618789\) given all earlier failures in
a fixed order after screening through \(2^k\). Retain the
.002002000005455 execution debit. Changing the assumed
conditional rate changes every score. The exact rows use three
deterministic residues, the random rows one sum residue.
Read until the first pass or the cap. Charge any false pass
against the entire success probability.

The [paired prices](prime_norm_window_wheel_quarticemit.md)
give 332,618,787 primary squares at the slower general-field
13.084611363 ms, or 50.372541 days for the one retained
candidate, including the possibility it needs the fallback.
Allow 99.42078243 s for build, setup, handoff and corrections,
188.260778 days fixed including screening preparation, the
75-day reserve and [independent wider proof](prime_norm_window_wheel_quarticinner.md),
plus four seconds for the common root and word choice. This
leaves 10,939,577.84 seconds of a 365.25-day year. Charge all
new preprocessing, coefficient access and output within it.

| Depth | Reader | Supply | Score at supply | Reads for .50 | Max s/read at cap | Max s/read at supply |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 17 | Exact | 9,306,635 | .569376666 | 7,658,580 | 1.428408 | 1.175460 |
| 17 | Random | 9,306,635 | .569338291 | 7,659,427 | 1.428250 | 1.175460 |
| 18 | Exact | 8,790,679 | .569421252 | 7,233,103 | 1.512432 | 1.244452 |
| 18 | Random | 8,790,679 | .569387018 | 7,233,817 | 1.512283 | 1.244452 |

**No coefficient reader meets these prices.** The shared
cut removes a boundary problem, but direct generation still
uses order \(2^{2a}\) terms per signed center. Credit zero
time saved against the [278,386.15-year model](prime_norm_window_wheel_quarticsteps.md).
Next test the algebraic complexity of retrieving the exact
primitive parity via modular series.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang -O3 -std=c11 -Wall -Wextra -Werror -I/opt/homebrew/opt/gmp/include prime_norm_window_wheel_quarticthreeforms.c -L/opt/homebrew/opt/gmp/lib -lgmp -o /tmp/prime-threeforms
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime-threeforms 1000000
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime-threeforms
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticthreeforms.py
~~~

One compilation, pilot, physical run and two Python runs
(the second tightened the omitted-count controls) took
4.00 M4 CPU and 4.42 wall seconds in total, peak 254,214,144
bytes. No target verdict, GPU or cloud use for this study.
