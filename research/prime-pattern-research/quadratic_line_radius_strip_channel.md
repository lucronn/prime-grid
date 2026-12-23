# Information in every strike and replacement digit

## Frozen test · 2026-12-18

For the [repaired sampler](quadratic_line_radius_strip_repair.md)
give a selector the entire per-prime record of which
positions hit each of the two forbidden roots, together
with the allowed replacement digits. Keep both original
affine parameters hidden. Permit independent random
coins, adaptive reveals of individual prime flags and
one final candidate requiring a test. Ask how many
positions must be tested to have half odds, without
requiring recovery of an aggregate word.

* Prove a bound on the variance of conditional prime
  probabilities from one sieve prime, and extend it
  to the product of all 1,937,662 observation channels.
  Keep actual double hits and zero strides. Use the
  upper sieve in an entire fixed residue modulo \(P\).
  Test short widths \(2^{12}\) through \(2^{20}\) at
  the same \(5\cdot2^{20}\) total slots, with fresh
  independent draws per array. Predict a tenfold
  reduction of mean reads cannot reach half odds
  through \(2^{17}\) at the lower density. Report
  any widths at which the bound fails. Compare with
  revealing all residues at the larger widths.
* At primes 11, 13, 17, 23 and 31 use roots \(1,-1\),
  all widths 2, 3 and 4 and every target position.
  Form the exact one-prime conditional-mean matrices
  by enumeration. Require the predicted variance
  inequalities for every real input by rational
  elimination. Test that discarding the double hits
  can wrongly imply zero leakage on unstruck targets.
* Test the full product on actual core primes at
  \(a=17,19\), \(L=1\) and repair primes 17 and 23,
  choosing the least cofactor above the radius ratio
  coprime to six and the two repair primes. Use
  width four, every target, true signed roots and
  all the high cofactor digits. Check whether the
  conditional variance vanishes. These small primes
  are arithmetic controls, with no new density fit.
  Use one low-priority M4 thread and exact finite
  probabilities. No target powers or accelerators.

## One target and one prime

Fix a slot in an array of length \(n\le2^{20}\), with
all offsets measured from that target. For each
\(q\mid P\) the original target digit \(x\) and the
stride \(b\bmod q\) are independent uniform. Every
other position is \(x+db\bmod q\) with a distinct
nonzero \(d\bmod q\). The [aligned period](quadratic_line_radius_strip_repair.md)
makes this exact even when the signed index wraps.
Each coordinate has two forbidden residues. The record
reports all hits, which of the two roots was hit at
each slot and every replacement. It does not contain
the numerical start and stride, their high digits, or
the full corrected labels.

Write \(x'\) for the repaired target digit. It is
uniform among the \(q-2\) allowed residues both when
the target is struck and when it is clear. For any
real function \(f(x')\) with zero average, bound the
variance of its conditional mean given the record.
On the target-struck event (probability \(2/q\)) the
record includes \(x'\). On the complementary event
\(x'=x\) and other replacement values contain no
further information once the hit locations and root
signs are given.

On this clear branch a **specified** other slot hitting
a **specified** root has probability \(1/q\) for
each \(x\). Its signed moment with \(f\) therefore
vanishes. Two strikes can occur only at different roots
and distinct offsets. The slope and target residue are
then unique by solving two linear equations. With
\(b=0\) the entire array is clear. In units of
\(1/(q(q-2))\) the output probabilities are

| Output | Number of such records | Mass per record in these units |
| --- | ---: | ---: |
| No hit | 1 | \((q-n)^2+n-2\) |
| One signed hit | \(2(n-1)\) | \(q-n\) |
| Two signed hits | \((n-1)(n-2)\) | 1 |

Let \(M_e=\mathbb E[f\,1_e]\) on the clear branch
for each exact record \(e\), and let
\(D_2=\sum_{e\ {\rm double}}M_e^2/\Pr(e)\).
For each singleton record, its moment is minus the
sum of the \(n-2\) double moments containing that hit.
The empty record moment is the sum of the double
moments. Cauchy–Schwarz on these sums gives
\[
 \begin{aligned}
 \mathbb E[\mathbb E(f\mid{\rm record})^2\mid{\rm clear}]
 &\le D_2\left(1+\frac{2(n-2)}{q-n}
       +\frac{(n-1)(n-2)}{(q-n)^2+n-2}\right).
 \end{aligned}
\]
The last fraction can exceed \((n-2)^2/(q-n)^2\).
An independent prime-researcher caught this issue
in the initial proposed estimate and supplied the
centering argument below.

### Recovering the empty-output term

Let \(r=n-1,\ s=n-2,\ v=q-n,\ M=q-2\) within this
calculation. For a clear target \(x\), let \(d(x)\)
count the strides giving two hits. For each of the
\(r\) offsets there is just one stride sending it to
the first root. Each double hit uses one such stride.
Thus \(d\le r\) and \(\mathbb E d=rs/M\). Since
each double record determines the input,
\(D_2=\mathbb E[df^2]/q\). Set \(U=\mathbb E[(r-d)f^2]\).
The contribution of the empty output is exactly
\[
   \frac{M(\mathbb E[df])^2}{q(v^2+s)}
   =\frac{M(\mathbb E[(r-d)f])^2}{q(v^2+s)}
   \le \frac{rv}{v^2+s}\frac Uq ,
\]
because \(\mathbb E(r-d)=rv/M\). Its coefficient is
at most \(1+2s/v\), since \(r=s+1\le v+2s\).
Combining with the double and singleton terms, the
entire clear contribution is bounded by
\((1+2s/v)r\,\mathbb E[f^2]/q\). Thus the fraction
of variance explained by the full record is at most
\[
 \eta_q=\min\left\{1,\frac2q+\frac{q-2}{q}
        \frac{n-1}{q}\left(1+\frac{2(n-2)}{q-n}\right)\right\}.
\]
The expression decreases for \(q>n,\ q>4\) since
\((q-2)/q^2\) and the last factor both decrease.
Use \(\eta=\eta_{2^{20}}\), or one for \(n=2^{20}\).

## All primes and adaptive selection

The joint laws of the repaired target digit and the
local record are independent across the primes. The
cofactor \(H\) is coprime to \(P\), and its affine
digits are never in those records. The corrected
target modulo \(H\) is independent uniform, even
after observing all strike and replacement data.

In the product of the real function spaces, split
each input coordinate into constants and zero-mean
functions. Conditional expectation acts by the tensor
product of the local maps. Each sends constants to
constants and zero-mean functions to zero-mean
functions, so the images for distinct subsets of
nonconstant coordinates are orthogonal. The squared
norm on any nonempty subset is bounded by the product
of its \(\eta_q\)'s, hence by \(\eta\). This follows
also by applying the local squared-norm estimate one
coordinate at a time, holding the others fixed.
There is no loss proportional to the number of primes.

Let \(\rho\) be the unconditional core-prime probability
per repaired slot, and \(Z_i\) its conditional probability
given all the array records. First average the prime
indicator over the uniform cofactor digit. The resulting
function of the surviving CRT residues takes values in
\([0,L_*]\) by the [residue bound](quadratic_line_radius_strip_repair.md)
with \(L_*=2.75\cdot10^{-6}\). Its mean is \(\rho\).
Thus
\[
                   \mathrm{Var}(Z_i)\le
                 \eta\,\rho(L_*-\rho).
\]
This uses the actual arithmetic prime indicator. It
allows arbitrary concentrations inside the residue
classes consistent with the upper sieve.

Suppose that \(T=5\cdot2^{20}\) slots are partitioned
into independent arrays of length \(n\). A method
sees every record, then adaptively tests individual
prime flags. Include its final guess as a test. For
each array separately, simulate the method with all
other arrays supplied and every prime reply in this
array set to zero. Write \(A_i\) for the indicator
that this simulation tests position \(i\) in its
own array. A real successful test in that array must
have a first hit on the simulated list. Its indicator
has conditional expectation \(Z_i\) before the probe
when only the records, method randomness and the
**other** arrays are given. This conditioning is
essential since actual earlier probes in the same
array can affect the posterior.

Let \(t=T^{-1}\sum_i\mathbb E A_i\). Using a uniform
index as well as the sampling randomness in
Cauchy–Schwarz gives the following direct success
ceiling, with \(D\) the number of real distinct tests.
\[
 \begin{aligned}
 \Pr(\text{hit})&\le\sum_i\mathbb E[A_i Z_i]\\
 &\le T\rho\left[t+
      \sqrt{\eta(L_*/\rho-1)t(1-t)}\right],\\
 \mathbb E D&\ge T(t-n\rho).
 \end{aligned}
\]
For the last line a simulated array agrees with the
real one unless it contains a prime, at probability
at most \(n\rho\), and at most \(n\) reads can differ.
No assumption about independence of prime events
after seeing a record is needed.

Two refinements improve the read count. Stop at the
first hit and, if the probability is above one half,
skip a suitable independent fraction of runs to give
exactly half. Both changes can only decrease work.
Only the hit array can differ from its own zero
simulation. On a success at least one position in
it has already been read, so
\(\mathbb E D\ge Tt-(n-1)/2\).
Alternatively, for a simulated list of \(m\) positions,
condition on the same other arrays and records.
Reaching position \(i+1\) has probability at least
\((1-iL_*)_+\). This decreasing sequence has mean
on its first \(m\) terms at least the mean through
\(n\). Consequently
\[
  \mathbb E D\ge Tt\, n^{-1}\sum_{i=0}^{n-1}(1-iL_*)_+ .
\]
The prime-researcher who checked the conditional
variance proof also supplied these refinements.

For comparison even revealing every corrected
residue modulo \(P\) and the entire stride modulo
\(H\) leaves each selected slot's remaining cofactor
uniform through its unknown intercept. Given these
data for all arrays, simulate **all** flags zero
and count \(m\) distinct positions on the path. Hit
probability is at most \(z=\min(1,mL_*)\). Actual
conditional reads are at least
\(\sum_{i<m}(1-iL_*)_+\ge z(1+L_*/2-z/2)/L_*\)
by the [reach inequality](quadratic_line_radius_strip_work.md).
Consequently half odds require
\((1+L_*)/(4L_*)>90909\) expected reads for any density.
The same statement applies to the coarser records
above. Retain the largest of the read bounds.

## Prices at the low end

Use \(\rho\) between \(p/s_+\) and
\((p+2^{-90})/s_-\) with the
[original floor](quadratic_line_radius_strip.md) \(p\)
and \(s_-=.76936610783466391126,\ s_+=.76936610783466391131\).
These include the integer rounding of the minimum
permitted count. Use the higher endpoint for the
prefactor, the lower for the relative variance, and
bisect the first half-odds crossing in \(t\) by
squaring only while the deficit is positive.
This describes the unrestricted draws. A failed
sampler that simply forfeits the attempt cannot
increase its chance of success.

| Width | Variance coefficient, rounded | Necessary simulated fraction | Expected real reads at least | Real fraction at least |
| ---: | ---: | ---: | ---: | ---: |
| 4,096 | .003938 | .57065 | 2,989,811 | .57026 |
| 8,192 | .007936 | .51131 | 2,676,688 | .51053 |
| 16,384 | .016122 | .43054 | 2,249,106 | .42898 |
| 32,768 | .033267 | .32977 | 1,712,602 | .32665 |
| 65,536 | .070834 | .22103 | 1,126,108 | .21478 |
| 131,072 | .160714 | .12449 | 587,196 | .11199 |
| 262,144 | .416665 | .05565 | 186,620 | .03559 |
| 524,288 | 1 | .02464 | 90,909 | .01733 |
| 1,048,576 | 1 | .02464 | 90,909 | .01733 |

The tenfold saving fails through width 131,072.
At larger widths this bound leaves that saving open.
Even the weakest row has over nine thousand times
the ten full attempts that the optimistic proof
price permits in one year, including a replay. The
conservative 18,383,724 seconds after reserve, nominal
slots, proof and replay allow about 16.33 seconds per
read at 65,536 and 202.22 at the widest size. These
are ceilings before paying for the disclosed records.
The independent arrays at smaller widths require
correspondingly more fresh starts, strides, root
streams and sampling overhead. An aggregate prime
measurement or direct use of hidden coordinates
lies outside this observation model.

## Checks

The [replay](quadratic_line_radius_strip_channel.py)
checked 16,911 clear draws and all 45 principal
cofactors of the variance defects. The defects have
zero row sums. Fraction-free elimination gave positive
leading minors after dropping one coordinate, proving
nonnegativity on every real vector for each control.
Conditional variance on a clear target was positive
in 35 cases. Looking at individual hit marginals alone
would miss this.

At heights 17 and 19 the signed periods were 391 and
1,955, with 70 and 96 prime flags in 315 and 1,575
survivor positions respectively. All prime tests agreed
with a separate primality routine. The two conditional
mean operators applied to the centered cofactor counts
gave variance ratios .02255–.02376 and .02014–.02191.
These measurements are on the small controls only.

The first M4 replay used 1.13 CPU seconds and 1.84
wall seconds. The centered version used .44 CPU
seconds and .46 wall seconds. The final reach checks
used .65 CPU and .69 wall seconds. Maximum RSS across
the three passes was 60,276,736 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_channel.py
~~~
