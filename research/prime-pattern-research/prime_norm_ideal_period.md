# Can a periodic divisor weight give the required two bits?

## Protocol · 2026-12-19

Try replacing a [quartic residue response](prime_norm_ideal_read.md)
by a linear sum with one weight for each divisor class.
For slot \(i\) allow a constant and arbitrary values on
unit classes modulo any \(P_i\mid m,\ P_i\le2^{64}\).
Use the same labels and the reverse guards. Coefficients
can vary by slot and by its fixed residue, and must give
the correct unit response at every prime. Test the two
bit target \(F/4\bmod4\) on semiprimes and three distinct
prime factors. Normalize real coefficients modulo four,
initially requiring exact values. Check the variant
rounding to the nearest integer with a tie rule.

Try to force errors at a material rate using two small
primes in \((2^{164},2^{280}]\), a much larger prime,
and the Dirichlet GRH assumption of the row budget.
Check the harmonic mass of small primes in every unit
class. Count prime last arguments over the actual raw
anchor and slope intervals including endpoint rounding.
For a lower probability of some error in a row, price the
first two moments of a chosen subset of errors only.
Target a lower bound above .02 to compare with the spare
probability of the twelve-reply calculation. Restrict the
conclusion to the stated slotwise approximation strategy.
Check whether any conclusion about the aggregate is
justified when different errors can cancel.

Before the run compare all unit-class patterns at periods
1 through 24 against the union argument using a subset
of compatible small primes. For groups of order at most
four enumerate the actual integer weights and compare
the predicted scores with direct divisor summation.
Exercise both half-integer tie directions. On small
progressions with two forbidden anchor classes per
guard, compare the genuine single and pair moments with
a replay that freezes the first label and clips the
second parameter. Test common-prime multipliers,
shortened intervals, conflicting guard classes and a
negative control discarding the slope cut. Recheck the
physical inequalities by rational margins without
forming the large labels. No extrapolation from toy
prime proportions.

## A slotwise lower bound

Keep the [reversed guarded progression](prime_scalar_bands.md)
and assume Dirichlet GRH. Fix the period and coefficients
for each slot before drawing the anchor and slope. Allow
real values modulo four in
\[
 T_i(N)=c_i+\sum_{d\mid N}w_i(d\bmod P_i).
\]
Require a unit score exactly at primes, meaning that all
primes receive one, with composites unrestricted initially.
The target is \(F(N)/4\bmod4\), which is also
\(\tau_4(N)/4\bmod4\) on these labels. The following proof
allows scoring by nearest-integer rounding with a consistent
half-open tie direction.

For every such choice, with probability **greater than
.02775** there is an incorrect slot on a single accepted
row. This lower bound exceeds the entire .0164264 excess
over .502 in the twelve-reply schedule. A guarantee using a
union charge for every incorrect slot would lose its margin.
Slotwise mismatches can cancel in an aggregate modulo four
or occur outside the selected path. The result leaves the
probability of final proposal failure undetermined.

### Multiplicative incompatibility

Suppress the index \(i\). All labels at this position have
the same unit residue \(r\bmod P\), since \(P\mid m\)
and \(N_i=A_0-it+m(a+i\Delta)\). Put
\(g(x)=w(x)+w(r/x)\) on its unit group. The prime
condition says \(c+g(1)=1\bmod4\).

Consider a label \(pQ\) or \(p p' Q\), with distinct
primes and \(Q\) much larger than the others. Writing
\(x=p\bmod P,\ y=p'\bmod P\), their two scores are
\[
     1+g(x),\qquad 1+g(x)+g(y)+g(xy).
\]
These formulas follow by pairing each divisor with its
complement. Both correct targets are zero since
\(\tau_4(N)=4^j\) on a product of \(j\) distinct primes.
Call \(x\) bad if \(1+g(x)\) fails to give zero. When
\(x,y,xy\) are all good, the second score equals minus
two plus the three semiprime scores. With exact scores
this is two modulo four. Under rounding all three errors
lie in the same one of \([-.5,.5)\) and \((-.5,.5]\).
Their sum minus two avoids the chosen zero interval
modulo four, including its admitted boundary. A rule
allowing both ties at zero can evade this argument.
For example \(w=-1/4,\ c=3/2\) gives \(1,1/2,-1/2\)
at one, two and three prime factors. Ties to even give
the right answer for all three.

### A supply of adverse multipliers in every class

Use \(A=2^{164}, B=2^{280}\) just in this section.
For every unit class \(x\bmod P\) with \(P\le2^{64}\),
\[
                  \sum_{\substack{A<p\le B\\p=x\bmod P}}
                     1/p \ >\ .53/\varphi(P).
\]
Indeed the [explicit GRH estimate](quadratic_line_radius_strip_grh.md)
gives endpoint error at most \(\sqrt y\log y\) on this
range for every allowed \(P\), also covering \(P=1\)
by the ordinary prime estimate. Partial summation gives
main term \(\log(280/164)/\varphi(P)\). Both endpoints
and the integral cost at most \(4(\log A+2)/\sqrt A\).
Multiplying by \(\varphi(P)\) leaves a lower bound above
.53313 using the first three positive terms of the
logarithm series checked in the replay.

Let \(b\) be the fraction of bad classes. Reserve .53
of harmonic mass distributed equally across the unit
classes, fractionally shortening the last prime in a
class if needed. For independent uniform classes the
product is uniform as well, so the fraction with all
three good is at least \((1-3b)_+\). Count bad prime
multipliers in the first case and unordered products
of distinct primes with all three classes good in the
second. Repeated primes have total reciprocal-square
mass below \(2^{-164}\). The combined adverse mass
is at least
\[
 .53 b+\frac{.53^2}{2}(1-3b)_+-2^{-164}>.14 .
\]
Indeed the piecewise linear minimum before the subtraction
is \(\min(.53/3,.53^2/2)\). Restore whole prime weights.
Select a fixed subset \(\mathcal D_i\) of the adverse
multipliers with mass \(s_i=\sum_{d\in\mathcal D_i}1/d\)
in \([.14,.141]\) by stopping at the first crossing.
Every multiplier is coprime to the wheel and at most
\(2^{560}\). A qualifying residual prime \(Q=N_i/d\)
is greater than every such multiplier by the physical
size bound. The events for different \(d\)'s in one
slot are disjoint by uniqueness of the large prime.

### Genuine moments on the accepted population

Here \(H=332192840,\ k=H/2,\ X=2^H,\ K=2^{k+400}\),
\(l=2^{21}-1,\ R=2^{k+365}\). Write
\[
 \rho_-=\frac{m}{\varphi(m)H\log2},\qquad
 \rho_+=\frac{m}{\varphi(m)(H-588)\log2}.
\]
The [wheel census](prime_shared_inverse.md) gives
\(l\rho_->.26347,\ l\rho_+<.26350\).
The enlarged logarithm allowance covers division by
\(d\) and the progression endpoints, since every
interior label exceeds \(X/2^{27}\). Endpoints can
be chosen at integer differences of one to cover
half-open intervals exactly.

For fixed slope and slot count primes \(Q\) in the
class determined by \(dQ=N_i\bmod m\) over the full
physical interval divided by \(d\). The class is
reduced. The [two-endpoint bound](prime_row_origin.md)
is at most \(2^{29}\sqrt{X/d}\), valid also for the
guard moduli below by the same displayed GRH estimate.
Summing over the multipliers costs at most
\[
 E=2^{29}\sqrt X\sum_{d\le2^{560}}d^{-1/2}
                          \le 2^{k+310}.
\]
A failed guard class at \(p_b\) replaces \(m\) by
\(mp_b\), multiplying the totient by \(p_b\). Its
integral main term is exactly \(1/p_b\) times the
unrestricted term, using identical physical endpoints.
Subtract both bad classes per guard, including any
duplicates. Since \(\sum_b2/p_b<.22\) and there are
fewer than \(2^{22}\) terms including the original
one, the expected count \(Z\) of these adverse slots
after guard acceptance satisfies
\[
                  E[Z]\ge .78(.14)(.26347)-2^{-47}.
\]
For this lower bound division by the accepted fraction
can only increase the raw passing mass. The error is
at most \(l2^{22}E/K\).

For \(i<j\) freeze \(z=a+i\Delta\) and the first
label, ignoring guards in the numerator for an upper
bound. At the second label the step is \(7(j-i)m\)
on the actual interval of admissible slopes. All its
prime divisors divide the wheel. The class is reduced,
each multiplier is a unit and the ratio of step to
totient equals \(m/\varphi(m)\). Over a clipped interval
of \(T_z\) slopes the second count is at most
\(T_z s_j\rho_++E\). Sum the main term over favorable
first labels by returning to fixed slopes. Each such
slope has at most \(K s_i\rho_++E\) favorable anchors
without the guard restrictions. There are fewer than
\(2K\) possible \(z\)'s. Therefore the joint probability
is at most
\[
 \frac{(s_i\rho_++E/K)s_j\rho_+ + 2E/R}{.803}.
\]
This also handles shared small primes in the two multipliers.
The second prime count is made after fixing the first.
Summing over unordered pairs gives
\[
 E\binom Z2 \le
 \frac{.141^2(.26350)^2/2+2^{-13}+2^{-60}}{.803}.
\]
Here \(l^2 E/R<2^{-13}\), and the first-label endpoint
term is smaller than \(2^{-60}\). Bonferroni gives
\(\Pr(Z>0)\ge E[Z]-E\binom Z2>.02775939\).
This result uses the explicit progression hypotheses.
The adverse sets are fixed in advance for every slot.
A coefficient chosen after observing the raw anchor or
slope would need a new counting argument.

## Reduced checks

The [replay](prime_norm_ideal_period.py) covered 14,224
local good/bad patterns on triples of unit classes, with
coincident classes identified. At group order through
four it checked 33,168 actual scores including 912
forced triple errors. There were 1,024 rounding checks
on eighths. Both consistent tie directions passed.
The 12 clipped panels counted 9,458 accepted starts,
3,174 single occurrences and 516 ordered pairs, including
45 double hits sharing a small prime in their multipliers.
The two parameterizations agreed despite 95 duplicate
and 589 conflicting guard pairs. Removing the interval
cut admitted 1,916 extra hits before guard conditioning.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_ideal_period.py
~~~

One low-priority M4 run used .39 CPU seconds, .47 wall
seconds and 51,380,224 bytes peak RSS. The prime-researcher
agent independently checked the progression steps,
conditional normalization and the first two error moments.
