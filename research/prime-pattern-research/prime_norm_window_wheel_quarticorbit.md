# Root orbits and an unused quarter-octave of quartic divisors

## Protocol · December 20, 2026

In the [last study](prime_norm_window_wheel_quarticbatch.md)
the same primes on two exponent intervals repeated
35 of 41 multiplier residual signs. The disjoint
half-band ranking failed. Test fixed row effects
against prime-specific local arithmetic. Freeze the
entire previous band \(A=(2^{17},2^{18}]\) for
development and \(B=(2^{18},\lfloor2^{18.25}\rfloor]\)
as a fresh prime band. Evaluate B on the unchanged
TF17 survivors, including positions removed by A.
Give sequential TF18 to B counts separately. Keep
all actual field width limits. Use releases 1–10
and 11–20 separately and keep the tail for a check
on the total supply. Freeze \(v=-47\) for reporting.

1. For each prime and multiplier record the count
   of roots accessible in a full exponent orbit at
   each parity. Compute the exact conditional local
   strike fraction on the earlier wheel through 19
   using the gcd of the periods. Compare each
   product with the ordinary \(\prod(1-1/p)\).
   Verify the ordinary and reachable root counts
   independently by small polynomial gcds at every
   257th prime, plus the full new band for \(-47\).
   Check cases with coincident and disjoint orbits,
   phase rotation and unused parity. Prove the
   fixed-coset irreducibility claim and distinguish
   it from a claim about changing orbit indices.
2. On multiplier and parity cells with the same
   pre-existing TF17 denominators \(N\), define
   \(e=\log(S/N)-\log P\) with \(P\) the ordinary
   product. Given training values predict
   \(\hat e_B=e_A\log P_B/\log P_A\).
   Evaluate the same rule after subtracting local
   orbit and wheel log effects separately. A frozen
   predictor must beat zero on both groups by
   \(\sum N(e_B^2-(e_B-\hat e_B)^2)>0\)
   and repeat the positive aggregate sign of
   \(-47\) to advance. Also price simple local
   predictions using the test primes' own full
   periods with no test interval survivor counts.
   Require a positive weighted error reduction
   on both groups. Those predictions pay for all
   enumerated periods. Measure new contacts and
   repeated exposures, with no credit for a gain
   in discovery odds from predicting eliminations.
3. Independently reproduce both earlier totals
   and the first 20 releases. Price the same
   2,351,260 slots using the new conditional mean
   floors and previous clocks. No fitting after
   observing B. One low-priority M4 thread, target
   below seven CPU seconds including compilation.
   No target powers, GPU, cloud or further bands.

### Mathematical follow-up

The orbit and 360-wheel predictions improved
fresh-band exposure error. The frozen multiplier
effects did not. Check the agent's stronger
irreducibility claim for every rational scaling
and fixed positive power over a metabelian Galois
extension. For \(I=(p-1)/\operatorname{ord}_p(-2)\)
and \(M=\operatorname{lcm}(1,\ldots,16)\), test the
bounded-index consequence using \(J=\gcd(I,M)\).
Count the primes and reciprocal mass where the
truncation may differ on each band. Independently
compare the full wheel formula with direct enumeration
on complete small periods, including fixed parity,
zero exposures, a wrong phase rotation and a second
calculation using subgroup root counts. Keep this
post-analysis separate from the frozen transfer test.

On the differing indices also evaluate both the
true and truncated normalized wheel rates by
ordinary finite-field root enumeration, weighting
the 82 multiplier-parity rows equally. Compare
their summed strike fractions to the ordinary
reciprocal prime mass. This is a finite diagnostic
on the same two bands.

## Result

The earlier multiplier residuals made every
fresh-band prediction worse, including after
adjustment for reachable roots. Computing the
new primes' own orbit and wheel exposures instead
reduced weighted log-survival squared error by
73.59% and 84.51% on the two groups. These local
predictions use complete periods of the test primes.
Computing those periods already supplies their
strike locations. No gain in prime yield or test
time follows from the prediction result alone.

### Reachable roots

Write \(s_v=-v\bmod3\) in \(\{\pm1\}\) and
\(f_v(Y)=Y^4+s_vY^3+vY^2+1\). The label at \(a\)
is \(f_v((-2)^a)\). For a trial prime \(p\), let
\(r=\operatorname{ord}_p(4)\). At parity \(b\)
the powers cover \((-2)^b\langle4\rangle\).
The number of roots there is
\[
 R_b=\deg\gcd(f_v(Y),Y^r-(-2)^{br}) .
\]
When \((-2)^r=1\) these cosets agree. Otherwise
they are disjoint. Equivalently they agree when
\(\operatorname{ord}_p(2)\equiv2\bmod4\).
For example, primes \(3\bmod8\) give coincident
cosets while \(5,7\bmod8\) give disjoint cosets,
by the quadratic character of two.

The [period replay](prime_norm_window_wheel_quarticorbit.c)
works with \(D=2r\) and records striking offsets
relative to the even starting exponent. The
unconditional parity-specific strike fraction is
\(R_b/r\). Let \(C\) be the surviving offsets of
that parity modulo \(W=360\) after the primes from
5 to 19. Each of their periods divides 360.
For \(g=\gcd(W,D)\) and
\(w_g(u)=\#\{i\in C:i=u\bmod g\}\), the fraction
conditional on this wheel is
\[
 q_p=\frac{g}{D|C|}\sum_{j\text{ striking at parity }b}
                         w_g(j\bmod g).
\]
Each compatible pair of residues occurs exactly
once per least common period. This gives an exact
single-prime fraction. Multiplying the resulting
survival fractions is a model of the joint exposure.

The [independent polynomial checks](prime_norm_window_wheel_quarticorbit.py)
verified 4,524 disjoint and 1,771 coincident cases,
with 4,132 direct substitutions at listed roots.
All 738 additional small wheel comparisons agreed
with complete-period counts and a second subgroup
calculation, including 592 zero exposures. A wrong
phase rotation failed 56 times.

### Why fixed power cosets have mean one

The prime-researcher agent proposed the extension
from power substitutions to rational scaling.
The following descent also handles fixed conditions
on the splitting of rational radicals.

Let \(\alpha\) be a root, \(K=\mathbb Q(\alpha)\).
The [earlier field proof](prime_norm_window_wheel_quarticprice.md)
gives Galois group \(S_4\), a unit \(\alpha\)
of norm one, and exclusion of both signs of squares
and all odd prime powers in \(K\). In fact
\(\alpha\ne c\gamma^\ell\) for any nonzero
\(c\in\mathbb Q,\gamma\in K\) and prime \(\ell\).

For odd \(\ell\), taking norms makes \(c^4\)
a rational \(\ell\)-th power, so \(c\) is one too.
For two, absorb rational squares and take \(c\)
a signed squarefree integer. If \(p\mid c\), the
unit equation in the valuations over \(p\) forces
every ramification index to be even. The
characteristic polynomial of multiplication by
\(\alpha\) on \(\mathcal O_K/p\mathcal O_K\)
would be a square over \(\mathbb F_p\). Indeed,
each prime-ideal power filtration contributes the
same residue-field characteristic polynomial once
for each of its ramification layers. That global
characteristic polynomial is \(f_v\bmod p\).
At two it is squarefree. At an odd prime a square
\((Y^2+AY+B)^2\) would require \(2A=s_v,\ B^2=1\)
and \(2AB=0\), impossible. Thus \(c=\pm1\),
already excluded.

Now let \(E/\mathbb Q\) be Galois with metabelian
group, meaning its commutator subgroup is abelian.
Adjoin all roots of unity if necessary. This
preserves the metabelian property by embedding the
new group in a product with an abelian group.
In the \(S_4\) splitting field the subgroup fixing
the intersection with \(E\) contains the second
derived subgroup \(V_4\). The possible \(S_3\)
quotient must be allowed. Since \(V_4\) acts
transitively on four points, \(f_v\) stays
irreducible over \(E\). In particular \(E\) and
\(K\) are linearly disjoint.

Suppose \(\beta^\ell=\alpha/c\) in \(KE\).
In a rational basis \(k_i\) of \(K\) write
\(\beta=\sum_i k_i e_i,\ e_i\in E\). The basis
remains independent over \(E\). Each automorphism
of \(E/\mathbb Q\) extends fixing \(K\) and
multiplies \(\beta\) by an \(\ell\)-th root of
unity in \(E\). Comparing coefficients, all
ratios to a nonzero \(e_j\) are rational. Thus
\(\beta=e_j\gamma\) with \(\gamma\in K\) and
\(e_j^\ell=\alpha/(c\gamma^\ell)\in K\cap E=\mathbb Q\),
contradicting the preceding result. The exceptional
negative four times a fourth power is a square in
the enlarged field. Binomial irreducibility over
\(KE\) and multiplication of extension degrees
therefore give irreducibility of
**every** \(f_v(cZ^d)\) over \(E\) for fixed
\(c\in\mathbb Q^\times,\ d\ge1\).

In particular take a finite Galois extension
generated by roots of unity and fixed radicals
of rational numbers. It is abelian over the
cyclotomic subfield and hence metabelian over
the rationals. In the compositum with the
polynomial's splitting field the subgroup fixing
that extension acts transitively on the roots.
For each root exactly the reciprocal of the degree
of the polynomial is the fraction of any coset
fixing it. Summing over roots and applying
Chebotarev, the asymptotic mean number of roots
modulo a prime is one even after imposing any
fixed positive-density union of Frobenius classes
in the rational-radical extension. The finitely
many bad primes are immaterial to that limit.

### Which part of the actual orbit is covered

Let \(I=(p-1)/\operatorname{ord}_p(-2)\). At
an absolute exponent class \(b\bmod W\) the
orbit is \((-2)^b(\mathbb F_p^\times)^{WI}\).
For \(C\) written as absolute classes the normalized
wheel strike fraction is
\[
 (p-1)q_p=\frac1{|C|}\sum_{b\in C}
 \#\{Z\in\mathbb F_p^\times:f_v((-2)^bZ^{WI})=0\}.
\]
This counts each reachable root with the size of
the power map's kernel. For fixed \(M\), replace
\(I\) by \(J=\gcd(I,M)\). Every \(J\) class is
a fixed Frobenius condition, since \(m\mid I\)
is equivalent outside finitely many primes to
complete splitting in
\(\mathbb Q(\zeta_m,(-2)^{1/m})\).
Consequently the truncated normalized fraction
has limiting mean one even within each positive-density
\(J\) class. The conclusion applies to a fixed wheel,
including each admissible parity separately.

Large variation is possible at that mean. For
a single fixed \(b,J\) and a congruence fixing
\(s=\gcd(p-1,WJ)\), the count is a multiple of
\(s\). Its square is at least \(s\) times the
count, so its limiting variance is at least \(s-1\)
and the fraction with a positive count is at most
\(1/s\). The true index may grow with the prime.
No uniform bound on that tail or on joint
survivors follows from the fixed-field argument.

With \(M=\operatorname{lcm}(1,\ldots,16)\), the
truncation can differ on 287 of 10,749 development
primes and 111 of 3,933 fresh primes. They carry
2.695% and 2.818% of their respective reciprocal
masses. Maximum indices were 9,198 and 4,864.
Equal-weighting the 82 multiplier-parity rows
gives the following sums over those exceptional
primes by direct enumeration of field roots.

| Band | Ordinary reciprocal sum | True wheel fractions | Truncated wheel fractions |
|---|---:|---:|---:|
| A | .00153734 | .00116978 | .00144220 |
| B | .00038747 | .00039256 | .00038005 |

The direction of the deviation changes. Controlling
the unbounded-index part remains open.

### Fresh exposure and clock

The final cutoff is 311,743. The two bands consumed
1,424,425,006 and 761,140,224 period positions,
with 297,576 and 108,978 clipped orbit strikes.
They generated 4,070,062 and 982,490 raw contacts
respectively. The baseline TF17 count and all
20 cumulative TF18 exposures were reproduced.

| Population | TF17 | Survive A | Survive B | Survive both |
|---|---:|---:|---:|---:|
| Full | 10,909,730 | 10,310,865 | 10,761,929 | 10,171,119 |
| First 20 batches | 9,785,671 | 9,248,679 | 9,653,023 | 9,123,268 |

B removes 139,746 additional TF18 positions. At
\(v=-47\) the aggregate log excess over the
ordinary product remained positive in B, .001179
and .001428 for the two groups. There were 3,734
ordinary roots in B for this multiplier. Its
ordinary-root survival product was .987027,
compared with .986345 from \(1-1/p\). The
reachable-orbit products were .987246 and
.987749 for even and odd exponents. Including
the wheel gave .987228 and .987745.

The entries below are weighted squared errors in
fresh-band log survival on the TF17 cells. The
second and fourth columns add the frozen, scaled
A residual to the local prediction. Lower is better.

| Local model | First ten | With A | Next ten | With A |
|---|---:|---:|---:|---:|
| Ordinary | 3.57689 | 4.43534 | 7.14721 | 7.40758 |
| Orbit | 1.38112 | 1.66814 | 2.17288 | 2.19019 |
| Orbit and wheel | .94483 | 1.24213 | 1.10709 | 1.18596 |

Reject the transferred rankings. The conditional
[20-release calendar](prime_norm_window_wheel_quarticfifo.md)
still prices 2,351,260 slots at 137,362 years in
the 9M model. Updating its prefix means at this
cut gives a score of .500008607. Survival through
TF56 and T4 square speed are unverified. No
qualifying prime was found. The broad .50 estimate
remains about 138,000 years.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_quarticorbit.c -o /tmp/prime_norm_window_wheel_quarticorbit
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticorbit.py
~~~

Build, earlier-driver syntax check, one polynomial
pilot, one full exposure run and two small-index
checks took 5.52 M4 CPU and 5.82 wall seconds,
peak RSS 68,747,264 bytes on a low-priority thread.
No GPU or cloud. Next bound the true changing-index
contribution and test whether a larger preliminary
wheel pays for its construction on a fresh band.
