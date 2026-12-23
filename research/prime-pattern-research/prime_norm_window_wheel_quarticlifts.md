# Larger quartic wheels and a conditional phase product

## Protocol · December 20, 2026

The [previous prediction study](prime_norm_window_wheel_quarticorbit.md)
used a 360 wheel through 19. On the new prime
band \(311743<p\le\lfloor2^{18.5}\rfloor\),
exclude every \(p\) with \(\operatorname{ord}_p(-2)
\le2048\) before scoring. The [short-cycle study](prime_norm_window_wheel_quarticshort.md)
already identified exactly which such primes hit
these quartics. Use the same TF17 survivors and
the same two groups of ten releases. Ignore the
unpublished tail for scoring. Keep this disjoint
exposure measurement separate from cumulative
trial division. No fitted multiplier effects.

1. Compare the earlier 360 model against wheels
   360, 2520 and 27720 using **every** trial prime
   from 5 to 251 whose even period divides the
   wheel. Use the same measured full periods of
   fresh primes in every model. For each parity
   and multiplier compute both the product of
   one-prime survival averages and the average
   of products conditional on a common wheel phase.
   Include ordinary and orbit-only controls and a
   two-position rotation of the large wheel.
2. Primary comparison is the 27720 phase mixture
   against the earlier 360 marginal product. Require
   a reduction of at least 5% in weighted squared
   log-survival error in **both** groups. Weight
   by each cell's TF17 count. Compare the 27720
   mixture to its own marginal product and the
   2520 mixture separately. Retain an incremental
   effect only if positive in both groups. No
   independence assumption between the two groups,
   no fitted correction and no new prime labels.
3. Use the agent's compressed 7 and 11 masks
   from each base residue. Check every resulting
   allowed class against direct modular sieving.
   Accumulate the phase products by gcd groups.
   Verify against small exhaustive joint periods
   with both shared and coprime remaining periods,
   including a counterexample to unconditional
   exactness. Prove a deterministic error bound
   for the full-period model when other shared
   factors remain. Distinguish that bound from
   finite interval prediction.
4. Check all prior TF17 prefix counts, independent
   polynomial root counts on every 251st fresh
   prime and direct substitution of its hits.
   Price all complete periods, model setup and
   inference. Reject any proposed speedup that
   needs the sieve's own hits to make predictions
   without saving additional work. Aim below seven
   M4 CPU seconds on one low-priority thread. No
   GPU, cloud or target-sized powers.

## Result

The large phase mixture reduced fresh error by
**3.21% and 14.28%**. It failed the 5% requirement
on the first group. The larger wheel itself
improved both groups. Conditioning the whole
product on phase had a tiny effect of opposite
signs. Stop increasing the joint model here.

### Compressed wheel construction

Use the [same quartics and offset origin](prime_norm_window_wheel_quarticorbit.md).
A small prime with even period \(D\mid27720\)
has \(g=\gcd(360,D)\) and \(m=D/g\) equal to
1, 7 or 11 in this catalog. A simultaneous 7
and 11 would require \(154\mid p-1\), impossible
for a prime through 251. Write each phase as its
three CRT coordinates \(x,z,w\) modulo 360, 7 and
11 respectively. Each small-prime hit at \(j\)
blocks precisely the \(x\equiv j\bmod g\) with
the corresponding \(j\bmod m\). For \(m=1\)
delete the entire base residue. Otherwise clear
one bit in the corresponding 7- or 11-bit mask
at each compatible \(x\). This is the agent's
factorized construction. For any remaining base
residue the allowed pairs form a Cartesian product.
The [replay](prime_norm_window_wheel_quarticlifts.py)
expands the bits one multiplier at a time for
vectorized evaluation. All 41 masks at all three
widths agreed with direct sieving using positive
powers of two and parity-dependent signs.

The original 360 wheel used primes 5 through 19.
The expanded 360 wheel adds 31, 37, 41, 61, 73,
109, 151, 181 and 241. The 2520 extension adds
29, 43, 71, 113, 127 and 211. The 27720 extension
adds 23, 67, 89 and 199. A new period can change
the weights even for a trial prime coprime to
the added wheel factor, because the numbers of
allowed extensions need not be constant across
the old phases.

### Marginal and common-phase products

Within a fixed multiplier and parity let \(C\)
be the live offsets modulo \(W\). For a test
prime with even period \(D_p\), set
\(g_p=\gcd(W,D_p)\) and let \(n_p(x)\) count
its hits congruent to \(x\bmod g_p\).
Conditioned on phase \(x\), its strike probability
over complete periods is \(u_p(x)=g_p n_p(x)/D_p\).
With uniform expectation on \(C\), the two models
are
\[
 P=\prod_p(1-E u_p),\qquad
 Q=E\prod_p(1-u_p).
\]
To evaluate \(Q\), group primes by \(g_p\) and
multiply their factors once for each touched
residue. Broadcast each resulting vector across
the whole wheel. Repeated hits in one residue
must be counted together before multiplying.
This also handles a zero factor.

For fixed \(x\), write the exponent offset as
\(x+Wk\). Each strike event \(E_p\) then depends
only on \(k\bmod e_p\) with \(e_p=D_p/g_p\).
Pairwise coprime \(e_p\) make the events jointly
independent over a complete common period by CRT.
More generally join \(p,q\) by an edge when
\(\gcd(e_p,e_q)>1\). Write \(u_{pq}\) for their
joint strike probability at the chosen phase.
The prime-researcher agent's bound is
\[
 -\sum_{\{p,q\}\ {\rm edges}}u_pu_q
 \le \Pr(\text{no hits}\mid x)-\prod_p(1-u_p)
 \le \sum_{\{p,q\}\ {\rm edges}}u_{pq}.
\]
Indeed, on adding a prime \(p\), let \(A\)
exclude earlier nonneighbors and \(B\) exclude
earlier neighbors. CRT gives independence of
\(E_p\) and the whole event \(A\). The error
introduced at this step equals
\(\Pr(E_p A B^c)-u_p\Pr(A B^c)\).
Union bounds give the two one-sided estimates.
Each previous error is multiplied by \(1-u_p\),
so summing and averaging proves the claim also
for the mixture. This compares complete periods
with the specified wheel. The actual intervals
are clipped and TF17 has further exclusions.

All 70 coprime toy cases were exact. Of 35 cases
with edges, 20 differed. Every case satisfied
the bounds. At even phase modulo two, forbid
2 and 3 modulo 4, 4 modulo 8, and 2 modulo 10.
The mixture predicts .30. The first two conditions
leave only 0 modulo 8, hence .20 after the last.

### Fresh exposure

There were 4,646 primes in the new band ending
at 370,727. Removing 38 previously examined short
orders left 4,608. The [period driver](prime_norm_window_wheel_quarticorbit.c)
processed 1,077,350,688 fresh positions, 129,491
period hits and 983,668 raw contacts. All 20 TF17
prefix counts agreed. Polynomial root counts
agreed in 779 checks with 457 direct substitutions.
On TF17 alone the band removed 148,496 positions
and left 10,761,234. The first ten releases went
from 2,502,111 to 2,467,726 and the next ten from
7,283,560 to 7,184,493. Previously scored bands
were deliberately omitted from these denominators.

| Model | First ten weighted errors | Next ten weighted errors |
|---|---:|---:|
| Ordinary | 2.061519 | 4.240629 |
| Orbit only | .979683 | 1.450835 |
| Original 360 marginal | .918282 | .987250 |
| Original 360 mixture | .918264 | .987254 |
| Extended 360 marginal | .910862 | .929235 |
| Extended 360 mixture | .910816 | .929180 |
| 2520 marginal | .904111 | .868310 |
| 2520 mixture | .904133 | .868273 |
| 27720 marginal | .888815 | .846171 |
| 27720 mixture | .888790 | .846254 |
| 27720 mixture rotated by two | 1.536905 | 2.974845 |

The last wheel expansion reduced mixture error
by 1.70% and 2.54%. At fixed 27720 the mixture
improved on its marginal by .00286% in the first
group and lost .00985% in the second. The groups
share trial primes. Neither difference establishes
an improvement in prime yield.

### Cost and reproduction

The fresh scan with output took .7905 seconds
inside the driver. Catalog selection, TF17 and
the new scan together took 1.576 wall seconds.
Compressed mask creation took .00884 CPU seconds,
27720 expansion .00878 and both large-wheel
predictions together .20134. The original 360
predictions took .05909. The model requires the
sieve's actual hits, which already give the full
elimination list. Charge zero discovery speedup.
The [conditional projection](prime_norm_window_wheel_quarticfifo.md)
stays near 138,000 years at .50, with the same
proof and replay costs, unmeasured T4 square and
deep-survivor assumptions. No qualifying prime.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_quarticorbit.c -o /tmp/prime_norm_window_wheel_quarticorbit
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticlifts.py
~~~

Reused the earlier build. The full run took 2.67
M4 CPU and 2.74 wall seconds, peak RSS 86,245,376
bytes. No GPU or cloud. Next bound the best possible
calendar for arbitrary trial depths and releases
before optimizing any more publication parameters.
