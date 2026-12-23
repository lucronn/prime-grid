# Actual quartic coincidences above TF18

## Protocol · December 20, 2026

The [first two-sign test](prime_norm_window_wheel_quarticshiftdual.md)
found no coincident progressions on shared coordinates
through TF18. The [abstract counterexample](prime_norm_window_wheel_quarticaligned.md)
allows survival to increase. Test this on the actual
633 rows under the same common translation.

The prime-researcher agent first projected polynomial
roots onto the common parts of pairs of periods above
TF18. It found a first collision at \(p=214607,q=275923\)
on two rows, with \(m=15329\) and predicted exact peak
ratio \(15329/15328\). Independently verify the first
occurrence with integer orbit scans, the two proposed
anchors \(a=83049277,83048393\), the earlier control
count of 34,564 compatible pairs and the exact
pointwise maximum through 275,923. Include the
small-prime witness and original TF17 requirements.
Check the field width of a maximizing candidate.

Freeze the full new band through TF19 before assessing
its effect. The test includes all cross-band pairs
with the smaller prime above TF17. Use the necessary
period divisibility test first, scanning only primes
that can share an outside coordinate. Require two
independent period calculations, direct checks of all
claimed simultaneous hits by modular evaluation and
a second scalar scan of the first collision primes
and a sample of others. If residual powers need more
than one digit, group by prime base and account for
nested congruences or report the uncovered part.

Bound the ratio of joint to marginal no-strike
probabilities at every anchor including outside
the physical interval. At each prefix, count each
duplicate against a later prime once for every
earlier overlapping prime, an overcharge in case of
triple hits. Include the worst case for each row
and parity separately. Retire a 1% benefit in this
band if a uniform upper bound is below 1.01, and
report whether the bound can be attained. Test
whether the previous conditional ceiling still
rules out five direct attempts under the revised
hybrid model. No extrapolation to higher joint
bands or actual prime probabilities.

Target six seconds of additional single-thread M4
CPU time, low priority. No GPU, cloud, training or
full target powers. The agent's exploratory results
set the reproduction target only. The later band
is held out for the upper bound.

### Follow-up after the TF19 scan

The initial unrestricted ratio bound reached 61/60
on one row. The necessary exponent class is 1,571,665
modulo 126,270. Its only representative in the 26 bins
lies outside the measured width and has factors 7 and
37. Check which of these factors are forced on the
entire class. Charge every other observed coincidence
only if its pair of progressions can be reached after
the TF17 sieve. Test all primes with period dividing
the prescribed anchor modulus. This is a necessary
test, so a pass remains unresolved. Recheck the
1% gate and the five-attempt bound on that enlarged
set. Look for an eligible physical witness attaining
the new maximum, including every other moving group.
If there is a gap, retain both bounds. Use already
measured widths or verify the affected ones directly.
These checks use the observed coincidences.

### Finite-window refinement

Of the 29 collisions, ten have at least one forced
TF17 factor. The largest remaining case has \(m=127\).
All six compatible offsets in 26 bins have TF17 factors.
The next offset of 116,669, in bin 29 of the earlier
53-bin plan, passes direct trial division through TF19.
Two other surviving progressions have \(m=5657\).
Verify whether the 53-bin and 26-bin windows attain
their respective ratio bounds. Use exact rational
ratios on all affected groups. If competing strikes
reduce the simultaneous gain, check a wheel refinement
using the product of those other coordinate periods,
provided it fits 64 bits. Preserve the unrefined
result. Allow three more local CPU seconds for the
additional witness verification and final regression.

The agent found competing pairs in every class
\(H+jL,\ 0\le j<60\) after retaining only large
coordinates \(\ell>16384\) with \(p-1=d\ell\)
and \(d\mid60L\). Independently check its lower
bit lengths 110, 79 and 92 by the recorded orbits.
Require their product to exceed \(2^{64}\) in
every class before asserting strict inequality
over all refinements of the three leading classes.

## Result

For the [26-bin plan](prime_norm_window_wheel_quarticdual.md)
the largest possible increase in exact translated
survival relative to the conditional marginal product
through TF19 lies between **.01767928% and .01768033%**.
For the larger 53-bin strip the corresponding range
is **.79364958% to .79365076%**. Each lower endpoint
comes from an actual eligible anchor. The upper bounds
allow a different extra wheel up to 64 bits at each
anchor. Both bands fail the 1% test. The very first
increase occurs already at 275,923. Thus the sign of
the [TF18 comparison](prime_norm_window_wheel_quarticshiftdual.md)
does change.

### Periods and simultaneous progressions

The [period check](prime_norm_window_wheel_quarticcoincidence.py)
computed \(D_p=\operatorname{lcm}(2,\operatorname{ord}_p(-2))\)
by removing prime factors. The [native replay](prime_norm_window_wheel_quarticcoincidence.c)
independently used twice the order of four on all
31,139 primes in the new interval above TF17. As
before put \(d_p=\gcd(D_p,W_0), m_p=D_p/d_p\).
There were 24,177 fixed primes and 6,962 moving primes
on 5,272 coordinates. The 1,092 shared coordinates
touch 2,782 primes and 2,726 pairs. Orbit generation
on just these primes used 648,954,018 of 6,854,810,258
possible exponent phases, a 90.53% reduction in
this audit. All 39 scalar checks agreed with the
packed generator. The independent field-root approach
of the prime-researcher agent uses \(D_p=2n_p\),
\(g=\gcd(n_p,n_q)\), and parity \(r\). For each root
\(x\), matching
\((x/(-2)^r)^{n_p/g}=4^{j n_p/g}\bmod p\)
to the corresponding equality at \(q\) with the
same \(j\bmod g\) tests the shared exponent. Each
equality already implies subgroup membership by
raising to \(g\) and using the order of four.

At fixed row \(v,s\) two orbit hits \(h,k\) can both
be active at an anchor when they agree modulo
\(\gcd(d_p,d_q)\). They strike together when they
also agree modulo \(\gcd(D_p,D_q)\). Among 357,265
compatible progression pairs just **29** satisfied
both conditions. They occurred on 24 pairs of primes
and **29 distinct triples** of multiplier, sign and
parity. The earlier TF18 subtotal of 34,564 compatible
pairs and no coincidences agreed. CRT reconstruction
of an absolute exponent \(H\bmod\operatorname{lcm}(D_p,D_q)\)
and evaluation modulo \(pq\) passed on all 29 cases.
All eligible starting exponents for such a coincidence
satisfy \(a=H\bmod L\) with \(L=\operatorname{lcm}(d_p,d_q)\).

### Maximum contribution of one overlap

Let \(u\) be the probability of an earlier union on
one coordinate, \(v'\) the new event probability,
and \(w\) their intersection. The change in the ratio
of joint to separate survival is bounded by
\[
 \frac{1-u-v'+w}{(1-u)(1-v')}\le\frac1{1-w}
\]
because the cross-multiplied difference equals
\((u-w)(v'-w)\). Zero marginal survival also forces
zero joint survival. An overlapping pair of atoms
on the same prime-power coordinate costs at most
\(w=1/\max(m_p,m_q)\). By the distinct triples
there can only be one such pair at any fixed
row and parity. Other coordinates have ratio at
most one. The only higher power occurs at 470,597,
with residual 49 sharing a coordinate with two
residual sevens at 268,913 and 403,369. There are
no coincidences in this group. A refinement
\(W=\operatorname{lcm}(W_0,U)\) at seven either
permutes the residues, leaves a single moving prime
or fixes all three. On the other coordinates it
only permutes or fixes the entire group. All upper
bounds therefore extend to refinements.

In increasing \((q,p)\) order with \(q>2^{18}\),
the first 63 pairs had no coincidence. At
\(p=214607,q=275923\) the even periods are 214,606
and 275,922, the fixed parts 14 and 18, and the shared
modulus 15,329. The two absolute exponents and their
verified direct anchors were as follows.

| \(v,s\) | \(H\) | \(a\) | Base | Full ratio through \(q\) |
|---|---:|---:|---:|---:|
| −154, +1 | 1,425,091 | 83,049,277 | 3 | 1.0000652331578066 |
| −21, −1 | 997,445 | 83,048,393 | 7 | 1.0000652400835073 |

Both have no prime divisor through \(q\) at the
actual exponent. The second attains \(15329/15328\)
exactly. The first loses a little on 18,917, 19,259
and 26,407. Exact rational union counts under
\(W_0 z\) agreed with the agent's projection check.

### Removing impossible phases

Before screening the largest upper ratio is 61/60,
at \(p=171167,q=334891,v=-235,s=1\).
The fixed parts are 2,806 and 5,490. The required
\(a=1571665\bmod126270\) gives \(a=1\bmod6\), hence
\(f((-2)^a)=f(-2)=-931\bmod7\). Every such anchor
was already struck by seven. The one representative
in the 26 bins has factors 7 and 37 and offset 93,883
exceeding its 24,006-position width. Only the factor
seven is needed for the entire progression. Checking
all TF17 primes \(r\) with \((-2)^L=1\bmod r\)
eliminated ten of the 29 coincidences. The other
19 pass only this necessary check.

The largest remaining case uses \(m=127\),
\(v=59,s=1,p=193549,q=354839\), and
\(a=652463\bmod16764\). The six offsets through
bin 26 are \(16085+16764j,\ 0\le j<6\). Direct
factors are respectively 11, 17, 541, 17, 29, 11.
The next representative is eligible in bin 29.
For 26 bins the next two possibilities are on
\(m=5657,v=94,s=1,p=147083,q=373363\), with
\(H=802432,1611383\) and \(L=286\). All other
remaining cases have strictly greater \(m\).

| Bins | Direct anchor \(a\) | Base | Other decreasing coordinates | Full TF19 ratio |
|---:|---:|---:|---:|---:|
| 53 | 83,164,871 | 3 | 12 | 1.0079364958084684 |
| 26 | 83,055,460 | 5 | 13 | 1.0001767561406492 |
| 26 | 83,054,459 | 7 | 10 | 1.0001767928362266 |

Every anchor passed direct trial division through
TF19, the small witness rule and the field width
check. Loss-free refinement of these anchors requires
at least 184, 193 and 153 bits respectively using
the observed other groups, which here all have prime
residual period. The full ratios use rational counts
on every shared group, with no independence assumption
inside a group.

### Strict upper bounds over whole progressions

For each progression keep only \(\ell>16384\)
shared by primes \(p\) with \((p-1)/\ell\mid60L\)
and \(\ell\nmid W_0\). At these primes activation
is fixed on each of the 60 classes \(H+jL\bmod60L\).
The root projection and integer orbit methods give
the same minimum bit lengths **110, 79, 92** for the
product of coordinates with at least two active primes,
in the order of the table. Every such pair is disjoint
since the only coincidence on that row and parity is
elsewhere. Each shared prime coordinate is at most
87,381. Indeed among \(2\ell+1,4\ell+1\) one is
divisible by three, so the larger of two trial primes
must be at least \(6\ell+1\). For bit length \(b\)
an extra \(U\le2^{64}\) leaves a product at least
\(2^{b-1-64}\), hence at least 3, 1, 2 remaining
coordinates respectively since each is below \(2^{17}\).

Two disjoint active primes on such a coordinate give
a ratio at most \(1-1/(\ell-1)^2\), by taking their
strike counts at least one each. Subsequent disjoint
events can only reduce it further. Multiplying the
local ratio \(m/(m-1)\) by
\((1-1/87380^2)^{3,1,2}\) with the respective
exponents gives upper ratios 1.007936507541,
1.000176803264 and 1.000176803133 rounded up.
This also rules out equality with the local upper
ratio even outside the physical window. The
certificate uses the first ratio on 53 bins and
the larger of the last two on 26 bins.

### Implications and cost

Even charging the entire 53-bin increase to the
[conditional five-slot ceiling](prime_norm_window_wheel_quarticwheelcap.md)
gives at most .498414, and the 26-bin increase gives
at most .494577. A tighter argument keeps **.49448875**
in both cases. The earlier lower bound of 2.2374
on total strike mass used only primes above
\(\exp(180000)\). The numerator from all lower primes
was bounded by one. Any exact joint survival through
TF19, or through any cutoff at most \(\exp(180000)\),
also has that bound. The denominator is unchanged.
This observation requires multiplying the early
joint survival by the remaining marginal survival
product at the same fixed phase. The GRH hypothesis
and the conditional prime-rate model are still needed
for the discovery interpretation. In particular the
argument gives no control of coupling between the
early and later events. None of these ratios is a
measured prime enrichment.

The [new two-row T4 price](prime_norm_window_wheel_quarticinner.md)
puts the eight releases at .500083251 in **296,748.23
projected years** including 294,320.58 primary T4
years and 261,759.06 concurrent M4 years, full builds,
corrections, reserve and wider independent proof.
There are 2,181,282 slots, 725,134,745,200,166 primary
squares and a modeled 2,353.07-year delay at the sixth
release. No schedule credit from this experiment.
No full power, new prime label or claim.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticcoincidence.py
~~~

Initial work used 5.38 M4 CPU seconds. Adding the
whole-class check and final regression used 2.69
more for 8.07 CPU and 8.63 wall seconds overall,
peak RSS 66,043,904 bytes. The agent separately
reported 2.84 CPU seconds including exploratory
and independent checks. No additional GPU or cloud.
The small gain and the unused lower part of the
high-prime product retire deeper pair enumeration
as a route to a large forecast improvement. A
stronger test must address how joint selection
changes the higher-prime marginals or the cost
of the prime search itself.
