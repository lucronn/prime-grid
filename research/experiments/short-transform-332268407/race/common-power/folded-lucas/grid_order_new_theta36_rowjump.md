# Skipping empty rows in a 160-million-position prime search

For each trial prime, a short division loop finds the grid cells it
can strike. In a CPU comparison at 16,384 sampled rows the calculation
took **13–15 times less time** than checking those rows individually.
The comparison starts with the supplied residues for each trial prime.
It excludes generating trial primes, reducing the large inputs and
testing survivors. [Reproduction script](grid_order_new_theta36_rowjump.py)

For one fresh grid screened through \(2^{50}\), a 50% chance of
discovery with proof requires a budget of at least **2,581,215 long
tests** under the linked estimates. A cap of **2,596,000** suffices.
With one full write per square at 320 GB/s, one T4-year allows 731
tests and the discovery chance is **below 0.02069%**.
[Budget calculation](#how-many-tests-are-necessary)

Ranking the surviving cells by local patterns gave 254 successes
within seven tests on 512 reduced holdout grids. Random ordering
averaged 271.62. For the prize-size grid, a fixed score using each
cell's row, column and 9 × 9 neighborhood has a discovery ceiling
below 9.086% in 731 choices.
[Ranking experiment](grid_order_new_theta36_rowlearn.md) ·
[Local scores](grid_order_new_theta36_rowrank.md) ·
[First-strike histories](grid_order_new_theta36_rowmask.md)

Splitting the sampled rows across independent starts and sharpening
the trimming estimate lowered the best sufficient test cap to
2,587,346. The new calculation uses 256 starts and 9,778 columns.
[Sampler and checks](grid_order_new_theta36_rowstripes.md) ·
[Joint ranking and test costs](grid_order_new_theta36_rowjoint.md)

Two ways to share the long calculations reproduced every residue
on 576 reduced inputs. Both took longer than individual GMP powers.
Allowing variable-width fractions and different groups for each
operation gives a separate one-year discovery ceiling of **6.69%**
under the specified operand charges.
[Shared powers and filter bounds](grid_order_new_theta36_rowpower.md) ·
[One address word per column](grid_order_new_theta36_rowalt.md)

The sufficient cap is 45.46% lower than for the
[independent sampler through 150 million](grid_order_new_theta36_screenyield.md).
That comparison changes the screening depth. At the same \(2^{50}\)
cutoff, the [wrapped grid](grid_order_new_theta36_rowgain.md) has a
sufficient cap 6,000 lower and checks each sampled row per trial prime.

| Screen through | Long test cap | Success lower bound | Dense write years at cap |
|---:|---:|---:|---:|
| \(2^{40}\) | 3,244,000 | 50.00917% | 4,434.19 |
| \(2^{46}\) | 2,821,000 | 50.00890% | 3,856.00 |
| \(2^{50}\) | 2,596,000 | 50.01253% | 3,548.45 |

These are calculations for a fresh random draw. The complete schedule
has yet to run. The last column charges \(rN(N-1)\) bits for r tests,
with no early exit and all other costs omitted.

## Choosing the grid

Use the [certified step q](grid_order_new_theta36_screenyield.md#choosing-the-progression)
with \(N=332192810,\ X=2^N,\ D=\lceil X/q\rceil\).
Take \(T=2^{24},\ L=9770,\ m=16384,\ R=\lfloor D/2^{48}\rfloor\).
Choose Z uniformly in \([0,D)\) and V uniformly in \([1,R]\),
independently. Draw m independent indices t from \([0,T)\) with
replacement. Each selected row has L columns
\[
            n_{t,i}=1+q(D+Z+tV+i),\qquad 0\le i<L .
\]
Every candidate lies in \((X,3X)\). The row starts are ordinary
integer shifts with no wrap. This gives 160,071,680 positions,
counting repeated rows separately.

Pool the positions that survive the small-prime screen. Select a
uniform random ordering of at most r survivors, thinning uniformly
without replacement if necessary. Check the base-two Euler condition
in that order until the first pass. At that position try the
[order and discriminant proof](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime)
with one independent random base. Failure ends the attempt.

## Reporting the columns directly

Each trial prime p is coprime to q. Define \(a=-V\bmod p\),
\(b=-q^{-1}-D-Z\bmod p\). Row t has a strike in column i if and
only if \(i=b+at\bmod p\). For \(p>\max(T,L)\) and \(a\ne0\),
each resulting column identifies its unique row by
\(t=(i-b)/a\bmod p\). Look up its sampled copies in a dictionary.
For smaller p, use the ordinary progression within each sampled row.
For a zero slope, check the initial column once.

To report values below L in \((b+at)\bmod P,\ 0\le t<n\), start
at \(P=p,\ n=T\). Keep \(0\le a,b<P\). Reverse the progression
if \(2a>P\), changing b to its last value and a to \(P-a\).
This preserves the multiset. Handle zero slope directly. Otherwise
there are \(k=\lfloor(b+(n-1)a)/P\rfloor\le\lfloor n/2\rfloor\)
wraps. The minimum of the first run is b, and that of run j after
a wrap is \((b-jP)\bmod a,\ 1\le j\le k\).

* If \(a\ge L\), each run contributes at most its minimum. Emit b
  when eligible, then recurse on k terms with modulus a, slope
  \(-P\bmod a\) and start \((b-P)\bmod a\).
* If \(a<L\), enumerate from each run minimum in steps of a up to
  the cutoff, clipping the final run at its actual last value.
  Every run after the first contributes at least one output.

The descent therefore uses at most 25 levels plus work proportional
to the reported values. The original a and b give the row indices
even when the descent reverses the progression.

## How often a prime requires any row work

Put \(A=TL=163913400320,\ B=2^{28}\). For any trial prime
\(B<p\le Y\) and any fixed V, each of the A possible cells has
probability at most \(1/p+1/D\) of a strike over Z. The chance that
p touches the rectangle is at most \(\min(1,A/p)+A/D\). This covers
the whole rectangle, including unsampled rows.

Write \(\epsilon=0.05/\log^2 B\). For either \(f(t)=1\) or
\(f(t)=\min(1,A/t)\), let \(I_f=\int_B^Y f(t)/\log t\,dt\).
Partial summation of the [explicit theta bound](grid_reciprocal_wide.md#draw-and-size-bounds)
against the decreasing weight \(f(t)/\log t\) gives
\[
 \left|\sum_{B<p\le Y}f(p)-I_f\right|
 \le \epsilon(I_f+2B/\log B).
\]
The second integral is \(\operatorname{li}(A)-\operatorname{li}(B)
+ A\log(\log Y/\log A)\). For the number of reported values,
use \(A\sum_{B<p\le Y}1/p\le A\log(C_Y/C_B)\) with the
[primorial bounds](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
on \(C_u=\prod_{p\le u}(1-1/p)^{-1}\). Divide by the lower
bound for \(\pi(Y)-\pi(B)\) and add \(2^{-700}>A/D\).

| Y | Expected fraction touching any cell, upper | Mean values per trial prime, upper |
|---:|---:|---:|
| \(2^{40}\) | 44.339% | 1.421 |
| \(2^{46}\) | 1.806% | 0.03569 |
| \(2^{50}\) | 0.164% | 0.002840 |

The prepass still reads every trial prime. Each reported value has
an inverse conversion and dictionary lookup. The table counts cells
before checking which rows were sampled.

## Correlations between rows

The smaller slope range needs a new argument for the probability of
discovery. Condition on a good q. Put \(a_0=1/(N\log2)\),
\(\mu=La_0,\ \mu_+=\mu(1+2^{-52})\). For a fixed row let P count
its primes. The [single-row bounds](grid_order_new_theta36_rowgain.md#probability-that-one-row-has-a-prime)
apply over Z at each fixed V because \(D>2^{221243946}\).
Thus \(E P\le\mu_+\), \(E[P(P-1)]\le24\mu^2\), and
\(\Pr(P>0)\ge h=\mu(1-2^{-26})-12\mu^2\).

For two different rows \(s>t\), put \(d=s-t\). Fix columns i and j.
Change variables from Z to \(k=D+Z+tV+i\) and enlarge its range to
\([D+i,2D-1+i+tR]\), at a cost at most \(1+2^{-24}\).
For each prime \(1+qk\), the second value is
\(1+q(k+j-i)+qdV\). Its reduced class modulo qd gives a prime
probability over V of at most \(a_0 C(d)(1+2^{-58})\), where
\(C(d)=d/\varphi(d)\). A nonreduced class contributes zero.
For the first prime, count the classes of k modulo d in which both
values are reduced, using the same bound per class over the enlarged
interval, with the factor \(1/d\) for its share of that interval.

Both counts use the [simultaneous progression estimate](grid_order_new_theta36_reuse.md#simultaneous-prime-estimates).
Here \(d<T\) is below the possible exceptional conductor, all
endpoints lie in \([X/2,3X]\), and \(qdR\ge qR>X/2^{49}\).
The relative log-weight error is at most
\(6\cdot2^{49-143}+2\cdot2^{44+49-160}<2^{-59}\).
Also \(q/\varphi(q)<1+2^{-492}\). The two local estimates plus
interval enlargement give the pair upper bound
\[
 a_0^2(1+2^{-23})\prod_{\ell\mid d}
 \left(1-\frac1{(\ell-1)^2}
          +\frac{\ell}{(\ell-1)^2}[\,\ell\mid i-j\,]\right)
\]
over distinct primes \(\ell\). Each factor is the fraction avoiding
one or two forbidden classes times \((\ell/(\ell-1))^2\).

Expand the product into nonnegative terms indexed by squarefree
divisors e of d. If \(L=ue+r,\ 0\le r<e\), the number of ordered
column pairs congruent modulo e is exactly
\(L^2/e+r(1-r/e)\le L^2/e+e/4\). The first part sums to \(L^2\).
The excess is at most \(\tfrac14\prod_{\ell\mid d}2\ell/(\ell-1)\).
Average over ordered distinct t and s with denominator \(T^2\).
The frequency of \(e\mid d\) is at most \(1/e\) after removing
the diagonal. Thus the mean excess is below
\[
 \frac14\prod_{\ell\le T}
     \left(1+\frac{\ell+1}{\ell(\ell-1)}\right)
 =\frac14 C_T\prod_{\ell\le T}(1+\ell^{-2})
 <\frac12 C_B<18 .
\]

Let F be the fraction of the T rows that contain any prime, given
Z and V. Bounding each product of two indicators by the product
of their prime counts gives
\[
 \operatorname{Var} F
 \le\frac{\mu_++24\mu^2}{T}
   +\mu^2(1+2^{-23})(1+18/L^2)-h^2
 <4.366\cdot10^{-12}.
\]
Conditional on Z and V, the m row indices are independent. Taylor's
inequality for \(1-(1-F)^m\) gives success before trimming at least
\(1-(1-h)^m-\binom m2\operatorname{Var} F>0.50026146\).

## Effect of limiting the long tests

Let \(v=1/C_Y\). In complete periods of Z and V modulo a screen
prime, distinct rows have independent residues unless the prime divides
d. In that case the joint survival relative to \(v^2\) has exactly
the local factor above. All primes dividing d lie below Y. Within a
single row the [earlier variance argument](grid_order_new_theta36_rowgain.md#trimming-a-crowded-grid)
gives mean Lv and variance at most Lv.

For the actual finite box, use inclusion and exclusion through orders
255 and 256 for each event of survival at one or two positions. The
total exclusion mass is below \(2\log C_Y<10\). Each intersection
uses a modulus at most \(2^{50\cdot256}\). Rounding both coordinates
in each residue box costs a relative error at most three times this
modulus divided by R. The sum of the intersection masses is below
\(e^{10}<2^{15}\). Combined error per event is below
\[
  10^{256}/256! +3\cdot2^{50\cdot256+49+15-221243946}<2^{-820}.
\]

For the total survivors S, take \(\bar v=1/C_-(Y)\) from the
primorial lower bound. Mixing the same row with probability \(1/T\)
and using the cross-row estimate above gives
\[
 E S\le\lambda=mL\bar v+2^{-700},\qquad
 \operatorname{Var} S\le
 \lambda(1+(m-1)/T)+18m^2\bar v^2+2^{-700}.
\]
The margins cover the accumulated finite-box errors.
Use the [random trimming bound](grid_order_new_theta36_rowgain.md#trimming-a-crowded-grid)
\(\operatorname{Var} S/[4r(r-\lambda)]\) for losing all primes.
Subtract a further \(2^{-41}\) for setup, the exceptional q, Euler
false passes and a missed witness. Each individual position, given
its index and slope, has a longer uniform start interval than in
that bound. The budgets in the first table follow.

## How many tests are necessary?

Consider one fresh grid, a fixed cutoff and a uniformly random order
of surviving positions, counting repeats. A budget of k allows testing
the first \(\min(k,S)\) survivors. Count any prime in that prefix as
a success, even if an earlier false pass or a failed proof would stop
the real search. This gives an upper bound on discovery with proof.

| Screen through | Necessary cap for 50% | Sufficient cap | One-year upper, fresh q | One-year upper, fixed eligible q |
|---:|---:|---:|---:|---:|
| \(2^{40}\) | 3,226,757 | 3,244,000 | 0.01659% | 0.04864% |
| \(2^{46}\) | 2,805,753 | 2,821,000 | 0.01905% | 0.05589% |
| \(2^{50}\) | 2,581,215 | 2,596,000 | 0.02069% | 0.06072% |

The caps concern a fresh q. For the time columns, charge only
\(N(N-1)\) bits per test, one full write per binary square.
At 320 GB/s for 365 days this allows 731 tests. The necessary cap
at \(2^{50}\) costs 3,528.24 T4-years if exhausted. An early discovery
can stop the run sooner. A method that shares long calculations or
prioritizes specific positions needs its own analysis.

Let P count all prime positions, \(M=E S\), and let \(\sigma\)
bound the standard deviation of S from the preceding variance estimate.
The same finite-box calculation gives \(M\ge M_0=mL/C_+(Y)-2^{-700}\).
Condition on a good q. The bounds above give
\[
 E P\le U=m\mu_+,\qquad
 \Pr(P>0)=E[1-(1-F)^m]\le H=1-(1-\mu_+)^m .
\]
The second step uses concavity and \(E F\le\mu_+\). It accounts for
repeated row indices. Here \(U<0.695183\) and \(H<0.501024\).

Let A denote a hit in the prefix and \(p=\Pr(A)\). Given the grid,
each survivor has inclusion probability at most \(k/S\) when \(S>0\).
The union bound and Cauchy–Schwarz give
\[
 M_0p\le Mp\le E[S\,1_A]+\sigma\sqrt p\le kU+\sigma\sqrt p .
\]
Solve the quadratic in \(\sqrt p\) and add \(\epsilon=2^{-41}\) for
exceptional draws. For the last column fix any q of the specified
size and factor constraints, still drawing Z, V and the row indices
at random. Each position varies over one reduced class in an interval
of length qD as Z varies. [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
gives \(U=2mL(1+2^{-492})/(221243946\log 2)\) as an alternative
upper bound on \(E P\). This uses \(D>2^{221243946}\) and the
survivor moments, independently of the good-q prime estimates.

For an overall 50% chance, some good q must have \(p\ge t=1/2-\epsilon\).
For this q, \(\Pr(P=1)\ge 2\Pr(P>0)-E P\ge2t-U>0\).
On a grid with exactly one prime position, the conditional miss
probability satisfies
\[
 (1-k/S)_+\ge 1-k/M-(M-S)_+/M .
\]
For \(S\ge M\) this follows by monotonicity. For \(k<S<M\) use
\(k/S-k/M\le (M-S)/M\), and for \(S\le k\) the right side is
nonpositive. Since \(E(M-S)_+=E|S-M|/2\le\sigma/2\), for \(k<M\)
we obtain \(H-t\ge (2t-U)(1-k/M)-\sigma/(2M)\). Consequently
\[
 k\ge M_0-\frac{M_0(H-t)+\sigma/2}{2t-U}.
\]
The same bound holds trivially for \(k\ge M\). At \(2^{50}\) the
right side is 2,581,214.98205. Rounding up leaves 14,785 tests
between the two bounds.

## Checks and timings

An exact control enumerated all 11,760 grids with \(q=7,\ D=147\),
\(0\le Z<D,\ 1\le V\le5\), two ordered row indices in \([0,4)\)
and three columns. Screening by 2 and 3 left zero to four positions.
For every cap and every subset size the replay checked the weighted
hit inequality and the single-prime miss inequality by enumeration.
The hit probability rose from \(33821/70560\) at cap two to
\(1699/3360\) at cap three.

The replay checked the multiset emitted by 160,225 short progressions
at four cutoffs each, including composite moduli and repeated values.
On 128 reduced grids with 181-bit candidates, all 65,536 decisions
agreed with independent primorial gcds. The 4,638 surviving positions
contained 526 prime occurrences. Of 128 grids, 62 required trimming.
After 1,221 Euler tests, 124 grids returned a certified prime.

For the timing experiment, use the full m, T and L with a reduced
181-bit prime search. Sample actual trial primes uniformly without
replacement in the upper half of each stated bit range. Check every
reported count with two independent Euclidean floor sums. The direct
scan uses vectorized 64-bit arithmetic in two 12-bit index pieces.
The middle method skips empty rectangles and scans all sampled rows
otherwise. The last method lists only affected cells and looks up
their sampled rows. Times are median CPU milliseconds over three
orders on one low-priority thread.

| Bits | Trial primes | Nonempty | Cells reported | Sampled strikes | Direct ms | Skip empty ms | List cells ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 38 | 4,096 | 2,440 | 3,292 | 4 | 163.067 | 107.596 | 12.082 |
| 40 | 1,024 | 209 | 226 | 0 | 44.772 | 11.977 | 3.001 |
| 46 | 1,024 | 5 | 5 | 0 | 42.411 | 2.938 | 2.892 |
| 50 | 1,024 | 0 | 0 | 0 | 41.117 | 2.888 | 3.104 |

All three methods agreed on every sampled strike. The three higher
ranges had zero sampled strikes. Six deliberately planted strikes
per range checked both boundaries and interior positions separately.
An independent comparison on 7,000 small grids included duplicate
rows and 1,807 zero slopes. The timings measure the row calculation
after reducing q, Z and V, with no extrapolation to GPU speed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowjump.py
~~~
