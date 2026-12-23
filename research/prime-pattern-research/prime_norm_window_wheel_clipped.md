# A joint congruence inside the real endpoints of an ordinary suffix

## Protocol · 2026-12-20

Use the [one-word inventory](prime_norm_window_wheel_precision.md)
with 20 × 268,536 ranks, a shared prime between \(2^{63}\)
and \(2^{64}\), the full intercept and all short draws.
Keep the passing wheel through \(2^{25}\), 4,539 total
calls and every earlier slot, setup, reserve, digit, proof
and execution charge. Do not change the inventory order.

For a rank interval \([a,b]\), keep both signed coordinate
clips and the exact real annulus \(t_a\le F(x,z)\le t_b\).
Ask if \(F(x,z)\equiv t_i\bmod HM\) for at least one
actual rank \(i\in[a,b]\), with the full joint quadratic,
wheel step \(H\) and \(M\) fixed before the draw.
Allow the test itself for free. On inconclusive empty
intervals allow arbitrary subdivision. Compare to exact
integer rank matches, including singletons and genuine
empty suffixes. Test whether much coarser congruences can
skip most of the empty runs. The [partial diagonal](prime_norm_window_wheel_diagonal.md)
left millions of comparison bits unchecked at one
interior rank. [Top-bit aliases](prime_norm_window_wheel_keyhole.md)
used translations outside the required real interval.
Here keep translations strictly **between adjacent ranks**,
counting only edges with both endpoints empty.

* Set \(T=2^{166096404}, R=2^{128}T\). At
  \(M=T2^{44}\) put \(2^{20}\) positive translated
  levels between each two consecutive ranks. Test
  the stronger fixed power \(M=T2^{100}\) charging
  small slopes. Predict an upper probability below
  .50 of successful inventory with at most one million
  cuts between adjacent empty ranks. Include all
  smaller dyadic moduli by divisibility. Compare
  charging just one translation and treating the
  translated occupancy counts as fully correlated.
  Require the centered second moment across edges
  and distinct shifts. Use the [elementary two-root
  bound](prime_norm_window_wheel_occupied.md) for shifts
  at one edge and the [panel moments](prime_norm_window_wheel_caps.md)
  for all other pairs. Include equal ranks in
  different panels. Preserve all exceptions and test a
  small family of moduli containing off-wheel factors.
* At \(M=T2^{10}\) try \(2^{54},2^{55},2^{56}\)
  translations per edge. Count distinct spurious
  integer pairs in the clipped intervals between empty
  endpoints. Require probability above .95 of exceeding
  annual traffic at one transferred bit per such pair
  and 320 decimal GB/s for \(2^{55}\). Check whether
  counting occupied levels alone suffices. Charge
  multiplicity one by the actual prime and false-mark
  estimates and charge all possible inter-panel
  coincidences, including the common denominator.
  Compare this list limit with the number of cuts.
* Check every interval, both coordinate signs and
  every allowed subdivision on tiny panels, using
  direct integer and congruence lists and separately
  a divisor count. Test a clipped modular reader via
  residue and range extrema, including nonunit slopes.
  Reject any missing exact hit, mistaken negative,
  cut overcount or count of a spurious site outside
  the real interval. Test the second-moment argument
  on explicit correlated mixtures, the local Selberg
  formula on small complete periods, a shared-prime
  difference and an offset collision. Price the most
  favorable surviving path, including every inconclusive
  split, list and endpoint acquisition. One low-priority
  M4 thread, symbolic production exponents, no production
  labels, predictive training, GPU or cloud.

### Extremal interval refinement before replay

For each pair in the joint \(H\)-conic and the panel
annulus, locate its real gap \(j\). Keep the greatest
compatible rank at or below \(j\) and the least at or
above \(j+1\). Each determines an interval of possible
cuts. Test the greedy minimum hitting set against every
partition of all empty runs. Try keeping only one of
the two extrema and treating the number of contaminated
edges as sufficient for the general modular reader.
Control with the stricter reader requiring that the
tested rank be nearest the real energy. Require every
physical obstruction to persist at this stricter test.

For the physical cut bound, use the normalized number
of occupied translations per edge. Subtract the square
of the average before applying Cauchy on the bad event.
For the literal traffic bound, subtract the expected
number touching occupied endpoints and charge deviations
of the total via its centered positive part. Check
the exact finite mixture inequality. Compare the two
adjacency orientations and require distinct levels
across panels from the shared rounding law.

The first replay passed all discrete checks. It stopped
when two algebraically identical covariance expressions
for a single translation differed at the 65-digit
decimal rounding boundary. Use the original expression
directly for that case and reserve the strict comparison
for more than one translation. Report the full
single-translation deviation as a control.

### Enlarged comparison after the first complete replay

The one-million-cut and \(2^{55}\)-translation tests passed.
Raise the traffic modulus to \(T2^{68},T2^{69},T2^{70},T2^{71}\),
still requiring the nearest rank and both endpoints empty.
Also let the common modulus depend on all short draws
before seeing the uniform intercept. Translate the
intercept separately for each \(d\), paying total
variation at the ends instead of reusing the sharper
averaged-flag multiplier. Require over 900,000 cuts
for smooth moduli and 800,000 even with arbitrary
rough factors at \(M\le T2^{100}\). For the latter
claim, compare a factor-count bound with the log
capacity of all inert primes in \((2^{25},2^{28}]\)
by explicit partial summation under GRH. Test the
capacity replacement on complete tiny prime subsets.

## Result

Every supplied signed coordinate pair in the base
conic needs at most **two rank extrema**. Each gives
one interval of permitted split points. A greedy
algorithm finds a minimum set of splits for certifying
the empty runs, with no rank sweep per pair.

Even giving the clipped congruence decision for free,
one million splits between empty neighbors give a
success ceiling below **.496943** on the 20-panel
inventory when the multiplier \(M\) divides
\(2^{166096504}\). Both the coordinate bounds and
the exact endpoints of each rank interval are retained.
The conclusion persists when the only allowed rank is
the nearest one to the tested energy. When the common
multiplier is selected from all short draws before the
long intercept, arbitrary \(M\le2^{166096504}\) still
give a ceiling below **.470845** with 800,000 splits.

At \(M=2^{166096474}\), the probability of more than
**80,787,456,000,000,000,000** distinct spurious
signed pairs strictly between adjacent **empty** ranks
is above **.964017**. An explicit list with one bit
per pair would exceed a T4 year's traffic allowance.
The probability results assume Dirichlet GRH. The
split bound concerns covering empty runs by negative
interval decisions. The list bound concerns explicit
traversal. Neither charges a new joint computation
that could certify many gaps in a single aggregate.

### Exact interval extrema

Put \(r=166096404,\ T=2^r,\ X=T^2,\ Y=2^{25}\),
\(R=2^{128}T,\ V=2^{240}T,\ P=\prod_{5\le p\le Y}p\),
\(A=2^{110730963}, H=AP\). Use the [prescribed law](prime_norm_window_wheel_precision.md)
on 20 panels of \(l=268536\) ranks. In one panel
\[
  t_i=t_0+Hwi,\quad
  t_0=(X+12A-16)/72+Ac+H(v+a_j),\quad
  F(x,z)=2x^2+x+9z^2-2z .
\]
Here \(c\) is any fixed passing residue, \(v\) is uniform
below \(V\), \(a_j\) is its panel offset and \(w\) the
common odd slope. The [two-band law](prime_norm_window_wheel_twobands.md)
uses a prime \(2^{63}<q<2^{64}\), fresh
\(h=1+x'+y'\) from independent uniforms below
\((q-1)/2,(q+1)/2\), and \(b'<q\) uniform. With
\(s=\lfloor(hR+b')/q\rfloor\), an offset is \(1+s\)
and the slope is \(3+2s\). All labels are \(72t_i+17\).
Each unary energy is clipped to \([0,X/32)\) with
signed coordinates in \([-T/2,T/2)\). Throughout
the panel both bounds hold automatically for every
representation, since \(X/72\le t_i<X/64\), both
unaries are nonnegative and each exceeds \(X/32\)
outside its coordinate bounds.

For a closed integer rank interval \([a,b]\), the
joint decision retains these clips and tests
\[
 t_a\le F(x,z)\le t_b,\qquad
 F(x,z)\equiv t_i\bmod HM,\qquad a\le i\le b.          \tag{1}
\]
A negative answer proves emptiness. An exact site
satisfies (1) and persists even if the tested rank
must be nearest to the energy. On a singleton this
decision is exact for any multiplier.

Supply the pairs in the panel annulus with
\(F=t_0\bmod H\). The miniature implementation sorts
the vertical energies by residue and uses the two
real endpoints in the required residue class per
horizontal input. For each supplied pair set
\(u=(F-t_0)/H\). If \(u=wi\) it is a true site at
rank \(i\). Otherwise let \(j=\lfloor u/w\rfloor\).
Its real energy is strictly in gap \(j\), between
ranks \(j\) and \(j+1\). Write \(g=\gcd(w,M)\).
Unless \(g\mid u\), it cannot contribute. Otherwise
the compatible ranks have residue
\[
     i_0=(u/g)(w/g)^{-1}\bmod M/g.
\]
For period one take residue zero. The greatest
compatible rank at most \(j\) is
\(i_-=j-((j-i_0)\bmod M/g)\), the least larger one
is \(i_+=i_-+M/g\). Discard any outside the panel.
An interval contains the energy exactly when it
contains both endpoints of the gap. If it also
contains any compatible rank, it contains one of
these extrema. It follows that the two minimal
forbidden rank intervals are
\[
            [i_-,j+1],\qquad [j,i_+].
\]
Keep only intervals within empty runs. Each remaining
interval needs a cut in its inclusive edge range,
respectively \([i_-,j]\) or \([j,i_+-1]\). Sort by
right edge, take the earliest right edge, then skip
every range containing the chosen edge and repeat.
Moving any solution's first cut in the earliest range
to that right endpoint retains every range it covered,
so induction proves minimality. Equivalently one may
retain only the largest left edge at each right edge
and sweep those endpoints once. In the nearest-rank
version a false pair only forbids joining its two
neighbors if their nearest rank is compatible. Break
ties toward the lower rank. The obstructions below
are strict, so no tie convention affects them.

The resulting partition also gives a lower bound
on the number of negative intervals needed in an
overlapping cover. An interval cannot cover ranks
on opposite sides of a forbidden adjacent edge.
True occupied indices may even be supplied for free
in this argument. The missing operation is computing
the needed endpoints without supplying the conic.

### A translated population inside a single gap

Use all \(n=20(l-1)=5370700\) edges. Choose an integer
\(D\) and put \(d=1,\ldots,D\). At each left endpoint
test the translated levels
\[
                         t_i+HMd.                       \tag{2}
\]
On \(w>2MD\) they are strictly inside the gap,
closer to \(i\), satisfy (1) with that very rank and
belong to the same fixed wheel class. Any representation
of (2) forces a cut if the two neighbors are empty.
This holds simultaneously for any choice of divisors
of \(M\) on subintervals. For \(M\le T2^k,\ D=2^h\)
let \(\alpha=2^{k+h-128}\). Since \(w>2h_*R/q\)
for its numerator \(h_*\), the low-slope exception
has probability bounded by
\[
        s(k,h)=2\alpha(\alpha+2^{-63})/(1-2^{-126}).
\]
This is the sum of \(4\min(i,q-i)/(q^2-1)\) over
\(1\le i<q\alpha\). At \(k=100,h=20\) the cost
is below .000030518. All translations considered
are at most \(R\). Even on the low-slope exception
the occupancy bounds used for them apply before
removing that event.

Write \(O(y)\) for the exact occupancy at lift \(y\).
The [fixed-class estimate](prime_norm_window_wheel_caps.md)
gives
\[
             a=.00041311427,\qquad b=.00041311433
\]
as lower and upper rates on intervals of \(R/2\)
or more consecutive lifts, or with step \(2j\) for
\(1\le j<2^{19}\). This applies on the original
padded range extended by \(R\). The upper label
remains below \(1.57X\) by the same size bound.

### Two translations at one edge

We need an upper bound on simultaneous occupancy
at two lifts with difference \(M d'\ne0\), including
the possibility of one untranslated level. Average
over any interval of at least \(V\) consecutive lifts
in the padded range. Assume \(M d'\) has at most \(k\)
distinct inert prime factors above \(Y\). Let
\(Z=2^{83048000}, B=P/\varphi(P)\) and
\(m_0=(\pi/\sqrt{18})\prod_{p\mid P}(1-\chi_{-8}(p)/p)\).
An upper bound is
\[
        U_k=\frac{3Bm_0\exp((4+2k)/(Y-1))}
                         {\log Z-3}+2^{-200}.            \tag{3}
\]
Here \(U_0<5.3615640\cdot10^{-7}\).

For detail, take the [two-root Selberg square](prime_norm_window_wheel_occupied.md)
on inert primes above \(Y\) through \(Z\), omitting
those dividing \(Md'\). At every remaining prime
the two roots are distinct because the step
\(72H\) is a unit there. The forbidden event
\(p\parallel N\) at either root has density
\(g(p)=2(p-1)/p^2\). The complete-period mean of
the square is \(1/G(Z)\) with
\(G(Z)=\sum_{d\le Z}\prod_{p\mid d}g(p)/(1-g(p))\)
on squarefree supported integers. The bound is
pointwise at joint occupancy. At every prime the
two exact-one events expand into four signed CRT
classes. Since the Selberg coefficients are bounded
by one, the endpoint cost is at most
\(Z^2(1+\log Z)^6/V<2^{-200}\). The passing class
has been fixed, so there is no further conditioning
on the wheel.

In the harmonic lower bound for \(G\), the convolution
\(u=1*(\mu\chi_{-8})\) gives
\(\log Z-3\le L(1,\chi_{-8})\sum_{n\le Z}u(n)/n\).
The omitted small factors contribute \(2B\Gamma\),
\(\Gamma=\prod_{p\mid P}(1-\chi_{-8}(p)/p)\);
\(2B\Gamma L(1,\chi_{-8})=3Bm_0\).
The positive powers of each larger inert prime
contribute \(2/(p-1)\). At retained primes this is
at most \(g(p)/(1-g(p))+4/(p-1)^2\). Expanding and
dropping the cutoff on just the extra terms costs
at most \(e^{4/(Y-1)}\). Deleting the specified
inert factors costs at most
\(\exp(2\sum_{p\mid Md',\,p>Y,\ {\rm inert}}1/(p-1))\),
which gives (3). The [product census](prime_norm_window_wheel_conditional.md)
has \(3B/((2r+1)\log2)\le13404080092/10^{17}\)
and \(m_0<.9999847024339\).

### Centered count across edges

For a fixed \(M\) put
\[
 f(y)=D^{-1}\sum_{d=1}^D O(y+Md),\qquad
 z=b/D+(1-1/D)U_k .
\]
The mean lies in \([a,b]\) on all the specified
intervals. Its second moment is at most \(z\) on
the long intercept and on the padded interval,
by (3). Take \(k=0\) for dyadic \(M\) and \(D=2^{20}\),
and \(k=2\) for \(D\le2^{56}\) since the nonzero
differences have at most two prime factors above
\(2^{25}\). Charge any additional omitted factors
of \(M\) separately.

Index edges by \(e\) and put \(f_e=f(v+a_j+iw)\),
\(S=\sum_e f_e,\ Q=\sum_e f_e^2,\ \mu=na\).
We have \(\mathbb E S\ge\mu\) and \(\mathbb E Q\le nz\).
With \(\delta_1,\delta_2\) the [actual transform
error bounds](prime_norm_window_wheel_ordered.py)
at lower exponent 63 and \(p=1+2^{-91}\), put
\[
\begin{split}
 d_0&=b-a+\delta_2\sqrt{pz},\\
 \sigma^2&=nz+n(l-2)(p(b^2+\delta_1z)-a^2)\\
 &\qquad+n(n-l+1)(b^2+d_0^2-a^2).
\end{split}
\]
Then \(\operatorname{Var}(S)\le\sigma^2\).
This is the [weighted panel estimate](prime_norm_window_wheel_suffix.md)
with \(l-1\) entries per panel. The padded squared
norm is at most \(Vpz\). Distinct edges in one panel
use the slope bound by enlarging the first interval
before averaging. Different panels, including the
same rank in two panels, use the conditional offset
mean and its RMS error. Keeping \(z\) in those two
errors avoids assuming independent shifts. At
\(D=2^{20}\) and dyadic \(M\),
\(\mu=2218.712809889,\ \sigma<2.076692\).
One translation alone gives \(\sigma<47.127025\)
and its second moment gives no useful cut bound.

Let \(E\) be the event of at most \(m\) edges with
positive \(f_e\), of probability \(p_0\). Pointwise
Cauchy implies
\[
   Q-S^2/n\ \ge (1/m-1/n) S^2\,1_E .
\]
The covariance of \(S,1_E\) has absolute value at
most \(\sigma\sqrt{p_0(1-p_0)}\).
Taking expectations and applying Cauchy on \(E\)
itself yields
\[
   \big(\mu\sqrt{p_0}-\sigma\sqrt{1-p_0}\big)_+^2
     \le c^2:=\frac{nz-\mu^2/n}{1/m-1/n}.
\]
For \(c<\mu\), solve this increasing inequality to get
\[
 p_0\le\left(\frac{\mu c+\sigma\sqrt{\mu^2+\sigma^2-c^2}}
                       {\mu^2+\sigma^2}\right)^2 .
\]
On a successful inventory at most 4,519 occupied
indices are present. At most twice this many edges
can touch one. Thus success with \(K\) cuts implies
the above event with \(m=K+2\cdot4519\), or a charged
exception. Add \(s(k,h)\) using the size exponents
and \(2^{-59}\) for the draw. For smooth \(M\)
through \(T2^{44}\) the million-cut ceiling is .496913.
Through \(T2^{100}\) it is .496943, or .496987 with
up to 1,000 rough factors. These are bounds for each
fixed multiplier and all its divisors simultaneously.

### Allowing the short draws to select the multiplier

Take one common \(M\le T2^{100}\) selected before
seeing \(v\), with \(D=2^{20}\). Conditional on
the short draws, translating \(v\) by \(Md\le R\)
changes its law by total variation at most
\(R/V=2^{-112}\). For each fixed \(d\), compare the
translated count to the ordinary count centered at
\(na\). Its squared deviation is bounded by \(n^2\).
By convexity the average of all the translated
counts has variance at most
\[
          \sigma_{\rm one}^2+n^2(b-a)^2+n^2 2^{-112}.
\]
This gives deviation below 47.127025. The mean
and one-edge second moment bounds still apply
conditionally on the short draws. Smooth choices
now have ceiling .457760 with 900,000 cuts.

For arbitrary prime factors, counting at most
\(\lfloor(r+100)/25\rfloor\) of them gives only
the weaker exponential penalty in (3). Improve it by
choosing the smallest inert primes with the allowed
log mass. Write \(U=2^{28}\). By the [explicit
progression estimate](quadratic_line_radius_strip_grh.md)
on the two inert classes modulo 8, the prime count
error is at most \(.22\sqrt y\log y\) for \(y\ge Y\).
Partial summation gives
\[
\sum_{\substack{Y<p\le U\\p\ {\rm inert}}}\log p
 \ge (U-Y)/2-.22\{\sqrt U\log^2U+\sqrt Y\log^2Y
                              +2\sqrt U\log U\}.
\]
This exceeds 115,560,207, while
\((r+100)\log2<115129324\).
Hence the entire initial set has enough capacity.
Indeed every prime above \(U\) consumes more log
mass and gives less reciprocal weight than every
missing prime in that set. Their total count is
at most the missing count. The [reciprocal bound](prime_norm_window_wheel_suffix.md)
therefore bounds \(\sum1/(p-1)\) on the chosen
divisors by \(\frac12\log(28/25)+.0022\), including
the \(1/Y\) correction. The penalty is below 1.124939,
giving ceiling **.470845 at 800,000 cuts**. This
argument permits arbitrary dependence on the slope,
the denominator and all the panel offsets. The
choice of a common envelope using the long intercept
is outside the translation comparison.

### Explicit traffic strictly between empty neighbors

Take \(M=T2^k\) and \(D=2^h\) with \(h=54,55,56\).
To count distinct sites, first bound inter-panel
level coincidences for (2) across all translations.
Write \(q a_j=R h_j+c_j,\ qw=2R h_*+g_0\) with
\(0<c_j<2q,\ 0<g_0<5q\). Equality of translated
levels implies
\[
       c_j-c_k+g_0(i-i')=0\bmod\gcd(R,M).
\]
The magnitude is below \(2^{86}\) and the modulus
at least \(T\), so this is integer equality. Reducing
modulo \(q\) fixes \(h_j\) given \(h_k,h_*,i-i'\).
The maximum atom is \(2/(q+1)<2^{-62}\). Charge
\(\binom{20}2(2l-1)2^{-62}+2^{-59}<2.213\cdot10^{-11}\)
including draw failure. Within one panel the translated
intervals are disjoint on the good slope event.
Distinct levels entail distinct integer pairs.

Let \(L\) be the translated occupied count touching
at least one occupied endpoint, divided by \(D\).
The left endpoint comparison uses (3) with \(k=2\)
rough factors. The right comparison uses the slope
at gap one with the two different flags \(f,O\).
Their norm product after padding is at most
\(Vp\sqrt{zb}\). Therefore
\[
       \mathbb E L \le n\{U_2+p(b^2+\delta_1\sqrt{zb})\}
                      <3.796118 .
\]
Let \(U'\) be the number of translated levels with
odd site count divided by \(D\). Every such level
is prime or an odd composite. Applying the [prime
and false-mark bounds](prime_norm_window_wheel_twobands.md)
separately to each translated interval gives
\(\mathbb E U'\le n(p_++2^{-23}p_1)<.719894\),
where \(p_1=13404080092/10^{17}\) and
\(p_+=(1+10^{-6})p_1\). These bounds use all
translations before the slope exception is charged.

The number of pairs on the remaining empty edges
is at least \(D(2S-2L-U')\) since each occupied
level supplies two sites unless its count is odd.
To count levels alone use \(D(S-L)\). For a multiplier
\(j=1,2\), the corresponding count exceeds a bit
budget \(C\) except with probability at most
\[
  \frac{j(\sigma/2+\mathbb E L)+(j-1)\mathbb E U'}
       {j\mu-C/D}
\]
plus the draw, coincidence and slope debits, when
the denominator is positive. This is Markov applied
to the nonnegative loss, using
\(\mathbb E(\mu-S)_+\le\sigma/2\) by centering at
the actual mean. The full Julian-year budget at
320 decimal GB/s is \(C=80787456000000000000\).

| \(k\) above \(r\) | \(h\) | Probability lower, levels | Probability lower, pairs |
|---:|---:|---:|---:|
| 10 | 54 | 0 | 0 |
| 10 | 55 | 0 | .995267 |
| 10 | 56 | .995595 | .996867 |
| 68 | 55 | 0 | .993314 |
| 69 | 55 | 0 | .987455 |
| 70 | 55 | 0 | .964017 |
| 71 | 55 | 0 | .870267 |

Zero denotes a failed lower bound. At \(k=71\) the
slope debit prevents the .95 conclusion. The list
obstruction also applies to building the base-conic
list for the extremal calculation above, regardless
of which finer multiplier will be used afterwards.

### Calendar and reproduction

Keep the wheel through \(2^{25}\), no additional
strikes and over \(2^{166096620}\) possible prime
lifts per slot under GRH. The [inventory](prime_norm_window_wheel_precision.md)
has conditional .50004431 net floor given timely
correct answers. It charges 75 reserve days, 9,400
setup seconds, .0010003 seconds per original slot,
one CPU second and 4,981,829.14 projected T4 seconds
for the deterministic proof and independent replay.
The remaining 20,077,978.73 seconds allow 4,423.44
seconds per inventory call. A million cuts leave at
most 20.08 seconds each, or 10.04 seconds per child
test if both are evaluated at every binary split,
before paying for the local probes and all other
work. The supplied-pair construction already exceeds
the list bound. A possible next test is an aggregate
that refines the rank compatibility modulus only at
the contested edges, charging each refinement and
avoiding expansion of the initial conic. No net
time saving is established.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_clipped.py
~~~

The [replay](prime_norm_window_wheel_clipped.py)
matched 491 signed pairs, 6,720 interval decisions
and 15,360 exhaustive partitions. There were 74
inconclusive empty intervals. Omitting one extremum
missed four. Contaminated adjacent edges forced
55 cuts, and two more were necessary for nonlocal
obstructions. The arithmetic checks covered 21
Selberg means, 1,950 centered support tests, 51,200
offset cases and 719 log-capacity replacements.
Ignoring shared prime factors failed eight times.
The first comparison of the two single-translation
variances stopped at a rounding discrepancy, verified
below \(10^{-48}\) on replay. Three low-priority M4
runs used .62 CPU and .67 summed wall seconds, peak
RSS 22,478,848 bytes. No production labels, training,
GPU or cloud. The small tests use independent integer
and divisor enumeration. The physical bounds await
independent review.
