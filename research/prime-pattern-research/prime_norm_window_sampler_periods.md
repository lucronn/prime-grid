# Full-line traffic before the fifth-degree cancellation

## Cost model and result

Consider all the slots on one of the [long lines](prime_norm_window_sampler_log.md)
or [shorter-cutoff lines](prime_norm_window_sampler_smooth.md).
Grant each line a full year at 320 decimal GB/s, free arithmetic and
free processing of every other line. Count only emitted events on
periods which actually hit the line. The following upper bounds apply
to obtaining a prime when the selected line must finish its list.
Each column charges a separate implementation.

| Family | Draws | Slots per draw | Full period | Triple, 64 bits | Quadruple, 1 bit | Quintuple, 1 bit |
|---|---:|---:|---:|---:|---:|---:|
| Long | 4 | 2,621,440 | .040913 | .264257 | .353031 | .216301 |
| Long | 3 | 4,718,592 | .010098 | .100286 | .116708 | .089818 |
| Long | 2 | 26,214,400 | .000792 | .010949 | .011234 | .010737 |
| Shorter | 4 | 24,117,248 | .006440 | .060303 | .070154 | .054029 |
| Shorter | 3 | 59,768,832 | .000853 | .016867 | .017869 | .016149 |
| Shorter | 2 | 65,011,712 | .000504 | .010295 | .010853 | .009891 |

The period column charges a single full binary period across all
sites after merging identical progressions, before combining the
two partial sums below. The tuple columns permit free permutation
grouping, then charge for each unordered tuple before grouping by
product. A triple list is one possible expansion of the intermediate
\(A^3\). Direct lists of the degree-four and degree-five terms have
their own costs. In particular, the three-product circuit can avoid
those last two lists. All bounds concern specified materializations.
Early stopping within a line, compressed periods, aggregation by
clipped position and direct group sums require separate arguments.

## Counted events

Let \(K=2^{219000000}\), \(N\le2^{26}\), \(W=2^{26}\),
\(Z=2^M\). Use \(M=109499888\) for the long schedule and
\(M=30613112\) as a common lower cutoff for the other three.
Count only squarefree indices \(1<d\le Z\) with all primes above \(W\).
On any line \(n_j=o+m(x+jy)\) containing a prime at \(i\), each
counted hit has \((d,my)=1\). A common prime of \(d\) and the step
would divide \(n_i\), which exceeds \(Z\). Its primitive period is
therefore \(d\). Since \(d>N\) it hits a single position. Sharing
one record for the same period across the whole line retains every
counted event on a successful line.

If \(d\) has \(k\) distinct primes, then \(A^j(d)=j!S(k,j)\) with
\(S(k,j)\) the Stirling number of the second kind. A partition of
the primes assigns their product to each nonempty part. For
\(3\le k\le15\) the low-degree terms equal
\[
       (60A-30A^2)(d)=60(2-2^{k-1})\equiv120\pmod{240}.
\]
The complementary \(A^3(20\delta-15A+12A^2)\) has the opposite
residue modulo 3600 by the [logarithm identity](prime_norm_window_sampler_log.md).
Both partial sums retain this period. Charge only \(M\log_Z d\)
bits once. For the tuple columns use exactly \(k=17\), charging
\(S(17,j)\) distinct unordered events per hit. The three counts are
21,457,825, 694,337,290 and 5,652,751,651. Each individual
permutation class contributes a nonzero residue. Aggregating all
classes at one product can further cancel terms. For instance
\(-360S(17,4)\) vanishes modulo 3600, while
\(1440S(17,5)\) survives.

## Unconditional line moments

Use weights \(\lambda_d=\log_Z d\) for the period class and
\(\lambda_d=1\) for the exact-order class. Let
\(L_j=\sum_{d\mid n_j}\lambda_d\) over the chosen indices and
\(\mu=\sum_d\lambda_d/d\). Work on the full uniform start and
slope space. The implication from a successful line to distinct
records holds pointwise. This avoids a prime-supply assumption.

For a single position the first moment differs from \(\mu\) by at
most \(Z/K\). The second moment is at most
\(S+Z^2/K\), where \(S\) bounds \(\sum_{d,e}1/[d,e]\).
For distinct positions \(j,h\), let \(D=[d,e]\). The map
\((x,y)\mapsto(x+jy,x+hy)\) is invertible modulo \(D\)
because the gap has magnitude below \(W\). Even for shared primes
there are \(D^2/(de)\) accepted pairs modulo \(D\), each with
probability at most \((1/D+1/K)^2\). Thus the joint incidence
is at most \(1/(de)+3/K\), and
\[
 \mathbb E[L_j L_h]\le\mu^2+3Z^2/K,\qquad
 \operatorname{Var}\sum_j L_j \le NS+2^{-60}.
\]
The last error follows from \(4Z^2/K<2^{-200}\),
\(\mu<2^{27}\) and \(N\le2^{26}\), including the centering error.

Reuse the eight-band lower bounds \(F_r\) from the
[full-record calculation](prime_norm_window_sampler_records.md)
before the final rounding. Its increment \(F_k-F_{k-1}\) bounds
the marked log weight at exactly \(k\) primes. The period mean
uses \(F_{15}-F_2\). For the exact-order count write \(X=\log_Z d\)
and use
\[
      [X\le1]=X[X\le1]+(1-X)_+ .
\]
The next increment \(F_{k+1}-F_k\) already bounds the reciprocal
sum of the second term over \(k\)-prime products from below.
Indeed its construction uses \((1-X-56/M)_+\) on those products,
then Jensen within bands and subtraction for collisions. Thus
the count mean uses \(F_{18}-F_{16}\). Round down and subtract
one unit in both cases to cover endpoints.

For period records keep the earlier second moment through order 15.
For the exact-order bound let \(s,t\) bound reciprocal prime masses
below and above \(\sqrt Z\) in the allowed range. Put
\(a_h=s^h/h!\) and \(a_{-1}=0\). With \(g\) common small primes,
each index needs exactly \(k-g\) private small primes, or one fewer
if it includes a large prime. A shared large prime adds one case.
Dropping disjointness gives
\[
 S=\sum_{g=0}^k a_g\big[(a_{k-g}+t a_{k-g-1})^2+t a_{k-g-1}^2\big].
\]
The rounded values give \(\mathbb E L_j\ge m\) and
\(b m^2>S+2^{-60}\).

| \(M\) | Period \(m,b\) | Count \(m,b\) |
|---:|---:|---:|
| 109,499,888 | 692671, 9557 | 173492, 140594 |
| 30,613,112 | 236504, 11241 | 34637, 319020 |

For \(u\) bits per unit of load set \(v=8\cdot320\cdot10^9
\cdot31536000/(m\cdot u)\).
All rows have \(v<N\). Cantelli bounds a successful completed
line by \(Nb/(Nb+(N-v)^2)\). Multiply by the number of draws
and round upward to six decimal places. This union bound permits
arbitrary scheduling among the presampled lines.

## Limit of the charge and replay

A single already merged 64-bit event carrying a site and residue
per hitting index has a much smaller traffic bound. The
[reciprocal sum](prime_norm_window_sampler_bulk.md) gives at most
\(.041(\ln z+251)+1\) expected hits per slot, including endpoints.
Across three long lines the expected transfer for one pass is below
1,102 seconds. Markov bounds the probability of exceeding 7,490,428
seconds on that traffic alone by .00015. This is a volume estimate
conditional on having the events available. The evaluation cost
remains open.

The [scalar replay](prime_norm_window_sampler_periods.py) checks 19
residue profiles, permutation counts by recurrence and inclusion-exclusion,
and both cutoffs with 180-bit Arb and exact rational moments. On one
low-priority offline M4 thread the exploratory calculation took
0.56 s real, 0.47 s CPU and 70,483,968 bytes peak RSS. An initial
order-16 calculation took 0.46 s real, 0.44 s CPU and 70,729,728
bytes. The final order-17 version with the complementary weight took
0.44 s real, 0.42 s CPU and 70,549,504 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_periods.py
~~~
