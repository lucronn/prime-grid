# Irregular schedules for the shared Lucas test

The [31-bit mirrored sieve](grid_proth_mix31.md) leaves 20,581,832
positive and 10,521,988 negative labels. For these **31,103,820** labels,
writing explicit degree-zero rational states at gaps of at most nine updates costs
at least **1.3355 device-years** at 320 GB/s if every label is followed
through stage \(M-3\). This applies to independently scheduled fixed
batches and to nested splits or nested merges. The estimate falls with
the number of labels followed. It covers the cost of writing states alone.

[Calculation and scaled experiment](grid_proth_mixspace.py)

## Which states count

Take \(M=332192807,\ B=2^M,\ n=dB+\sigma,\ \sigma=\pm1\), and put
\(T=M-3,\ F(X)=X^2-2,\ Z_t=F^{\circ t}(-2/3)\).
The labels exceed B and are pairwise coprime by the
[sum and difference argument](grid_proth_mixskip.md). The
[mixed Lucas test](grid_proth_mix.md) has one more doubling and a
final trace after T. At a prime label the root giving the trace has
order divisible by eight through T. This rules out the traces
\(E=\{0,\pm1,\pm2\}\), whose roots have orders dividing 1, 2, 3, 4 or 6.

Each of N labels follows a sequence of stored states at increasing
integer times from zero through some \(T_i\le T\). Grouping can change
at every write. At a vertex v store a rational expression
\(A_v(w)/Q_v(w)\) of degree at most \(d_v\) in numerator and denominator,
with integer coefficients and \(w=\sigma d\). It represents the current
trace modulo each assigned n, with denominator invertible modulo n.
Charge only \(b_v\) bits, the largest coefficient magnitude in bits,
once per vertex. All other coefficients, arithmetic and reads are free.
Let \(C=\sum b_v,\ \mathcal D=\sum d_v\), and let V count vertices.

Since \(w=-1/B\bmod n\), evaluate at \(-1/B\) over the rationals to get
\(X_v\). Clearing \(B^{d_v}\) preserves denominator invertibility.
Summing a geometric series bounds both integer lengths by
\(b_v+Md_v+1\). Put \(H_v=b_v+Md_v+2\). An exact lift in E proves
every member composite. Truncate each path at its first such vertex
or earlier exit. Thus each starting point of a link is outside E.
The full-length tables assume every path reaches T under this convention.

## A bound for arbitrary gaps and regrouping

Combine identical consecutive links \(e=(u,v)\) across labels. Write
\(m_e\) for their multiplicity and \(g_e=t_v-t_u\) for the gap.
Cross-multiplying \(F^{\circ g_e}(X_u)-X_v\) gives an integer divisible
by the product of the \(m_e\) labels, which exceeds \(2^{M m_e}\).
A rational length h grows to at most \(2h+1\) in one update.
The integer has magnitude below \(2^{2^{g_e}H_u+H_v}\).
Call a link charged when
\[
 2^{g_e}H_u+H_v\ge M m_e .
\]
Every other link is exact over the rationals and has \(H_v<Mm_e\).

Let \(R\ge\max m_e\), taking \(R=N\) by default, and set
\(s=\lfloor\log_2(MR)\rfloor\). A run of uncharged links spans at most
s updates. A reduced denominator above one squares without cancellation.
Starting at an integer outside E instead yields absolute value at least
\(2^{2^r}+1\) after r updates by induction. Either way the last length
is at least \(2^r\) and below \(MR\). Each path with c charged links
has at most \(c+1\) such runs. Consequently
\[
 \sum_i (T_i-s)_+ \le
 \sum_{e\ {\rm charged}} (s+g_e)m_e .
\]

Keep any links of gap at most L with at most k distinct kept incoming
and k distinct kept outgoing links per vertex. For all omitted links
let \(P=\sum_{\rm omitted}(s+g_e)m_e\). Summing the charged inequalities
on the kept links yields
\[
 C\ge
 \frac{M\left[\sum_i(T_i-s)_+-P\right]}{(s+L)k(2^L+1)}
 -M\mathcal D-2V .
\]
The calculation uses \(V\le N(T+1)\). This extends the
[height argument](grid_record_height.md) and
[regular checkpoint bound](grid_proth_mixskip.md) to variable degree
budgets, unequal group sizes, early exits and asynchronous schedules.

Fixed groups have \(k=1,\ P=0\) for gaps at most L. In a forest of
splits retain the largest child at each fork. Every omitted child has
at most half its parent's labels, so each path loses at most
\(\lfloor\log_2 N\rfloor\) links. This gives \(k=1\) and
\(P\le(s+L)N\lfloor\log_2N\rfloor\). Reversing fully nested merges
gives the same count. Arbitrary crossings use the general formula.

## Population dependence

A 365.25-day year at 320 GB/s provides \(8.0787456\times10^{19}\) bits.
The table shows calculated lower bounds rounded to six decimals for
degree zero and full paths. The fan column is the largest k still
excluding one year with all links kept. The last column is the largest
integer cap on \(\mathcal D/T\) still excluding a year under the nested
bound. This degree budget is summed across all groups.

| Labels | L | Fixed years | Nested years | Fan | Degree per update |
|---:|---:|---:|---:|---:|---:|
| 31,103,820 | 1 | 262.261617 | 262.260594 | 262 | 191,265 |
| 31,103,820 | 2 | 154.495829 | 154.495216 | 154 | 112,372 |
| 31,103,820 | 4 | 43.845382 | 43.845202 | 43 | 31,366 |
| 31,103,820 | 6 | 11.078342 | 11.078295 | 11 | 7,378 |
| 31,103,820 | 7 | 5.488946 | 5.488922 | 5 | 3,286 |
| 31,103,820 | 8 | 2.709856 | 2.709844 | 2 | 1,251 |
| 31,103,820 | 9 | 1.335543 | 1.335537 | 1 | 245 |
| 31,103,820 | 10 | 0.657683 | 0.657680 | 0 | — |
| 31,453,777 | 9 | 1.350570 | 1.350564 | 1 | 256 |
| 4,309,361 | 6 | 1.617106 | 1.617100 | 1 | 451 |
| 4,309,361 | 7 | 0.800508 | 0.800505 | 0 | — |

The earlier mixed population was 31,453,777. The smaller 4,309,361
comes from an [older Riesel planning sample](paired_band.json).
Its use here illustrates scaling only. The probability of a prime
in a mixed sample requires separate calibration.

At the updated population and L of ten, fixed groups of at most 12
labels give \(s=31\) and 1.010724 years. At 13 the bound drops to
0.986653 years. At L of nine, fixed rational groups need early exits
saving at least 25.119% of label updates to fit one year. With full
paths and changing partitions, reducing the fan to one would have
to cost at least 1,345,878 omitted link incidences per label on average
for this bound to allow a year. At the smaller sample and L of six,
the corresponding figures are 38.160% and 2,263,673.

A bound below a year leaves feasibility open. These estimates assume
external writes of explicit coefficients. Implicit updates, on-chip
reuse and direct computation of a final indicator require other models.

## Exact small schedules

For each \(M=17,23,31,43,61,83\) take the first three labels per sign
in the scaled progressions passing trial division through 97 and
coprimality with earlier labels. For each time and each of 63 nonempty
subsets the [rational reconstruction](grid_parallel_regroup.py)
minimizes the larger bit length of numerator and unit denominator.
Subset dynamic programming minimizes cost over partitions. We also
optimize the phase of every regular schedule and require both endpoints.

For asynchronous writes the state is six ages in \(0,\ldots,L-1\).
At each step every age advances or resets to zero. The zero subset
pays its optimal partition cost. All ages are zero at both endpoints.
Exhaustive enumeration for three labels and six updates agrees with
the dynamic program. Starting at stage nine measures the suffix after
the early shared low-height states.

| L | Start | Fixed regular | Fixed independent times | Regroup regular | Regroup common irregular times | Fully asynchronous |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0 | 20,906 | 20,906 | 20,388 | 20,388 | 20,388 |
| 3 | 0 | 14,135 | 14,135 | 13,771 | 13,771 | 13,771 |
| 2 | 9 | 19,860 | 19,822 | 19,598 | 19,590 | 19,573 |
| 3 | 9 | 13,699 | 13,643 | 13,497 | 13,490 | 13,470 |

Across all six samples, regrouping from the seed saved 2.48% and
2.58% of the charged bits. Asynchronous timing added zero there.
On the suffix it saved another 0.087% and 0.148% over common irregular
times. These are storage counts. All 36 mixed decisions agreed with
FLINT and separate Proth or Riesel tests. A direct trace ladder checked
the retained residues. The 24 asynchronous schedules had 1,881 links,
28 rational equalities and maximum fan five. Every link passed the bound.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_mixspace.py
~~~
