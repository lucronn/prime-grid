# How much can a local overlap score help?

On one fresh [affine grid](grid_order_new_theta36_rowjump.md#choosing-the-grid)
screened through \(2^{50}\), a fixed score using the whole sampled row,
the whole sampled column and a 9 × 9 patch has **less than a 9.086%
chance** of putting a prime among its first 731 distinct choices.
The [ranking experiment](grid_order_new_theta36_rowlearn.md) uses this
geometry. The extra physical rows in its patches are included here.

| Information per score | 731 choices, upper bound | Minimum choices needed for 50% |
|---|---:|---:|
| Row and column | 2.776% | 13,553 |
| Row, column and 9 × 9 physical patch | 9.086% | 4,302 |

The minimum counts are necessary conditions. The 731 choices come from
charging one full write per binary square at 320 GB/s over 365 days
and giving away the rest of the computation. These are bounds over
fresh draws. They give no success estimate for the paused Mersenne test.
[Interval arithmetic and reduced checks](grid_order_new_theta36_rowrank.py)

## Observation rule

Use the [first-strike model](grid_order_new_theta36_rowmask.md)
with \(B=8000000,\ Y=2^{50}\). Fix an eligible q, draw Z, V and
\(m=16384\) independent row indices as there, with \(w=9770\)
columns. The score of a surviving cell can depend on q, V, all row
indices, the address, the residue of Z modulo the primorial through B
and the first eliminating prime or survival flag at every allowed
position. A patch uses physical row indices \(t-4,\ldots,t+4\).
Out-of-bounds features take fixed values.

Choose the scoring function and any training data independently of
the hidden start. Give each address a fixed tie priority independent
of Z. Independent random priorities also work. For duplicate labels
keep the best occurrence using the common ordering. The equality key
is \(tV+i\). Stop on success. The proof requires each score to be
computable from its own region and the public information. Access to
raw labels, global adjustments based on other scores, or additional
arithmetic feedback can change the result. A fixed pseudorandom stream
indexed by the number of earlier survivors can also depend on remote
cells. The reduced experiment checks sensitivity to ties separately.

## Covering the top choices

Partition the original independent sample slots before sorting or
removing repeated row indices. Use \(a\) groups of \(r=m/a\) slots and
\(a\) contiguous column groups of width \(c=\lceil w/a\rceil\), padding
the last one for the estimates. For each of the \(a^2\) tiles reveal
the following rectangles for its scores.

* The r full rows.
* The c columns on the other \(m-r\) slots.
* With patches, eight rectangles of size \(r\times(c+8)\), shifted
  by the nonzero row offsets from −4 through 4.

For the cost bound count repeated observations with multiplicity.
Extend the same affine formula past the edges for this calculation.
Only valid central cells enter the ranking. The index list identifies
duplicates even when a copy belongs to another tile.

Any label among the first k global choices is among the first k
distinct labels of the tile containing its best occurrence. Otherwise
k distinct labels in that tile would also beat it globally. Thus the
sum of the tile probabilities bounds the global success probability.
This argument permits comparing scores across all tiles.

## Transcript cost on overlapping rectangles

Use the notation and [moment bound](grid_order_new_theta36_rowmask.md#cost-of-a-typical-transcript)
for the first-strike history. Set \(A=\sum_j m_jw_j\) for the reported
rectangles and replace the single-rectangle deviation by
\[
 \sigma(x)=\sum_j\sqrt{
 \frac{m_jw_j}{C_-(x)}\left(1+\frac{m_j-1}{T}\right)
 +18\left(\frac{m_j}{C_-(x)}\right)^2+2^{-650}} .
\]
A common shift of every row of a rectangle preserves the differences
of its indices. Its consecutive columns have the same difference
counts after translation. The triangle inequality gives this sum even
when rectangles share cells. Each hit still removes at least one
occurrence, and the number of forbidden residues is at most the
survivor count with multiplicity. The same calculation of \(F_*\)
and \(\sigma_F\) therefore applies.

Let \(u=(F-F_*)_+\). The proof by summing centered drops and positive
parts gives \(E u^2\le\sigma_F^2\) in both of these experiments.

* Draw Z in its actual finite interval.
* Draw independent uniform residues for Z at each screen prime, retaining
  the original distribution of V and the sampled indices.

For the second experiment, each inclusion-exclusion intersection is
already exact in Z by the Chinese remainder theorem. Only the finite
V interval needs the previous rounding allowance. Both moment bounds
average over V and row indices.

## Choosing the level separately for each history

Take \(L=221243946,\ b=300000,\ R=3000000\) and
\(H=L-130-F_*-2b\). Discard the event \(u>H-R\), of actual
probability at most \(\sigma_F^2/(H-R)^2\). For a remaining history
choose the second Selberg level exponent
\[
 s=\left\lfloor (L-128-F_*-u-2b)/2\right\rfloor .
\]
Then \(2s\ge H-u\ge R\). Since \(F\le F_*+u\), the
[interval calculation](grid_order_new_theta36_rowmask.md#interval-endpoints)
still applies with margin b in place of 180,000. For a given history
and a single choice it gives joint probability at most \(\pi C/s\),
where \(\pi\) is the history probability under independent Z residues,
\[
 \eta=\exp\!\left(\frac{-b^2}{100(110622000+b/3)}\right),\qquad
 C=\frac{(1+2^{-80})(1+2^{-492})C_+(Y)}{(1-\eta)\log 2}.
\]
Sum over histories at fixed V and indices. For the retained histories,
\[
 \frac1s\le\frac2{H-u}
 =\frac2H\left(1+\frac uH+\frac{u^2}{H(H-u)}\right)
 \le\frac2H\left(1+\frac uH+\frac{u^2}{HR}\right).
\]
Average over V and indices. The ideal moments bound the sum weighted
by \(\pi\), with \(E u\le\sigma_F\). The actual tail is paid once
per tile. For k choices this gives
\[
 a^2\left[\frac{\sigma_F^2}{(H-R)^2}
 +\frac{2kC}{H}\left(1+\frac{\sigma_F}{H}+\frac{\sigma_F^2}{HR}\right)\right].
\]

| a | r | c | A | \(F_*\) rounded up | \(\sigma_F\) rounded up | Bound at 731 |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 4,096 | 2,443 | 70,037,504 | 142,609,264 | 539,243 | 2.775154% |
| 8 | 2,048 | 1,222 | 57,679,872 | 119,756,637 | 1,030,405 | 9.085649% |

The replay uses unrounded intervals. It checks the two consecutive
integers bracketing the 50% threshold in each case.

## Reduced check

On 32 grids with repeated rows, edge patches, short slopes and
deliberate ties, the replay hid every cell outside each tile's allowed
rectangles. All 2,889 local feature vectors matched the full calculation.
After grouping duplicate numerical labels, all 96 comparisons at
\(k=1,7,17\) preserved every global top choice in the union of the
local lists. The experiment checks information access and selection.
The probability bounds come from the argument above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowrank.py
~~~
