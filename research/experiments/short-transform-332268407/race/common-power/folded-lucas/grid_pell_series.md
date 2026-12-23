# How quickly the shared binomial series fills up

I tried storing an entire row of [Pell candidates](grid_pell_six.md) as
mixed binomial coefficients. The initial row is constant, so it needs one
coefficient. On the full rectangular grid, starting from \(5^{11}\) forces
**every nonconstant coefficient** to become nonzero by square 24 for any
ordinary mixed-radix layout with at least two nontrivial axes. This is a
statement at that particular checkpoint. The proof below also covers the
ordinary starting value 5 and irregular sets of sieve survivors with weaker
bounds.

I used the least nonnegative residue at each position. Other choices of
representative, a different basis, nonpolynomial compression or an algorithm
that skips the checkpoints fall outside the bounds. The calculation supplies
no prize-scale primality result or general runtime lower bound.

## Replay on smaller inputs

The [replay](grid_pell_series.py) stores nonzero coefficients, evaluates the
tensor binomial series to square and reduce each value, then transforms back.
The two branches of the final test share the squaring prefix. At \(s=112\),
\(u_i=1+10i\), the same 16 candidates were tested in three layouts, a
single row, \(4\times4\), and four binary axes. Every run agreed with
direct modular exponentiation and FLINT on all 16 outcomes including one
prime.

| Initial value | First square with all 16 live | Live coefficient slots across 672 squares, each layout |
|---|---:|---:|
| \(5^{11}\) | 5 | 10,692 / 10,752 |
| \(5\) | 9 | 10,632 / 10,752 |

In each run every slot stayed occupied from the first full row onward.
On 32 small labels the replay checks mixed differences in four layouts.
It also checks all 1,013 subsets of at least two elements among the first
ten labels for each checkpoint's cleared quotient differences. The full
grid calculation below uses interval arithmetic on bounds and a fresh sieve
with the archived SHA-256. It does not materialize a full-size power.

## Bounding the quotient

Take \(s=55,365,436\), \(u_i=1,000,000,001+10i\), and
\(0\le i<2^{25}\). Write
\[
 F=2^{2s+2},\quad z_i=11F u_i^2,\quad
 T_i=z_i^3/4=21296\cdot 2^{6s}u_i^6,\qquad N_i=1-z_i+T_i.
\]
At square \(j\) from seed \(5^a\), define
\[
 A=5^{a2^j},\qquad q_i=\lfloor A/N_i\rfloor,\qquad R_i=A-q_iN_i.
\]
The two choices of seed both compute the same final test because 11
divides the multipliers 10648 and 22 in the two exponent branches.
Let \(f(i)=A/T_i=C/(i+100000000.1)^6\) for a constant \(C>0\).
The replay certifies the endpoint log bounds \(2^L<f(i)<2^H\) by Arb.
Since \(0<(z_i-1)/T_i<2^{-4s}\), we have
\[
 |q_i-f(i)|<1+2^{H-4s+1}\le 2^E.
\]

| \(a\) | \(j\) | \(L\) | \(H\) | \(E\) | \(\log_2 M\) | \(K_{\max}\) | \(d\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
|11|24|96,317,568|96,317,572|1|110,730,874|\(2^{24}\)|0|
|1|28|291,095,014|291,095,018|70,000,000|332,192,620|\(2^{25}\)|4|

The modular identity linking the quotients to the live state is
\[
 q_i\equiv (A-R_i)P(i)\pmod M,\qquad
 (M,P(i))=(F,1)\quad\text{or}\quad(F^3/4,1+z_i+z_i^2),
\]
respectively. In either case \(N_iP(i)\equiv1\bmod M\) and \(P\)
has degree \(d\).

## Rectangular grid

For positive integer strides \(h_1,\ldots,h_K\) and
\(0\le i\le i+\sum h_j<2^{25}\), write
\(\Delta=\prod_j\Delta_{h_j}\), with
\(\Delta_h f(i)=f(i+h)-f(i)\). For \(1\le K\le K_{\max}\),
\[
  2^L K! / 2^{27K} < |\Delta f(i)| < 2^H .
\]
For the lower bound, integrate the constant-sign \(K\)th derivative over
the step box. The volume is at least one, \(i+100000000.1\) stays below
\(2^{27}\) throughout the box, and the derivative multiplier
\((K+5)!/5!\) is at least \(K!\). For the upper bound use
\(x^{-6}=\int_0^\infty t^5e^{-xt}\,dt/5!\). Each difference inserts
a factor of magnitude \(1-e^{-h_jt}<1\).

The error in taking the same differences of \(q\) is below \(2^{K+E}\).
The lower bound decreases through \(K_{\max}=2^k\), where
\(K!>(K/e)^K>2^{(k-1.5)K}\). Both rows satisfy
\[
 L+(k-28.5)K_{\max}>K_{\max}+E,\qquad
 2^H+2^{K_{\max}+E}<M.
\]
Thus \(0<|\Delta q_i|<M\) for all these differences.

On a mixed-radix grid, the coefficient of
\(\prod_j\binom{x_j}{\alpha_j}\) is just this difference at the origin
with each digit stride repeated \(\alpha_j\) times. For a full grid
of axis sizes \(r_j\ge2\) with \(\prod r_j=2^{25}\) and at least two
axes, \(\sum(r_j-1)\le 2^{24}\). Merging axes increases the sum,
and the maximum for two axes occurs at \(2\times 2^{24}\).

* From \(5^{11}\), every nonconstant coefficient of \(R\) on such a grid
  is nonzero modulo \(F\). On a single long row this argument covers
  orders 1 through \(2^{24}\).
* From 5, every coefficient of \(q\) of total order \(|\alpha|>4\)
  requires at least one nonzero coefficient of \(R\) modulo \(M\) at
  some \(\beta\le\alpha\) with \(|\beta|\ge|\alpha|-4\).
  Terms outside the box vanish on its samples. Lower degree terms times
  \(P\) have degree too small to contribute. On one long row, taking
  orders \(5,10,15,\ldots\) forces at least **6,710,886** distinct
  nonzero coefficients.

## Irregular survivors

Partition the original addresses into consecutive windows of \(D+1\)
positions, truncating the last. For any \(k+1\) distinct addresses
\(i_0<\cdots<i_k\) inside one window with \(k\ge1\), take
\[
 w_j=\frac{D!}{\prod_{\ell\ne j}(i_j-i_\ell)}.
\]
These are integers. The absolute denominator divides
\((i_j-i_0)!(i_k-i_j)!\), which divides \(D!\). It is also at least
\(j!(k-j)!\), so \(\sum|w_j|\le D!2^k/k!\le2D!\).

The divided-difference mean value theorem gives
\[
 \left|\sum w_j f(i_j)\right|=D!\,\frac{|f^{(k)}(\xi)|}{k!}
 >2^{L-27k}.
\]
For \(B=\lceil\int_1^{D+1}\log_2 x\,dx\rceil\) one has \(D!\le2^B\).
The replay checks \(L-27(D+1)>B+E\), so the lower bound exceeds the
rounding error \(2^{B+E+1}\). It checks \(H+B+2\le\log_2 M\), giving
\(\left|\sum w_j q_{i_j}\right|<M\) since \(q_i<2^{H+1}\).
The cleared sum of the quotients is therefore nonzero modulo \(M\).

Any rational polynomial matching \(R\) at these nodes, even just by
integer values congruent modulo \(M\), needs degree at least \(k-d\).
Otherwise subtracting it from \(A\) and multiplying by \(P\) gives
degree below \(k\), whose cleared difference is zero. Thus a dense
polynomial in the **original address** on \(m\) survivors needs at least
\(m-d\) slots. Reindexing irregular survivors by rank changes the nodes.

| Seed | Window width | \(B\) | Windows | Most survivors in a window | Minimum slots in that window | Minimum slots across windows |
|---|---:|---:|---:|---:|---:|---:|
| \(5^{11}\) | 786,432 | 14,267,662 | 43 | 215,963 | 215,963 | 9,191,709 |
| 5 | 2,000,000 | 38,977,749 | 17 | 548,527 | 548,523 | 9,191,641 |

These counts bound the sum of dense coefficient lengths for the indicated
partitions. Processing one window at a time changes peak storage.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_series.py
~~~
