# Four polynomial choices for skipped Proth powers

The [fixed-base exception](grid_parallel_pelldiskmiddensefixedpower.md)
has a stronger test at degree four. **One** of four small polynomials
must account for the required exceptional share. Its remaining modulus
gives a reusable relation and retains every prime label. In 26 of 105
reduced cases this test strictly reduced the previous exceptional share.

[Replay](grid_parallel_pelldiskmiddensemultibase.py) ·
[Dense grid](grid_parallel_pelldiskmiddense.md)

## A static choice for all later powers

Keep the [fixed-base notation](grid_parallel_pelldiskmiddensefixedpower.md#setting)
with \(q=332192812,\ s=83066437,\ T=q-s-1\) and
\(\log_2 L>B=3041609903378572\). For any fixed base \(b=3u^2\)
with \(\gcd(u,L)=1\), put \(y_t=b^{2^t}\bmod L,\ z=y_{s-1}\).
With \(\Phi_m\) the cyclotomic polynomials, use
\[
 \mathcal P=\{\Phi_1^4,\ \Phi_1^2\Phi_3,\ \Phi_3^2,\ \Phi_5\},\quad
 H_P=\gcd(L,P(z)),\quad M_P=L/H_P,\quad R=\min_P\log_2 M_P .
\]

For every prefix time \(0\le t<T\), the cyclotomic part of any
degree-four polynomial evaluated at \(y_t\) shares with L a divisor
of some \(H_P\). Indeed \(p^a\mid L,\ p^a\mid\Phi_n(y_t)\) forces
order exactly n modulo p and modulo \(p^a\), since \(p>n\) and
\(n\le12\) at degree four. A prime label has two-part \(2^{q-t}\)
in its order and cannot contribute. At a proper prime divisor
\(v_2(p-1)<s\) by [exclusion](suffix.md#divisor-exclusion). Hence
z has order the odd part m of n modulo \(p^a\), whether t precedes
or follows \(s-1\), and \(p^a\mid\Phi_m(z)\). Replacing each index
by its odd part does not increase the degree. The four displayed
products exhaust the maximal choices under that degree budget.

For \(s-1\le t\le q-1\), the gcd of \(P(y_t)\) with L is exactly
\(H_P\), since squaring preserves the odd order at every proper prime
power and prime labels still have even order. Therefore
\[
                 F(X)=M_P P(X)
\]
is one relation at **every** such state. Its largest coefficient
has at most \(\operatorname{bits}(M_P)+3\) bits. All prime labels
divide \(M_P\). The minimum residual size is computable using one z
and four gcds. Obtaining z by direct powering still takes 83,066,436
squarings on the full modulus. No cheap evaluation at prize size
has been established.

## Variable spacing

For a window of recorded times \(t_0<\cdots<t_k\) with
\(t_k-t_0\ge57\), let \(g_i=t_{i+1}-t_i\) and set
\[
 c=5+4\cdot 2^{\max_i g_i},\qquad
 e=\sum_i (16+20(2^{g_i}+1)).
\]
If \(h_i\) is the largest coefficient width of each supplied relation,
then
\[
                 \sum_i h_i\ \ge\ (\min(R,B)-e)/c .
\]

Use the [layer assignment](grid_parallel_pelldiskmiddensejointtest.md#transport-between-relations)
after setting aside the cyclotomic part of the **first** row only,
covered by some \(H_P\). In later rows include every irreducible
factor except X. A zero edge for
\(\operatorname{Res}(f(X),g(X^{2^{g_i}}))\) raises a root of f
to the indicated power. A path starting outside the roots of unity
cannot enter them by zero edges. Its logarithmic height starts above
\(1/256\) and grows by at least \(2^{57}\) on an all-zero path.
A last width of at least \(2^{49}-5\) already proves the bound.
Otherwise each residual layer is paid by a content or a nonzero edge.
The product of these integers is divisible by \(M_P\). By Mahler
measure the nonzero edges on jump i cost at most
\[
 16+4\cdot2^{g_i}(h_i+5)+4(h_{i+1}+5)
\]
bits in logarithm. Adding contents gives the inequality.

For stride g starting at zero let
\(n=1+\lfloor(T-1)/g\rfloor,\ k=\lceil57/g\rceil\).
Among \(\lfloor n/(k+1)\rfloor\) disjoint windows, one has total
width at most the integer part of one year's write budget divided
by five slots and the number of windows. Applying the bound gives
the following necessary shares of \(\log_2 L\) in a single \(H_P\).
Whenever the cap is below B, the truncation at B drops out.

| Stride | Complete windows | Required share |
|---:|---:|---:|
| 1 | 4,295,282 | >98.3933% |
| 2 | 4,152,106 | >97.3151% |
| 4 | 3,892,599 | >90.5901% |
| 5 | 3,832,713 | >81.5787% |
| 6 | 3,774,642 | >63.2939% |
| 7 | 3,558,948 | >22.8844% |
| 8 | 3,460,088 | 0% |

For an irregular schedule the replay maximizes the sum of these
bounds on disjoint windows. At each endpoint compare skipping it
with adding a window starting at the latest eligible time to the
optimal earlier total. Any earlier start can only raise c and e
and reduce the available earlier total. For example, record offsets
0 through 57 and 100 through 158 by twos in the second group, every
2,048 states. Even with a 1,890-step gap between groups of windows,
if \(R\ge B/2\) the five-slot lower bound exceeds 1.426 years.

## Several bases

For separately charged streams at the same stride on the same L,
use the same cheapest window for all bases, minimizing the sum
of widths. Pick one first-row template per base. The common share
has modulus \(H=\gcd_b H_{P_b}\). The product of the residual
moduli is divisible by \(L/H\). The window cap on
\(\log_2(L/H)\) is therefore the single-stream cap plus one e
per additional stream, whenever this cap is below B. A very wide
last coefficient in any stream already violates that budget.
To escape the bound, the bases need a common exceptional share.

The replay used bases 3, 12 and 75 on the first 16 labels avoiding
primes through 127 at each \(q=24,28,\ldots,160\), with the reduced
size-based exclusion. All 2,520 template checks passed. In 26 of
35 grids some triple had a common divisor above one, so these bases
do permit shared exceptions. The replay checked 18 irregular windows
with cyclotomic factors in later rows. Eleven had a strictly reduced
initial modulus. Every product of nonzero edges covered the required
residual modulus. These reduced checks give no estimate of the
exceptional share for the full grid.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensemultibase.py
~~~
