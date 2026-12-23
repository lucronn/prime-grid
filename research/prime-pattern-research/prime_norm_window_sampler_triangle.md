# One sign per split with a triangular threshold

Under the [harmonic panel assumptions](prime_norm_window_sampler_bulk.md),
three independent draws would give a conditional probability above .51150
with **129 sign queries**. A query asks for the sign of a real linear
combination of two disjoint signed sums. The average budget is 57,589
seconds per query including the outstanding work. The calculation assumes
that these signs can be acquired with the stated tolerance. The cost of
acquiring them on physical inputs remains open.

## Choosing a block

Use \(m\) disjoint blocks of \(2^p\) slots and the independent real
quadratic masks from the [block construction](prime_norm_window_sampler_bulk.md).
Here \(m\) counts blocks. Write \(a_i\) for the rounded normalized
scores, \(Z_v\) for a node's signed sum, \(B_v=Z_v^2\),
\(Q=\sum_g B_g\) over roots and \(T=\sum_i a_i^2\).

Give the roots independent clocks \(E_g=-\log U_g\) with \(U_g\)
uniform on \((0,1)\). Keep the largest \(|Z_g|/\sqrt{E_g}\)
in a sequential tournament. The probability for a nonzero root
is \(B_g/Q\) since \(E_g/B_g\) is exponential of rate \(B_g\).
If all roots vanish we assign zero credit.

For a pair of roots with sums \(X,Y\), scale their inverse square
root clocks to \(\alpha,\beta\) with \(\max(\alpha,\beta)=1\).
Ask for the signs of \(\alpha X+\beta Y\) and \(\alpha X-\beta Y\).
Equal signs select the first root. Opposite signs select the second.
The first answer gives the sign of the winner whenever the comparison
is strict. The tournament needs \(2(m-1)\) answers.

## Descending with one new sign

Suppose the sign of \(S=X+Y\ne0\) is known. Here \(X,Y\) are the
two child sums with the original signs. Draw \(U\) as the mean of
two fresh independent uniform numbers. Ask for the sign of
\[
                     X-US=(1-U)X-UY .
\]
If the answer agrees with the parent sign, take \(X\). Otherwise
take \(Y\). In either case the chosen child inherits the parent sign
on a strict comparison. Carry that sign throughout the descent.

The triangular distribution function \(F(t)\) is zero for \(t\le0\),
\(2t^2\) for \(0<t\le1/2\), \(1-2(1-t)^2\) for \(1/2<t<1\)
and one above. The chance of choosing \(X\) is \(F(X/S)\).
Opposite signs of the children force the larger magnitude. For like signs
the smaller has probability \(2\min(|X|,|Y|)^2/(|X|+|Y|)^2\).

Write \(x=|X|,\ y=|Y|\) and \(P_X\) for the exact branch probability.
Averaging over the independent relative sign gives
\[
 \mathbb E[S^2P_X]=x^2,\qquad
 \mathbb E[S^4P_X]=
 \begin{cases}
 x^2(x+y)^2 & x\le y,\\
 x^4+5x^2y^2-2xy^3 & x\ge y .
 \end{cases}
\]
Zero parents contribute zero. Both expressions for the fourth
moment lie between \(x^2(x^2+y^2)\) and \(x^2(x^2+5y^2)\).
Using one uniform threshold instead gives first moment \(3/2\)
at \(x=1,y=2\) where the required value is one.

## Price of an uncertain sign

Allow any answer for a linear combination of magnitude at most
\(\epsilon\), including ties. No independence of errors is required.
Fix a prime slot \(i\) of score one in block \(g\). Let \(h_v\)
be the ideal path probability to that leaf starting at \(v\)
and \(H=B_g h_g\).

* A sufficient event at the root is winning the clock race with
  \(|Z_g|\) reduced by \(\epsilon\) down to zero and every other
  magnitude increased by \(\epsilon\). Any direct comparison with
  this root then has margin above \((\alpha+\beta)\epsilon\).
  The event supplies both the root and its sign. The square root of
  its probability relative to the ideal root probability is at least
  \[
     \frac{(1-\epsilon/|Z_g|)_+}
          {1+\epsilon\sqrt{m-1}/\sqrt Q}
  \]
  by the Euclidean triangle inequality, bounding the decreased
  entry by its original magnitude in the denominator.
* At an ideal positive split toward \(X\), the event
  \(U<(x-\epsilon)_+/|S|\) suffices. For \(Y\) use \(1-U\).
  Since \(F(t)/t^2\) decreases on \(t>0\), the square root of the
  relative probability is at least \((1-\epsilon/x)_+\).

Let \(G\) be the product of these lower bounds for the root and
the \(p\) splits. The guaranteed probability is at least \(HG^2/Q\).
Ratios with zero denominators contribute zero under the tilt \(H\).
The relative-sign identity collapses every ancestor above a path node
\(v\) because the magnitude \(|Z_v|\) is invariant under the
ancestor's relative sign. Hence
\[
 \mathbb E_s H=1,\qquad
 \mathbb E_s[H/|Z_v|]=\mathbb E_s[|Z_v|h_v]\le1 .
\]
The inequality uses Cauchy, \(0\le h_v\le1\) and
\(\mathbb E_s[B_v h_v]=1\). Also \(\sqrt Q\ge |Z_g|\).
Summing the factor deficits gives
\(\mathbb E_s[HG]\ge k=1-(p+1+\sqrt{m-1})\epsilon>0\).
A second application of Cauchy gives
\[
       \mathbb E_s[HG^2/Q]\ge k^2/d(a),\qquad
       d(a)=\mathbb E_s[HQ].
\]

The independent mixed quadratic coefficients kill the sibling's
off-diagonal terms conditional on the target subtree, exactly as in
the block construction. The fourth moment bounds add between one
and five times each sibling energy to the second moment under the
tilt. Independent other roots add their energies once. Thus \(d(a)\ge T\).
With the earlier conditional bound \(V\mathbb E[a_j^2\mid i\ {\rm prime}]
\le w\) for \(j\ne i\), \(N=m2^p\), and \(.04<V<.041\),
\[
 V\mathbb E[d(a)\mid i\ {\rm prime}]
 \le D=.041+\big[N-1+4(2^p-1)\big]w .
\]
Use \(1/d\ge 2V/D-V^2d/D^2\). Above \(T=2D/.04\) this lower
bound is nonpositive, allowing any output. Otherwise each signed
sum has magnitude at most \(\sqrt{2^p\,2D/.04}<8192\) in the
plans below. Averaging over masks, rounding and panel starts,
then summing over prime positions, gives a per-draw floor of
\(N\cdot.041\,\rho(.041)\,k^2/D\) under Dirichlet GRH.
This argument counts repeated slots by position.

## Precision and calendar

Use a 128-bit midpoint for each root clock. Discard the coupling
event where an ideal clock uniform lies outside
\([2^{-40},1-2^{-40}]\), at cost at most \(m2^{-39}\) per draw.
On the remaining interval with midpoint displacement included,
the derivative magnitude of \(\log(-\log u)\) is below \(2^{42}\)
by \(-\log u\ge1-u\). Each normalized coefficient is a clipped
exponential of half a log-clock difference, with displacement
below \(2^{-80}\). Enclose it to choose a dyadic coefficient
with absolute error at most \(2^{-32}\). At each split use the
mean of two independent 64-bit midpoints rounded to the nearest
multiple of \(2^{-32}\). The total coefficient and coupling
error per linear sum is below \(2^{-17}\), leaving an oracle
tolerance of \(\epsilon-2^{-17}\).

The calendar retains the earlier setup, per-position charge,
primary proofs, independent replay and 75 reserve days. Input
includes the two line seeds, coefficient rounding seeds,
\(mp(p+1)/2\) mask bits and \(128(m+p)\) threshold bits per draw.
The net floors debit the clock endpoints and the earlier
\(.002002+2^{-60}\) execution allowance.

| Draws | Blocks | Depth | Level exponent | Total tolerance | Signs | Input bytes | Net floor | Seconds per sign left |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 12 | 21 | 109499900 | \(2^{-10}\) | 129 | 246,377,621 | .51150 | 57,589 |
| 4 | 16 | 20 | 109499900 | \(2^{-8}\) | 200 | 328,503,980 | .55849 | 15,361 |
| 4 | 128 | 19 | 57000000 | \(2^{-13}\) | 1,092 | 276,021,664 | .50243 | 2,629 |

## Checks

The [exact and miniature replay](prime_norm_window_sampler_triangle.py)
checked 289 pairs of child magnitudes, 1,632 noisy split inequalities,
348 leaf moment bounds, 1,060 inverse amplitude bounds and 41,344
ordered mask pairs for 16 target leaves. On 256 miniature panels
it checked 481 labels by trial and both proof ladders. Flipping all
61 ambiguous responses among 2,304 sign calls changed 35 paths.
All 218 paths satisfying the sufficient margins matched the independent
descent. One offline low-priority run took .52 CPU seconds, .56 wall
seconds and 72,105,984 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_triangle.py
~~~
