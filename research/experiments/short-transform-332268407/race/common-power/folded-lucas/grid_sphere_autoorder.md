# Automatic Euler passes and a shorter proof on the saved step

The [saved flat grid](grid_reciprocal_flat.md) excludes every value
\(\Phi_m(a)/u\) in its prize interval for **all integer bases 2 through
256**, all positive indices m and all positive cofactors \(u\le2^{256}\).
The first certified 512-bit factor of the step alone eliminates all
29,720 possible base-index pairs.

Letting the base vary with the candidate gives many automatic Euler
passes. In the first column alone, at least \(2^{581}\) such passes
survive trial division through 153,437,741 and have a known larger
divisor. The same square construction cuts the cost of an independent
primality proof. It needs **240 certified factors** and a single
residue for verification in at most **111,263,813 modular products**.
Producing the residue costs another 258,372,099 products per attempt.
The probability of a prime in the square family remains unknown.
[Arithmetic and replay](grid_sphere_autoorder.py)

## Exhausting the small bases

Fix the saved q, \(X=2^{332192810}\) and \(H=2^{332192854}\).
For \(a\ge2\), the cyclotomic identity gives
\[
   \Phi_m(a)=a^{\varphi(m)}
     \prod_{d\mid m}(1-a^{-d})^{\mu(m/d)},\qquad
   \tfrac14 a^{\varphi(m)}\le\Phi_m(a)\le4a^{\varphi(m)} .
\]
Each of the numerator and denominator products in the correction is
at least \(1/4\), since the first possible factor is at least \(1/2\)
and the sum of all later \(2^{-d}\) is \(1/2\).
Consequently \(X<\Phi_m(a)/u<H\) requires
\[
   \frac{332192810-2}{\log_2 a}
        \le\varphi(m)\le
   \frac{332192854+256+2}{\log_2 a}.
\]
For each even integer in this interval the replay inverts the totient.
If \(p^j\parallel m\), then \((p-1)p^{j-1}\) divides the current
target. Try each such prime power in increasing prime order, dividing
the target by its totient before recursing. At target one include
the empty suffix and allow the factor two if still available.
This covers every m once. The two indices with odd totient are too
small. The inverse procedure agreed with the full lists for totients
through 64, checking up to \(2\cdot64^2\) by
\(\varphi(m)\ge\sqrt{m/2}\).

The [certificate file](grid_radial_step.py) matches its saved digest.
Let f be its first final prime, whose chain the replay independently
verifies. Since \(f\mid q\), every \(n=1+qh=\Phi_m(a)/u\) would require
\(\Phi_m(a)=u\bmod f\). Evaluate the Möbius products by modular powers
of a, checking every denominator is invertible. **Every least
nonnegative residue exceeds \(2^{256}\)**. This includes 387 indices
at base two.

This also excludes prime hits dividing \(a^j-1\) or \(a^j+1\) with
cofactor at most \(2^{256}\) in the whole expression. A prime hit must
divide a cyclotomic factor and the cofactor there can only be smaller.
The [combined-order bounds](construction_variable.md) address a
different question about the size of a proof from larger expressions.

## An automatic pass with a moving base

Write \(W=P_{153437741}\). Use the saved bit lengths
110,852,886 for q, 221,339,945 for W and 332,192,830 for qW.
Set
\[
 k=55242900,\qquad a=2^kqt,\qquad n=1+a^2,\qquad
             W\le 2^{2k}qt^2<2W,\quad t=1\bmod6,\quad t>0 .
\]
This is the first column \(d=1\) with \(c=2^{2k}qt^2-W\).
It gives \(qW<n\le2qW\) and \(n=17\bmod24\). Every n satisfies
\[
      a^2=-1\bmod n,\qquad a^{(n-1)/2}=1\bmod n,
                \qquad (a/n)=1
\]
with the Jacobi symbol in the last equality. Indeed \(8\mid n-1\),
\((2/n)=1\) and \((qt/n)=(n/qt)=1\). Every signed integer power
of a gives the same Euler sign. These witnesses all have order at
most four.

To show the effect on actual trial survivors, take \(p_0=998244353\).
It is prime, above the wheel, coprime to \(2q\), and
\(i=3^{(p_0-1)/4}\) satisfies \(i^2=-1\bmod p_0\). Impose
\[
                 t=i(2^kq)^{-1}\bmod p_0 .
\]
Every resulting n has this known proper divisor. The lower endpoint
of the t interval exceeds \(2^{629}\) and the upper is below \(2^{631}\).
Its width exceeds \(2^{627}\) since the upper is \(\sqrt2\) times
the lower. Even after fixing t modulo \(6p_0<2^{33}\) there are more
than \(2^{593}\) consecutive progression indices.

For each prime \(5\le p\le153437741\) exclude the \(\nu_p\le2\) roots
of the quadratic in that progression. By the [wheel bound](grid_reciprocal_flat.md),
\[
   \lambda=\sum_p\nu_p/p\le2\log(33.575/3).
\]
Under independent uniform residues the surviving proportion is at
least \(\exp(-5\lambda/3)\), since \(\nu_p/p\le2/5\). Bonferroni
truncation after 19 intersections gives a lower bound within
\(\lambda^{20}/20!\) of that product. Each set of j primes contributes
at most \(2^j\) congruence classes. Rounding on the finite interval
therefore costs at most
\[
           20(2\cdot153437741)^{19}2^{-593}.
\]
The remaining fraction exceeds 0.00029926, hence \(2^{-12}\).
This gives the claimed \(2^{581}\) screened composite passes. The
same wheel bound holds without the extra restriction modulo \(p_0\).

The [fixed-base probability theorem](grid_sphere_liftorder.md) uses
a fixed base two and uniform shifts before acceptance. The moving
base depends on n. Here \(h=(n-1)/q\) is always divisible by q and
the imposed class makes divisibility by \(p_0\) certain. Under the
old shift rule its probability was at most \(1/p_0+1/W\).
Even before imposing the extra class there are fewer than \(2^{631}\)
possible t, versus more than \(2^{221339944}\) shifts in that rule.
The old 50% existence guarantee also relies on that shift distribution.

## A genuine proof from the square

Take g to be the product of any 240 distinct certified factors of q.
Then
\[
       F=2^{2k}g^2,\qquad n-1=FJ,\qquad J=((q/g)t)^2 .
\]
We have \(F\ge2^{110731080}\) and \(F^3>2^{332192831}>n\).
For a supplied residue y set \(z=y^{2^{2k-1}g}\bmod n\).
Require
\[
       z^g=-1\bmod n,\qquad
       \gcd\left(n,\prod_{f\mid g,\ f\ {\rm prime}}(z^{g/f}+1)\right)=1 .
\]
At each prime divisor p of n the first check puts the order of z
in the form \(2d\), with \(d\mid g\). Missing any f would give
\(z^{g/f}=-1\bmod p\). Therefore z has order \(2g\). In the order
of y the exponent of two must be \(2k\) and each f has exponent two,
since raising y to \(2^{2k-1}g\) leaves exactly one copy of each.
This forces \(F\mid p-1\).

Apply the [cubic discriminant check](grid_circle_certified.md) with F.
If n is composite then \(n=(1+Fu)(1+Fv)\) for positive u,v, with
\(uv<F\) and \(u+v\le uv+1\le F\). Taking
\(s=1+((J-1)\bmod F)\) recovers \(u+v\), and \(w=(J-s)/F\)
recovers \(uv\). Reject if \(w>0\) and \(s^2-4w\) is a nonnegative
square. These checks prove primality deterministically.

For prime n, generate \(y=b^J\bmod n\) with b uniform among residues
of Jacobi symbol \(-1\). Such a draw has the required two-part, and
the probability of missing any f is at most
\(240\cdot2^{-511}<2^{-503}\) by cyclicity. Base three is a
convenient first try since \(n=5\bmod12\). Its order can miss f,
so a failed complementary check may require a fresh base.

The [four-way tree and six-bit budget](grid_radial_order_tree.md)
give the following counts. For the verifier, use one g-power and
\(2k-1\) squares to obtain z, the complementary tree on g, one
512-bit power of its first leaf to check \(z^g\), and 239 products
of the shifted leaves. For the producer, J has at most 221,461,751
bits.

| Operation | Modular product upper bound |
|---|---:|
| Produce one y | 258,372,099 |
| Independently verify | 111,263,813 |
| Combined per attempt | 369,635,912 |

The older complete q-order tree costs up to 1,510,882,765 products
on the general flat labels. These counts weight a square as one
product. They exclude ordinary integer work, gcds, small certificate
checks and searching for a successful n.

## Reduced checks

Use \(q=101\cdot103\cdot107\cdot109\cdot113\cdot127\cdot131\),
\(g=101\cdot103\cdot107,\ W=P_{67},\ k=2\). Among 3,204 choices of t,
1,115 survived the wheel. All 1,115 passed the moving-base identity,
including 32 multiples of 73. FLINT found 114 primes. The fixed
base-two Euler test returned those 114 in this control. The square
proof certified all 114, with four needing a retry after base three.
The full-size work checks the exclusion, counting and proof-cost
bounds. It leaves the search for a prime in the square family open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_autoorder.py
~~~
