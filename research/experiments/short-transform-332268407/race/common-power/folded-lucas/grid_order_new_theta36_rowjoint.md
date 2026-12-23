# Ranking, early checks and shared powers in the same search

For four [independent starts with a common slope](grid_order_new_theta36_rowstripes.md#draw-and-screening-work)
and a screen through \(2^{50}\), reaching 50% discovery requires
**at least 380,104 distinct choices** using the information below.
One year at 320 GB/s allows at most 281,316 choices in the explicit
rational-power model, or 151,893 in the binary model with a 20 MiB
allowance, including one free final success. Their respective discovery
ceilings are **37.007%** and **19.984%**. These are upper bounds
averaged over fresh draws, including the specified rare-event costs.
[Interval checks and two-start experiment](grid_order_new_theta36_rowjoint.py)

| Starts | Screen exponent y | Extra rows per sampled row | Bits disclosed at each end | Disclosure limit B | Minimum choices for 50% | Rational full, upper | Binary with allowance, upper |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 33 | 0 | 0 | 11,200,000 | 326,314 | 43.106% | 23.277% |
| 1 | 36 | 0 | 0 | 11,200,000 | 167,165 | 84.087% | 45.440% |
| 4 | 50 | 0 | 0 | 3,200,000 | 380,104 | 37.007% | 19.984% |
| 8 | 50 | 0 | 24,000,000 | 3,200,000 | 356,595 | 39.446% | 21.300% |
| 16 | 50 | 0 | 0 | 3,200,000 | 547,861 | 25.675% | 13.864% |
| 32 | 50 | 8 | 0 | 8,000,000 | 337,828 | 41.675% | 22.607% |
| 64 | 50 | 8 | 24,000,000 | 8,000,000 | 321,392 | 43.797% | 23.764% |
| 256 | 50 | 8 | 24,000,000 | 8,000,000 | 411,294 | 34.244% | 18.555% |

The 50% column is a necessary condition. The positive sampler's
sufficient budget for four starts is 2,588,665 tests with a uniform
ordering. These two calculations answer different questions. The
table keeps width 9,770 and the full row domain throughout. The
one-start result with unrestricted access to its full \(2^{50}\)
screen remains open. With one million adaptive screen probes on
that grid, the full rational ceiling is 45.955%.
[Adaptive probes](#deepening-the-screen-on-selected-cells) ·
[Local score result](grid_order_new_theta36_rowrank.md)

## What the selector sees

Fix any eligible q. Write \(N=332192810,\ L=221243946,\ D=\lceil2^N/q\rceil\).
Use \(k\) independent uniform starts \(Z_j\) in \([0,D)\), one common V
uniform from 1 to \(\lfloor D/2^{48}\rfloor\), and \(16384/k\)
independent row indices \(t\) per start drawn with replacement from
\([0,2^{24})\). All draws are independent. At each column \(0\le i<9770\)
the central label is
\[
 n=1+q(D+Z_j+tV+i).
\]
Give the selector q, V, the indices and the following observations.

* Reveal each start modulo the primorial through B. For every cell
  reveal its first eliminating prime through \(Y=2^y\), or survival.
  In the extra-row cases include all eight physical rows at offsets
  \(\pm1,\ldots,\pm4\), extending the formula past edges. Only
  central survivors are eligible for nomination.
* At edge width e reveal \(Z_j\bmod2^e\) and the first e bits of
  each label padded to \(N+2\) bits. This determines their low e
  bits as well. Use the table's width for all labels in the row.
* Allow \(2^{80}\) adaptive Boolean equality checks for free. Test
  whether an expression vanishes modulo any product of selected
  central survivors, even with repeated slots. Use hidden starts,
  labels and public rational constants of at most \(2^{60}\) bits
  per component. Binary gates add, subtract, multiply or divide by
  units, with depth at most \(10^7\) from an input to a check.
  A failed required inversion must abort, or be impossible.
  Reductions must preserve the value modulo the queried product.
* Permit arbitrary calculation, training and choices using these
  observations, independent side data and coins. A nomination
  returns the true primality bit. Stop at the first success.
  Each distinct failure must complete one charged test before it
  can be discarded, and a successful output counts as one choice.

The selector receives no other digits of the starts or labels, raw
intermediate residues, timing signals, or side data revealing hidden
starts. Test execution can use the actual numbers and share work
arbitrarily subject to the stated charges. The choice strategy sees
only the specified replies. A different decision procedure or feedback
channel needs its own calculation.

Coalesce duplicate nominations within one stripe by the known key
\(tV+i\). Equal labels from different starts would share a large
prime on the good draws, so the [private-divisor exceptions](grid_order_new_theta36_rowuniform.md#a-large-private-divisor)
already cover them. Repeated slots are still allowed within equality
queries.

## Simultaneous control of the histories

For each stripe use the [first-strike notation](grid_order_new_theta36_rowmask.md#the-information-in-a-screen)
\[
 Q=\prod_{p\le B}p\prod_{\rm hits}p,\quad
 E=\sum_{\rm misses}g_p\log_2p,\quad F=\log_2Q+2E .
\]
Here \(g_p\) is the fraction of residues forbidden by active positions
at a missed prime p. Compute \(F_*\) and \(\sigma_F\) by the
[partial sums](grid_order_new_theta36_rowmask.md#cost-of-a-typical-transcript)
with \(A=\ell(16384/k)9770\), where \(\ell\) is 1 or 9. Add the
\(\ell\) individual rectangle deviations to obtain \(\sigma(x)\)
as in the [translated rectangle proof](grid_order_new_theta36_rowrank.md#transcript-cost-on-overlapping-rectangles).
Counting overlaps with multiplicity preserves the hit inequality.

Let \(x=\max_j(F_j-F_*)_+\). Then \(E x^2\le k\sigma_F^2\) by
summing the individual second moments. Discard any stripe with more
than \(0.7 B\) survivors at B, at total probability cost at most
\[
 b=k\left(\frac{\sigma(B)}{0.7B-A/C_-(B)}\right)^2.
\]
The denominator is positive in every case. On retained histories
\(g_p\le0.7\) for all p, so the miss weight \(V_0=\prod(1-g_p)\)
satisfies
\[
 -\log_2 V_0\le2.5\sum g_p\le2.5E/21<14000000
\]
when \(F\le L\), using \(B>2^{21}\). Also \(-\log_2 V_0\le2E\).

At fixed V and indices the vector of high bits is monotone in the
start, with at most \(2^{e+33}\) different values per stripe by
counting changes across the positions. Condition on these bits and
the low e bits. The possible starts form a progression of step
\(2^e\). The probability any progression is shorter than \(2^H\)
for \(H=L-2e-4096\) is below \(2^{-4000}\), by summing over
possible disclosures. For \(e>0\) drop 2 from Q since the parity
is then fixed. Write \(Q'\) for this adjusted product or Q if
\(e=0\). The ideal weight on the progression is \(\pi=V_0/Q'\).

Use \(c=350000,\ S=H-130-F_*-2c,\ R=32000000\). Discard histories
with \(x>S-R\), costing at most \(k\sigma_F^2/(S-R)^2\). All these
charges are unconditional. Given V, indices and the individual
disclosures and histories, the compatible starts are independent.
The good-history tests only discard entire such cases.

## Conditional bounds at a fixed history

For the [two Selberg squares](grid_order_new_theta36_rowmask.md#bounding-the-chance-for-a-chosen-position)
use first level \(2^{E+c}\) and second level \(2^s\) with
\[
 s=\left\lfloor(H-128-F_*-x-2c)/2\right\rfloor,\qquad 2s\ge S-x\ge R.
\]
For margin a set
\[
 \eta(a)=\exp[-a^2/(2y(110622000+a/3))].
\]
The joint probability of the history and primality of one nominated
cell, on its edge progression, is at most
\[
 \pi\frac{(1+2^{-80})(1+2^{-492})C_+(Y)}{(1-\eta(c))s\log 2}.
\]
Here \(C_+(Y)\) is the [sharper product bound](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
valid for \(y\ge28\). All pin and miss primes are coprime to the
progression step after removing 2 where needed.

We need a matching lower bound on the probability of the history.
Use the [lower bracket](grid_order_new_theta36_admissible.md#an-interval-with-any-allowed-pattern)
\((1-J)B_1\), where J counts violated miss conditions and \(B_1\)
is the first Selberg square with margin \(a=1500000\).
It equals one when \(J=0\) and is nonpositive otherwise.
Its ideal mean after pins is at least
\[
 V_0[1-Y\eta(a)/(1-\eta(a))]\ge V_0(1-2^{-230}).
\]
Indeed \(J\le Y\) and the excess of the square over the avoidance
indicator has mean at most \(V_0\eta(a)/(1-\eta(a))\).

For both brackets use the [Fourier smoothing estimate](grid_order_new_theta36_rowmask.md#interval-endpoints)
with \(M=2^{H-128}\) in the progression coordinate. For the lower
one contract the interval at both ends by \(2^{27}2^{16}M\) before
convolving. The weight lies between zero and the interval indicator.
Multiplying it by the lower bracket still minorizes the desired
indicator, even outside the compatible set. The lower expansion
uses at most \((1+Y)2^{2(E+a)}\) terms, each with modulus at most
\(Q'Y2^{2(E+a)}\). Both bounds fit M by the reserve R.
The ideal history weight is at least \(1/(Q'M)\) by the bound
on \(V_0\). The same relative rounding estimate
\(M^3 2^{-17\cdot2^{27}}\) applies against this weight.
Including contraction and the bracket deficit gives probability
at least \((1-2^{-79})\pi\) on the original edge progression.
In particular there are at least \(2^{R}\) compatible starts
since \(\pi\ge 2^{-F}\) and \(H-F\ge R+2c+130\).

Dividing bounds a nomination's conditional prime probability by
\[
 \frac{2C}{S-x},\qquad
 C=\frac{(1+2^{-70})C_+(Y)}{(1-\eta(c))\log2}.
\]
The probability that a particular prime \(p>2^{10200000}\) divides
a given central label is zero for \(p\mid q\). Through \(2^R\),
add its one congruence to the first upper square in place of the
second square. The modulus fits M and division by the history
lower bound gives at most \(2/p\). Above \(2^R\) count the pins
and this congruence alone. The conditional upper bound is
\[
 \frac{1/(Q'p)+2^{-H}}{(1-2^{-79})\pi}<2^{-10200000},
\]
by the miss weight and reserve. Thus throughout we may use
\(2^{1-10200000}\).

## Early queries, including repeated positions

Fix the visible information and coins. Follow a reference path with
negative primality replies, as in the [early equality argument](grid_affine_early.md#one-path-through-an-adaptive-search).
For each equality, expand its numerator by cross multiplication.
Each target label is a primitive linear polynomial in its own start.
Group equal polynomials together. Return yes on this path exactly
when their product with multiplicities divides the numerator
formally. Gauss's lemma makes every such yes true at evaluation.

For a formal no choose a label \(n=1+q(D+Z_j+h)\) whose formal
multiplicity r is below its multiplicity in the product.
Substitute \(Z_j=-(1+q(D+h))/q+X\) and clear powers of q.
The coefficient at \(X^r\) is nonzero as a polynomial in the
other starts. At a numerical yes the residual numerator after
removing \(n^r\) must be divisible by n. Reducing modulo n sends
\(Z_j\) to the stated root, since q is a unit there. Consequently
the coefficient must vanish modulo n. This also handles distinct
polynomials that happen to evaluate to overlapping integers.

The polynomial has degree at most \(2^{10000000+1}\).
Its exact vanishing after drawing the other starts costs at most
\(2^{10000001-R}\) by the polynomial zero bound on independent
finite sets. Otherwise the log of its absolute integer value is
below \(2^{10000000+62}\). To see this, substitute the known
other starts and the affine expression in X into the inputs as
rational polynomial pairs. The maximum log of the coefficient
1-norms starts below \(2^{60}+1\). Each cross-multiplied gate
at most doubles that bound and adds one.

By the [truncated product bound](grid_order_new_theta36_chaincost.md#why-most-draws-satisfy-both-conditions)
with \(b=10200000,\ f=L-b,\ t=4.1\), the unconditional risk of
any central survivor having all prime divisors through \(2^b\)
is below \(3.476\cdot10^{-15}\). Charge this once. Otherwise at
least one larger prime must divide the nonzero coefficient. Sum
the preceding conditional divisibility bound over at most
\(2^{10000000+62}\) primes per query. Even summing both types
of disagreement over \(2^{80}\) reference queries gives less
than \(2^{-1900}\). The first disagreement suffices, so adaptive
choices along other paths contribute no further cost.

## Total chance

Outside the charged errors, any success occurs among the g choices
on the reference path. Conditional success on a retained history
is at most \(\min(1,\alpha/(1-x/S))\), where \(\alpha=2gC/S\).
For \(0\le t<1\),
\(\min(1,\alpha/(1-t))\le\alpha+\alpha t+t^2\).
For \(t\le1-\alpha\) use the geometric remainder and otherwise
the right side is at least one. Put \(u=\sqrt{k}\,\sigma_F/S\).
The unconditional upper bound is
\[
 b+\frac{k\sigma_F^2}{(S-R)^2}+2^{-38}
    +u^2+\alpha(1+u).
\]
The error allowance includes edge losses, the early checks and
the transfer exceptions. For [explicit rational gates](grid_order_new_theta36_rowuniform.md)
put \(g=281316\) for full Euler or \(g=282301\) for the shorter
threshold. For [binary integer gates](grid_order_new_theta36_rowcache.md)
put \(g=151893\). The replay checks both integers bracketing 50%
in this formula. The formula charges the first success as free.

## Deepening the screen on selected cells

On the original single-start grid give the selector the full residue
through \(B=3200000\) and up to \(a=1000000\) adaptive probes of
cells for their first strike through \(2^{50}\) or survival. Use
zero edge bits. Nominations and equality checks use only probed
survivors. Even with the same early equality allowance, reaching
50% requires at least **306,080 choices**. The rational full and
binary ceilings are **45.955%** and **24.813%**.

Construct the probing path with the same formal equality replies and
failed nominations as above. After fixing coins, each probe address
is determined by previous first-strike answers on this path. Thus
the set giving a complete probe history is exactly its intersection
of pins and misses. It adds at most \(a\) new pins, each costing at most
50 bits, and has \(g_p\le a/p<0.7\) at every miss. Any deviation
from the path is covered by the conditional estimates above.

Write \(b_0=\log B,\ t=50\log 2\) and
\(\delta=\log[(1+0.2/t^2)/(1-0.2/b_0^2)]\). For \(b_0\le v\le t\)
the reciprocal sum of primes in \((e^v,e^t]\) is at most
\(\log(t/v)+\delta\) by the explicit primorial bounds. Multiply
the initial sum by \(b_0\) and add the integral of the tails.
This gives
\[
 \sum_{B<p\le2^{50}}\frac{\log_2p}{p}
 \le (t-b_0+t\delta)/\log2 <28.444 .
\]
Hence \(F\le F_*=1.0005B/\log2+
a[50+2(t-b_0+t\delta)/\log2]<111505484\).
This holds deterministically. Use \(x=b=u=\sigma_F=0\) in the
total bound and retain the \(2^{-38}\) allowance.

## Reduced check

For two independent starts in \([0,420)\), a common slope of 11,
rows 0, 1, 1 and 3 and five columns, the script grouped starts by
their residue modulo six and the complete screen through seven.
It picked a survivor using both histories. All 176,400 pairs agreed
with counting by independent conditional sets. There were 128
histories per start and 91,744 prime hits. Four pairs had no
eligible nomination. When both slots survived, a query modulo
\(n^2 m\) with numerator \(nm(m-n+34)\) produced 179 exceptional
zeros in 37,564 queries, all matching the residual test. This checks the conditioning
and repeated-label logic on small inputs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowjoint.py
~~~
