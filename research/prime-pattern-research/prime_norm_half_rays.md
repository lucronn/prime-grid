# Exact direction sums at the last precision

## Protocol · 2026-12-19

Use the [complete phases](prime_norm_half_uniform.md)
at modulus \(Q=2^m\) on the [signed norm grid](prime_norm_half_quotient.md).
In the primitive frequency shell write \(a=b\lambda\)
with \(b\) odd. Sum first over **all** odd multipliers,
then over all directions in one class modulo \(2^h\).
Normalize by twice the inverse Fourier weight. Test both
\(m=2k-2\) and \(m=2k-1\), \(k=166096420\), at the
physical exponents without constructing the integers.

* At \(h\le k\) predict the full class sum from a
  single slope constraint on the actual norm graph.
  Check the extra secant bit when \(m\) is even
  and \(h=k\). Determine which keys are common to
  every slot. Compare the number of terminal keys to
  the earlier grouping of dyadic returns.
* At \(h>k\) predict a sparse set of signed lines from
  the stationary phase and compute each clipped sum by
  Euclidean floor sums. Independently invert the phase
  in the target and count the directions compatible
  with a single point. Try sampling one descendant per
  key. Locate the first precision where false contributions
  can appear on the full grid and on exact individual
  clips. Test whether every true point has constant
  sign and whether the false signs cancel in each key.
* Exhaust \(k=4,5,6\), with positive normalized targets
  below the first eighth of the even modulus. Check
  exact signed identities at every \(h\), including
  the final wrap, negative coordinates, odd and even
  weights, multiple slots in a row, and deliberately
  clipped windows admitting shifted targets. Compare
  the root phase, discrete orthogonality, direct norm
  residues and grouped floor sums. Check high precision
  in a small number of additional cells. Reject the
  corresponding identity at any mismatch. Price both
  directions and nonempty keys. No prime-rate fitting.

### Finite panels before execution

Use every positive target below the specified cut for
\(k=4,5\). At \(k=6\) use the first eight and last
eight plus the multiples of eight. Exhaust all directions
and signed points for each retained target at the finest
level, and fold the full tables recursively. Compute
direct orthogonality for complete residues at \(k=4\)
on a translated four-point set, and compare floor sums
at every finer level on the signed boxes. Check the
pointwise direction involution suggested in independent
review, including both cases at the terminal pair.
At \(k=6\) exercise three scaled rows of lengths
four, two, two on the available target table.

### Follow-up after the first replay

All true points contributed with positive sign at
every finer direction in their parent. Test whether
another signed contribution, even a false one from
a different slot, can meet any of these descendants.
Use a single necessary test at \(a=k-2-55000000\)
low coordinate bits and \(2a+1\) low norm bits to
cover **all** descendant precisions at once. On the
same slot try the short-direction bound on the
common low graph. Across positions use a high target
word, including the enlargement of the same-row
anchor interval. Aim for failure probability below
\(2^{-1000000}\) over the fixed draw. On small grids
check every direction of each true parent against
all possible tagged interferences, and count contacts
on both sides of the short-direction criterion.
Check the conditional anchor count on complete and
truncated slope intervals with and without the
displacement of the first index.

## Result

The twice-normalized primitive Fourier sum at the
final modulus gives the **exact integer count** of
a label on the signed grid. Through the first \(k\)
bits the grouped directions are just the first-coordinate
classes in a different order. Beyond them, each direction
group uses at most eight Euclidean floor sums. There
is a pointwise pairing that cancels every spurious
contribution simultaneously over all labels.

On the fixed TF25 law something stronger happens on
the true points. Except on a draw of probability below
\(2^{-1096371}\), **all** the first 55 million finer bits
give the following property. Every solution on every
slot gives its own distinct parent direction, and all
\(2^t\) descendant directions at depth \(k+t\) receive
that solution with the same positive sign, with **no
other contribution from any position**, even before
taking parities. The only intrinsically invisible
position in the vector answer is the zero tag of
the first B row. The bound does not assume GRH.
Explicitly retaining all active finer directions would
therefore multiply work on genuine hits. One may
instead keep parent directions or use an implicit sum.

## Direct orthogonality before computing the phase

Write \(E(r,s)=G(r)+H(s)\),
\(G(r)=2r^2+r,\ H(s)=24s^2+9s\).
Let \(F(r)\) be defined by \(E(r,F(r))=A\)
on the dyadic integers. For \(Q=2^m\) write
\[
 \Delta(z)=[z=0\bmod Q]-[z=Q/2\bmod Q],\qquad
 e(z)=\exp(2\pi i(z\bmod Q)/Q).
\]
Use \(m=2k-2\) or \(2k-1\), \(k=166096420\).
For \(-2^{k-3}\le r<2^{k-3}\),
\(-2^{k-4}\le s<2^{k-4}\), both quadratics
attain their maximum at the negative endpoint.
Thus \(0\le E<2^{2k-3}\), and the physical
\(0<A<2^{2k-5}\) gives
\(\Delta(E-A)=[E=A]\). This is where the last
bit of extra precision enters.

At \(2\le h\le m\) fix a direction
\(\lambda=1\bmod4\) modulo \(2^h\). Use the
[complete graph sum](prime_norm_half_uniform.md)
\(S_m(a,b)=\sum_{x\bmod Q}e(ax+bF(x))\).
Define the contribution of the direction at a
single grid point by
\[
 P_{h,\lambda}=\frac{2}{Q^2}
 \sum_{b\bmod Q\ {\rm odd}}
 \sum_{\ell=\lambda\bmod 2^h\ (\bmod Q)}
 S_m(b\ell,b)e(-b(\ell r+s)).
\]
All other primitive frequencies vanish. Summing
the lifts of \(\lambda\) first forces
\(x=r+Rj,\ R=2^{m-h}\). The odd multipliers give
\(Q\Delta(z)/2\). Since \(H\) preserves dyadic
distances and the half-period modulo \(Q\),
\[
 P_{h,\lambda}
 =2^{-h}\sum_{j\bmod 2^h}
             \Delta(E(r+Rj,s-\lambda Rj)-A).              \tag{1}
\]
The sign in the argument does not affect \(\Delta\).
The sum of all \(P_{h,\lambda}\) is
\(\Delta(E(r,s)-A)\) by Fourier inversion, or
by subtracting the even frequencies from all
frequencies and doubling.

If \(h\le k\), expansion of (1) replaces \(j^2\)
by \(j\) because \(2(m-h)+2\ge m\).
The coefficient of \(j\) after removal of \(R\) is
\(4r+1-\lambda(48s+9)+2R(1+12\lambda^2)\).
The last \(24R\lambda^2\) term vanishes modulo
\(2^h\). Summation on a nonconstant progression
cancels the two signs exactly. Hence
\[
 P_{h,\lambda}=\Delta(E(r,s)-A)
   \left[\lambda=\frac{4r+1+2R}{48s+9}\bmod 2^h\right].
                                                               \tag{2}
\]
At \(h=k\) the extra \(2R\) matters for the even
conductor only. On the graph the ratio takes every
value one modulo four exactly once as \(r\) runs
modulo \(2^{h-2}\), by the [orientation isometry](prime_norm_half_rows.md).
Thus \(h=k\) fixes **one** ordinary \(r\) in the
box. On each slot this also fixes at most one \(s\)
by lifting the low graph and checking the signed
range. The correspondence between ratios and low
keys is shared across all slots for \(h-2\le d-4\)
by the common target residue. Finer indexing can
depend on the label. This extends the earlier
[complete slope groups](LEDGER.md) to the two
conductor parities and the entire hierarchy of
the present signed graph.

## Finer directions as signed lines

For \(h\ge k+1\) put
\[
 W=12\lambda^2+1,\quad C^2=(93+96A)/W,\quad C=9\bmod16,
 \quad \xi=(\lambda C-1)/4,\qquad
 f(\lambda)=\frac{CW-12\lambda-9}{48}.
\]
The [stationary formula](prime_norm_half_uniform.md)
has phase \(b f(\ell)\). Its Taylor series at
\(\lambda\) has linear coefficient \(\xi\) and
all changes beyond it have valuation at least
\(2h-3\ge m\) on increments divisible by \(2^h\).
Indeed the quadratic coefficient is \(C/(8W)\)
and all later coefficient valuations are at least
minus four. Summing the \(Q/2^h\) lifts of the
direction now forces \(r=\xi\bmod R\). The
remaining odd multipliers, including the short
end phases, give exactly
\[
 \begin{aligned}
 P_{h,\lambda}
 &=2^{k-h}[r=\xi\bmod R]\sum_{\delta\in\mathcal D}
              \Delta(f(\lambda)-\lambda r-s+\delta),\\
 \mathcal D_{\rm even}&=\{3Q/8\},\qquad
 \mathcal D_{\rm odd}=\{0,3Q/4\}.                          \tag{3}
 \end{aligned}
\]
An independent prime-researcher derived the same
formula and the following target inversion.

Use \(r=r_0+Rj,\ 0\le j<J\) in the clipped range.
For each offset and each sign, the required
\(s\) is \(z-\lambda r\bmod Q\). For a clip
\(s_0\le s<s_1\), its count is
\[
 \sum_{j=0}^{J-1}
 \left(\left\lfloor\frac{s_1-1-z+\lambda(r_0+Rj)}Q\right\rfloor
      -\left\lfloor\frac{s_0-1-z+\lambda(r_0+Rj)}Q\right\rfloor
 \right).
\]
Thus one supplied direction takes a root lift,
constant-size projection arithmetic and four or
eight [Euclidean sums](pell.py) per slot. Multiply
the result by \(2^{k-h}\) only after signed addition.
Parity before clearing this scale can lose the answer.

### A cancellation rule independent of the target

Let \(X=4r+1,\ Y=48s+9,\ L=X-\lambda Y\).
The inverse of \(z=f_A(\lambda)\) in the target is
\[
 A(z)=\frac{(48z+12\lambda+9)^2-93W}{96W}.
\]
It uses the required root since
\(48z+12\lambda+9=9W\bmod16\). At \(z=s+\lambda r\)
it equals \(E(r,s)-L^2/(8W)\), and its derivative
is nine modulo sixteen. Thus shifts divisible by
\(Q/8\) are preserved modulo \(Q\). At the inverse
target \(\xi-r=-L/(4W)\). Changing \(z\) by a
multiple of \(Q/8\) preserves this relation modulo
\(R\) since the change of \(\xi\) is a multiple
of \(12(Q/8)\). So (3) has the equivalent expression
\[
  2^{h-k}P_{h,\lambda}=
     [4R\mid L]\sum_{\delta\in\mathcal D}
             \Delta(A-E(r,s)+L^2/(8W)+\delta).             \tag{4}
\]
This applies to the normalized target of every
slot without any additional choice of sign.

* Write \(v=v_2(L)\), allowing infinity at zero.
  On the support of (4), if \(v\le m-k\), flip
  bit \(m+1-v\) of \(\lambda\), indexing from zero.
  It is between \(k+1\) and \(h-1\) and above \(v\).
  This preserves \(v\) and changes \(L^2/(8W)\)
  by \(Q/2\bmod Q\). The cross term has valuation
  \(m-1\), the squared increment has valuation at
  least \(m\), and the denominator change vanishes
  at this precision. The two signs cancel for
  every target.
* When \(m=2k-2\) and \(v\ge k\), flip bit \(k\).
  Now the squared increment changes the shift by
  \(Q/2\) and the cross term vanishes. At \(v=k-1\)
  leave the direction unpaired. The shift is
  \(5Q/8\bmod Q\) since \(W=5\bmod8\), and its
  sum with \(3Q/8\) is zero modulo \(Q\).
* When \(m=2k-1\) and \(v\ge k\), pair at bit \(k\).
  The shifts are zero and \(Q/4\) in some order.
  The sum of the two expressions after the indicator
  in (4) is \(2\Delta(A-E)\), since the quarter
  offsets cancel.

The pairing depends on the point and direction
but is valid on every slot at once. In particular
a true point contributes \(+1\) in (4) at **all**
\(2^{h-k}\) descendants of its parent from (2).
For even \(m\) the condition is \(v=k-1\), and
for odd \(m\) it is \(v\ge k\). Directions outside
that parent cannot see a true point because the
shift has valuation below \(m-3\) for even \(m\)
or below \(m-2\) for odd \(m\) in the first case
of the pairing. The extra even case \(v\ge k\)
also misses the required end phase.

Every active entry requires \(E=A\bmod 2R^2\)
by (4), including both quarter offsets in the
odd case. For odd \(m\) and \(h=k+1\) the modulus
is \(Q/4\), already larger than the entire error
on the grid. On individual clips \(G,H\le A\),
the error has magnitude at most \(A\), excluding
aliases through \(h=k+1\) for even \(m\) and
\(h=k+2\) for odd \(m\). In these ranges choosing
one child per parent and using the integer
normalization in (4) gives the exact count.
The first levels beyond them have small
counterexamples in the replay.

## Isolation through 55 million more bits

Fix the [three-row TF25 draw](prime_norm_prefix.md),
\(S=2^{23}\) positions, \(M=2^{d-4}\). Use
\[
 a=k-2-55000000=111096418,\qquad B=2^a,\qquad
 q_0=2B^2=2^{222192837}.
\]
Consider any true \((r,s)\) in any named position.
In either conductor parity, any active point
\((r',s')\) on any descendant of this true parent
through the indicated depth must satisfy
\[
 r'=r\bmod B,\qquad E(r',s')=A'\bmod q_0 .                 \tag{5}
\]
Indeed \(R\ge B\) so (4) fixes the orientation
modulo \(4B\) and gives the stated norm condition.
All targets agree modulo \(B\) because \(B\mid M\).
The orientation isometry gives the first equality.
This one necessary condition covers every descendant
and both parities, with no union over branches.

**Same position.** Now \(A'=A\), so \(s'=s\bmod B\)
as well. Write \(r'-r=Bu,\ s'-s=Bv\) with
\(|u|<U=2^{k-2-a},\ |v|<V=2^{k-3-a}\).
For another point the difference of the two norms
in (5) gives \(Xu+Yv=0\bmod 2B\). Both differences
must be nonzero with the same valuation \(j\).
A pair fixes \(X/Y\bmod 2B/2^j\), so at most
\(2^{j+1}\) keys modulo \(B\) permit it. At each
\(j\) there are at most \(UV/4^j\) such pairs.
Hence fewer than \(4UV\) keys can be exceptional.
By the [per-key shell bound](prime_norm_half_occupied.md)
at fixed slope the expected number of true points
per key and slot is at most \(2/B\). This gives a
probability below \(8SUV/B=2^{-1096393}\) of even
one such interference. The exceptional key set
uses only the common low graph.

**Other position.** On a given key a second slot
has expected \(2^{2k-5}/(B q_0)=2^{-1096420}\)
preliminary pairs in (5) when its target is uniform
over the high residues above \(M\). This follows
from the same [complete-period calculation](prime_norm_half_census.md).
It also holds for any prescribed base modulo
\(gM\) with \(g\mid 2^{21}\), since the second
coordinate length is divisible by \(gM\) and
\(q_0/M\) divides both input word lengths.

Across rows, condition on the shared slope and
first row. The other anchor is independent. Within
a row let \(i\) be the true position, \(j\ne i\)
the interfering one. Write \(\Delta=\Delta_0+b\).
As in the [two-slot comparison](prime_norm_half_occupied.md),
enlarge \(z=a_{\rm row}+ib\) to the independent
interval \(0\le z<K+nJ<2K\) with \(K=2^{k+400}\),
\(J=2^{k+368}\), \(n=2^{22}\). This rectangle
contains every original pair with unit multiplicity.
The first target is fixed by \(z\), and its mean
number of actual points over the enlarged range
is at most two by the shell bound. The second
target varies with slope in steps \((j-i)MW\)
where here \(W\) denotes the odd wheel. It therefore
has the required uniform distribution with
\(g=2^{v_2(j-i)}\). Charge the enlargement and
the first point count by a factor of four. Summing
over ordered pairs gives failure probability below
\(4S^2 2^{-1096420}=2^{-1096372}\).
Together the two exceptions are below
\(2^{-1096371}\). In particular the claim includes
repeated labels and slots with multiple true points.

### Price and scope

On the good event, for any true point with nonzero
tag, each of its \(2^{55000000}\) descendants at
the last tested depth has one nonzero vector
contribution before dividing by \(2^{55000000}\).
Even streaming one bit per such contribution at
320 decimal GB/s takes over \(2^{54999933}\)
years. A scan of the parent list already costs
over \(2^{166096351}\) years at that bandwidth,
with \(2^{k-2}\) parents. Aggregation is permitted.
The pricing concerns the explicit lists. The
involution computes their sum once the true
sources are known. Finding those sources is the
unresolved part.

The [natural-address floor](prime_norm_half_quotient.md)
of .5024741660 assumes Dirichlet GRH, zero prior
exclusions, more than \(2^{k+377}\) eligible prime
anchors per slot and slope, and acquisition within
16,196,707–17,719,841 seconds after setup, input,
slot charges, 75 reserve days, deterministic T4
proof and independent signed replay. The [direct
calendar](prime_near_precision.md) is still
139,017–159,354 years for 50% at the pilot prices.

## Checks

Run [prime_norm_half_rays.py](prime_norm_half_rays.py)
and [prime_norm_half_rays_keys.py](prime_norm_half_rays_keys.py)
with the [single-thread command](prime_norm_half_mix.md).
The first pass checked 1,504 direct orthogonality
sums, including 132 negative ones, and 54,160
direction groups from 67 targets with both moduli.
All 25,600 sibling comparisons, 10,012 pointwise
partner checks and 2,826 coarser sums passed.
There were 1,828 positive true contributions and
8,184 false signed contributions. Dropping the
secant bit changed the parent of all 29 even-shell
true points. Keeping just the low child of every
parent at each depth gave 199 incorrect totals.
The first false contributions on the full grid
occurred at the first extra bit for even \(m\)
and the second for odd \(m\). On individual clips
they began at the second and third bits respectively.
All 192 mixed words agreed, with 24 distinct outputs.
There were 240 further true-direction checks through
\(k=192\).

The second pass covered 9,196 true directions,
30,218 interferences from other targets and 40
within one target in the reduced grids. All met
(5). The short-direction control gave 28 exceptional
and 92 regular keys. Of 10,752 comparisons of
anchor intervals, 7,392 were strict and 5,936
needed at least one point above the cutoff for
the unshifted anchor word. Together the checks
used 3.75 M4 CPU seconds, 3.90 summed wall seconds
and 49,004,544 bytes peak RSS. No physical labels,
GPU or cloud work were used.
