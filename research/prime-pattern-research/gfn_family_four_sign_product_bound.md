# Range for two different resident operands

## Result · December 23, 2026

The existing eleven fields suffice for a general product in the
[resident representation](gfn_family_four_sign_resident.md) on the
three-weight grid. Independently redrawn operands meet the range
budget at width **3,834**. Even operands using the **same aligned
midpoint table** meet the original width 5,413. Thus a saved state
from the same fixed schedule can be multiplied by a later one without
a fresh redraw under the conditions below. A product still needs
its own parity calculation.

### Algebra and refreshing an old endpoint

Use one sign, one physical input, the same k on both sides, and
the existing $J^n=-1$, $n=2^{21}$, $j=n/4$, $S=\pm(J^j-J^{3j})$,
$\eta=1+S$, $\lambda=S-1$, $\Delta=A+BS$, $G=\Delta-J$.
For five- and six-field products U and V write $Q=UV$.
For two states $Z_i=UJ^{-1}\eta^k z_i\bmod G$, compute

$$
C=\lambda^k Z_1 Z_2,\qquad
(J-\Delta)K=JC\bmod U,\qquad
d=(\Delta K+J(C-K))/U.
$$

The same filter makes d integral. In the quotient it represents
$JC/U=UJ^{-1}\eta^k z_1z_2$. The [transfer and emission bounds](gfn_family_four_sign_resident.md#precision-and-checks)
depend only on $|C|<.995Q$ coordinatewise, the field normalization
and correct parity. Apply the usual multiplier one or three afterward.

An old bounded vector Z can be refreshed directly. Feed $d=Z$ to the
six-field level calculation with multiplier one, converting its ordinary
images to $v_q=-MZ/V_q\bmod q$, using its own low bit. Here
$M=2^{18}$ and $V_q=V/q$. Since $|Z|\le R+2<V/1024$ for
$R=A+2B$, the projection error and level bounds apply. Use new draws
to obtain h and emit $Z-Gh$ in all eleven fields with parity
$Z+Jh\bmod2$. This changes the representative by an exact multiple
of G. A stored snapshot must first pass the
[restore checks](gfn_family_four_sign_restart.md). For an arbitrary
pair of previously chosen bounded inputs one can redraw both with
new tables after fixing the inputs. If one operand is the sparse
initial $UJ^{-1}\eta^k$, then $C=UJ^{-1}Z_2$ and the range is
deterministic, including the case of two initial operands.

### Independent operands

Fix the true inputs and exponent schedule before drawing. Write
$Z_1=GX$, $Z_2=GY$ in real coefficient coordinates after redraw.
Fractional coordinates of $G^{-1}d$ are invariant under changing
representatives. Thus the [midpoint argument](gfn_family_four_sign_range.md)
applies pointwise at every prescribed state, even when the two
true residues coincide or one is a known power of the other.
Allow the worst legal rounding at each ambiguous word before taking
a union over possible first failures. This argument also allows
reuse of tables at successive steps.

Put $c+d'S=\lambda^k\Delta^2$, $D_k^2=c^2+2d'^2$. With
$|X_i|,|Y_i|\le1$, omitting the two predecessor terms in
$\lambda^kG^2XY$ costs at most $L_k n(2R+1)$, with $L_k=1,3,7$.
This is exactly the debit in the [weighted guard](gfn_family_four_sign_units.md).
Normalize the leading part by $D_k$.

For output t, group left indices by residue a modulo j and match
them to right indices $t-a\bmod j$. With independent redraws these
are j disjoint eight-word blocks, including coincident index groups.
Each bilinear matrix F has three disjoint signed permutation supports
weighted by $c,\pm d',\mp d'$ over $D_k$. Hence
$\|F\|_F^2=4$ and maximum absolute row and column sums are bounded
by $K=\sqrt3$. At moment argument u use $p=2^{-16}$ and
$B=2/(1+e^{-uK})$. The [Gaussian comparison](gfn_family_four_sign_range.md#exponential-moment)
gives per block

$$
G_1(u)=\frac{u^2}{8(1-3u^2/16)}
+\frac{4Ku(pB)^2}{1-uK/4}.
$$

Indeed the four squared singular values sum to four.
The mean vector has squared norm at most
$8(pB)^2$. Tilting ambiguous points now charges both input tables.
For $T=2^{20}+683$ products per sign, both tails and both signs,
the risk at width h is at most

$$
4nT\exp\{-uh+2np(B-1)+(n/4)G_1(u)\}.
$$

Using $K<1.733$ for the linear terms and $B\le1+uK/2$, the
[integer replay](gfn_family_four_sign_product_bound.py) bounds
this by $1.977\cdot10^{-11}$ at $(u,h)=(.029,3834)$ and
$2.553\cdot10^{-35}$ at $(.0408,5413)$. These two rows assume
fully independent coordinate draws within and between operands.

### Reusing one aligned table

Suppose both stored representatives were obtained by valid redraws
using the same draw at the same coordinate, on a fixed schedule.
The two residuals at a coordinate can be arbitrarily dependent.
For each nonfixed pair of index groups I and J, split its contribution
into $X_I^\top F Y_J$ and $Y_I^\top F X_J$ using the symmetric
coefficient kernel. Let A and B now denote the sums in the two
orientations, maximizing ambiguous choices separately. Each orientation
uses at most one random word per coordinate. The doubled orientation
therefore has precisely the [square bound](gfn_family_four_sign_range.md#exponential-moment)
with squared Frobenius norm 16. The at most two fixed groups together
cost at most $8\sqrt3$ by the absolute weight sum. For each tail use

$$
e^{u(A+B)}\le(e^{2uA}+e^{2uB})/2.
$$

This retains the square's risk bound regardless of dependence between
orientations. It also works for the [1,600-wise table](gfn_family_four_sign_refresh.md)
because its degree-200 polynomial is convex on the real line,
$P_{200}''=P_{198}>0$. Apply that comparison to the maximized sums
after charging the fixed groups. Its conservative upper bound
$1.988573\cdot10^{-11}$ for T slots permits **6,029 extra products
per sign** before the combined bound reaches $2\cdot10^{-11}$.
Count all prescribed squares and products in that budget.
Draw-dependent endpoint selection, reindexing a shared table across
operands or restarting conditionally with that same table requires
another argument.

### Parity and implementation cost

Over characteristic two a product has all cross terms. Compute
the binary cyclic convolution of the two input parity vectors,
then apply $\lambda^k\bmod2$. One sufficient implementation runs
an extra negacyclic convolution of the unweighted bits in any one
of the eleven fields before the carry filter. Each coefficient
has magnitude at most n, so the centered field lift is exact and
negacyclic signs disappear modulo two. The alternative of a
carryless binary product needs separate costing. A general product
also needs two forward images unless one was saved. This analysis
earns no elapsed-time credit.

The replay checked 1,440 coefficient decompositions and parity
identities on short rings for equal and distinct operands, both
signs and all weights. One low-priority M4 thread took .19 CPU /
.22 wall seconds, peak RSS 15,695,872 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /usr/bin/python3 -B gfn_family_four_sign_product_bound.py
~~~

The publication replay reproduced both tail limits
and all short coefficient checks in .10 CPU / .11
wall seconds. The [resident implementation](gfn_family_four_sign_vector.md#multiplication-and-protected-restart)
uses an additional unweighted transform for parity.
