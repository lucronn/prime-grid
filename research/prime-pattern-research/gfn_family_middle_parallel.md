# Can independent corrected butterflies share low products?

## Protocol before the joint test · December 24, 2026

The [single-pair bound](gfn_family_middle_balance.md#can-two-affine-stages-retain-three-low-products)
counts gates after the two fixed quotients in one corrected
butterfly. Allow arbitrary shared affine intermediates and
fanout across m independent copies. Keep its signed words,
offsets, allowed left shifts, signed ternary additions and
one-output multiply-adds. Use two separate tests.

* At depth at most two, conjecture the sharp lower bounds
  $G\ge4m$, $P\ge3m$, $G+P\ge8m$ on total and charged gates.
  Allow the entire circuit to depend on the chosen roots.
  Reuse the original field 1,103,626,241 and all physical
  forward 0, forward 2 and inverse 1 root positions in
  both middle runs. Check the original coefficient and
  helper exclusions and the additional shifted-root
  exclusions needed for helpers shared across outputs.
  Verify endpoint constructions. Include a synthetic
  coefficient showing why the extra exclusion matters.
* At arbitrary depth require common wiring across settings.
  Conjecture $P\ge3m$ even with arbitrarily many cheap gates.
  Compare two of the mandatory fields, 1,103,626,241 and
  1,102,053,377. Check odd root variation at fixed field
  for each physical group. Build explicit combinations
  of the actual coefficient differences yielding three
  independent order-two rows per group. Examine whether
  the fixed-field restriction alone would suffice.
* Stop any conclusion where the hypotheses fail. Use the
  existing generated host tables with the physical d = 484
  plan, one low-priority CPU thread and no GPU or search
  outcomes. Neither bound assigns a timing credit.

## Result

For **any number m of independent corrected butterflies**
on the tested roots, sharing gates cannot improve the
depth-two cost curve. Every gate budget from $4m$ to
$5m$ trades exactly one extra gate for one fewer product.
At unrestricted depth a circuit common across the tested
fields and slots still needs at least **three products
per butterfly**, even if cheap operations are unlimited.

| Per butterfly | Total gates | Products | Affine depth |
| --- | ---: | ---: | ---: |
| Two independent outputs | 4 | 4 | 2 |
| Three weighted inputs | 5 | 3 | 2 |
| Balanced | 4 | 3 | 3 |

The [earlier quartet proof](gfn_discovery_quartets.md#exact-low-word-contract)
treats a dependency between two adjacent layers. Here the
inputs of different butterflies vary independently. The
depth-two result permits a different circuit for each
choice of roots. The arbitrary-depth result uses the
[quartet input-cut argument](gfn_discovery_quartets.md#lower-bound-from-the-input-coefficients)
with fixed cheap shifts and no addition budget.

## Arithmetic and independent sources

Use $R=2^{32}$, $L=R/2$, $K=R/4$. The inputs for one
block are $a,b,j=\lfloor a/K\rfloor,h=\lfloor bt/R\rfloor$,
where $t$ is the stored quotient of the signed root w
for field q. Preserve the two exact low words, allowing
constant offsets. In source order $a,b,j,h$ the linear
coefficient rows are

$$
S=(1,w,-q,-q),\qquad D=(-1,w,q,-q).
$$

The sum also carries offset $-q$. Hold all blocks at zero
and vary one block at a time by $(a,b)=(\pm1,0),(0,\pm1)$.
Subtract the origin. In order $a,j,b,h$ each resulting
four-row minor has determinant one by the [five-point
test](gfn_family_middle_balance_bound.py). The full
$4m$-row matrix of differences is invertible modulo R.
Thus any affine implementation agreeing on these $4m+1$
inputs must have the stated block-diagonal coefficients.

One gate returns a single word. Cheap gates form a signed
sum of up to three inputs or $\pm 2^k u\pm v$ for
$0\le k\le31$. A charged gate forms $du\pm v$ for an
arbitrary constant d. Allow free signs, fanout, offsets,
repeated operands and unused terms throughout. In
particular a complement is a sign and a constant.
Depth counts gates after the quotients have been supplied.

## Depth two with shared helpers

Fix $q=1103626241$. The [audit](gfn_family_middle_parallel.py)
checks all 60,928 use-site roots. Call a coefficient large
if its residue is outside

$$
E=\{2^k u+v\bmod R:0\le k\le31,\ |u|,|v|\le3\}.
$$

This covers every integer of magnitude at most nine.
In each output the three coordinates b, j and h are large.
Also $0<|w|\le q/2$, and the audit excludes
$w=\pm q\pm2^k\bmod R$ at every position.

Every output uses four distinct sources. It must therefore
be a second-stage gate. Assign first-stage helpers to
blocks as follows.

* Assign a helper touching two or more distinct sources
  of one block to that block.
* Also assign a charged helper to the block of its scaled
  raw source, if present.

These assignments are consistent and unique whenever
made. A ternary helper has only three inputs, and a
charged helper has only two. This counting allows a wire
to feed outputs in many blocks.

### A final ternary sum

Each incoming helper can supply an exceptional coefficient
to at most one raw source, through its shifted or scaled
term. Every other coefficient in it has magnitude at most
three. The final sum needs an exceptional term on **each**
of b, j and h. Its three operands must consequently come
from three distinct binary helpers, one exceptional term
apiece. At any such coordinate the other contributions
total at most three units, including the unscaled input
of the same helper. A shifted exceptional term would put
the result in E. All three helpers are therefore charged
and assigned to this block.

### A final binary gate

Both operands must be helpers touching at least two local
sources each. Otherwise a single helper would supply at
least three local coordinates by itself. It would be a
ternary helper with three distinct signed inputs. Those
three output coefficients would agree up to sign, which
fails for every triple in the target.

At least one of b, j and h has no exceptional input from
either helper. A shifted final gate would put this
coefficient in E. Hence the final gate is charged.

Suppose both helpers were cheap. The unscaled helper alone
cannot supply any large coordinate. Thus the scaled helper
must touch b, j and h and be a signed ternary sum. The
unscaled helper must supply a. If it is a ternary sum, it
has at most two unit terms left to change the common
magnitude on b, j and h. The distance between w and either
sign of q modulo R exceeds two. If it is binary, it must
alter b, since altering only j or h leaves w equal up to
sign to the other q coefficient. Its form must therefore
be $\pm a\pm2^k b$, giving the excluded
$w=\pm q\pm2^k\bmod R$. This proves that at least one
assigned helper is charged.

### Counting and equality

If a block has exactly two assigned helpers, both final
gates are binary on the same two helpers. Set all other
blocks to zero. The [single-pair adjugate test](gfn_family_middle_balance.md#can-two-affine-stages-retain-three-low-products)
forces both helpers to be charged as well. The audit
reuses its 2,281 cheap helper rows and 62 excluded root
residues modulo L. This block pays four gates and four
products.

Every other block pays at least five gates. It pays at
least three products from the helpers of a ternary output
or from two charged outputs and a charged helper. Summing
the disjoint charges proves

$$
G\ge4m,\qquad P\ge3m,\qquad G+P\ge8m.
$$

For $G=4m+r$ with $0\le r\le m$, use the five-gate
construction on r blocks and the dual four-gate construction
on the rest. These [exact formulas](gfn_family_middle_balance.md#can-two-affine-stages-retain-three-low-products)
attain $P=4m-r$. The verifier checks them and the
three-stage alternative on all determining points.

The extra root exclusion is substantive. The synthetic
$w=q-K$ passes the old four-gate tests. It gives

$$
S=q(b-j-h)+(a-Kb)-q,\quad
D=q(b+j-h)+(-a-Kb).
$$

The four bracketed expressions are cheap. Two charged
gates then suffice at depth two with six gates in total.
This w fails the physical root condition $w^{2^{19}}=1$
in the field.

## Arbitrary depth with fixed wiring

Keep fixed the wiring, cheap shifts, signs and locations
of charged gates. Allow offsets and charged multipliers
to vary arbitrarily across settings. For each block require
the following variation, possibly witnessed by different
pairs of settings in each block.

1. At the same q there is an odd change in w.
2. Two fields differ by an odd multiple of $2^{19}$.

Cut each charged product, leaving its additive input
in place. With raw sources X, cut products g and outputs
Y, the homogeneous equations have fixed matrices

$$
g=\Lambda(A X+C g),\qquad Y=B X+U g.
$$

Here C is strictly lower triangular, and only the diagonal
matrix $\Lambda$ varies. Thus the rows of every difference
of output matrices belong to the fixed row module of A,
which has at most P generators over $\mathbb Z/R\mathbb Z$.

For each block the first variation gives a unit on b,
with all other coordinates zero. Subtract its multiples
from the two cross-field difference rows to remove their
b coordinates. On j and h the rows are now
$(-\Delta q,-\Delta q)$ and $(\Delta q,-\Delta q)$.
Adding and subtracting them and multiplying by $2^{11}$
isolates L on h and j respectively. Multiplying the
unit row by L gives the same on b. These are independent
order-two elements for all blocks since their supports
are disjoint. A finite abelian 2-group with P generators
has at most P independent elements of order two, by its
cyclic decomposition. Hence $P\ge3m$ at any depth.

The balanced construction attains this bound. The common
field requirement matters. With just one q, unlimited
cheap shifts and sums can implement the two fixed
multiplications by q from its binary expansion. Then
only $wb$ needs a varying multiplier per block, and
the odd-root differences alone prove $P\ge m$.

## Reproduction and scope

The [verifier](gfn_family_middle_parallel.py) compiles the
[original root emitter](gfn_family_middle_balance_bound.py)
and checks both mandatory fields on the same starts.
The last column gives the first offset from start = base
with opposite root parity at fixed q, in group order.
The second field supplies the cross-field change at
offset zero. Each group supplied all three order-two
axis witnesses.

| Base | Site | Positions per field | Depth-two exceptions at q | First parity changes |
| ---: | --- | ---: | ---: | --- |
| 512 | Forward 0 | 512 | 0 | 2 |
| 512 | Forward 2 | 2,048 | 0 | 1, 1, 1, 1 |
| 512 | Inverse 1 | 1,024 | 0 | 1, 1 |
| 8192 | Forward 0 | 8,192 | 0 | 1 |
| 8192 | Forward 2 | 32,768 | 0 | 2, 1, 3, 1 |
| 8192 | Inverse 1 | 16,384 | 0 | 2, 2 |

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
with sympy 1.14.0 added.

~~~sh
probe gfn_family_middle_parallel.py
~~~

The M4 run used 2.22 CPU / 2.42 wall seconds and
122,028,032 bytes peak RSS, including generation and
compilation. No GPU time. This closes product sharing for
independent blocks under the stated contracts. Lowering
other instructions at unrestricted depth, changing
quotients or coupling dependent stages needs a different
test. The counts describe affine gates, with no elapsed
or discovery-rate credit.
