# Moving the correction inside the two direct checks

## Protocol · December 23, 2026

Compare the [independent direct rows](gfn_family_four_sign_rows.md)
with exactly the same equations evaluated using resident products.
Keep the seed, one immutable sequence of interiors and the entire
intended chunk schedule. Each row receives its own mutable state.
Retain trusted zero rejection, equality, publication and replay.

* Divide each correction by its row exponent. Feed the quotient
  into the online accumulation with the existing square and
  optional triple. Also move a high seed bit into this accumulator.
  Try moving part of the remainder into the cache of repeated
  ones. Use no inversions of samples or groups of intervals.
* Price full mixed spans of $2^{20}$ steps with the original
  1,584 spacing and the [wider 2,442 control](gfn_family_intervals.md).
  Retune both reference caches. Count regular products including
  every separate multiplication by three. Give the old reference
  the same resident product. Compare with a positive-monomial
  operation floor and disclose the remaining price assumptions.
* Test against direct powers on existing small noncyclic quotients,
  saturated, empty and random chunks, arbitrary samples and nonunits.
  Check small cache exponents and the exceptional digits separately.
  Require equality of the full right sides and lower worst-case
  prices at both widths. One low-priority CPU thread only.

## Result

The [schedule replay](gfn_family_four_sign_schedule.py)
reduces the mixed verification allowance from 57.710212 to
**52.517340 seconds** at spacing 1,584, or **8.99819%**.
The equations and their two-fault scope hold verbatim. At the
same square price for the primary power, those 5.192872 seconds
would save **0.07136%** across the primary and its checks.
These figures use historical arithmetic prices. Signed general
products, coefficient ranges, protected streaming and device
throughput need separate validation.

## Resident arithmetic

For $D=UJ^{-1}(1+S)^k$ write $[x]=Dx$ in the signed quotient.
The [resident step](gfn_family_four_sign_resident.md) multiplies
the raw product by $(S-1)^k$, then carries with factor $J/U$.
This gives
$$
[x]\star[y]=D^{-1}[x][y]=[xy].
$$
Use this product everywhere, including the independent cache
construction in each row. The scaled identity is $[1]$ and
the constant three is $[3]$. The same projection can attach
the optional factor three on a square. Equalities in this
note use the underlying values, with every intermediate stored
in this representation. The two $D^{e_j}$ corrections of the
[ordinary-product calculation](gfn_family_four_sign_rows.md)
disappear. The comparison below gives this change to both arms.
Neither arm receives a saving for skipped conversions.

## Moving the long correction

Use the [direct comparison](gfn_discovery.md#two-intact-equations-or-one-good-equation)
for each $j=0,1$. Assume $1\le a<B$ and $1\le n<B-1$.
The fixed intended chunks are available before the samples.
For each row compute separately
$$
p=2^B-2^j,\qquad h=a+jn,\qquad C=\sum_{i=1}^{n+1} c_i 2^{j(n+1-i)}
      =pQ+R,\qquad 0\le R<p.
$$
The desired right side is $J_j^p X_0^{2^h}3^C$, where
$J_j=\prod_{i=1}^n X_i^{2^{j(n-i)}}$.
Start by folding $3^Q$ into the accumulation of $J_j$.

* For $j=0$, build $3^Q$ by binary squaring and optional
  tripling starting at three when $Q>0$. Attach it with
  one regular product. The quotient is at most n because
  the first chunk is short.
* For $j=1$, write $Q=q2^{n-1}+z$ with $0\le z<2^{n-1}$.
  Start at $3^q X_1$ and feed the $n-1$ bits of z from high
  to low into the existing Horner squares, multiplying by
  each following sample after its square. The all-ones bound
  $(2^a-1)2^n+(2^B-1)(2^n-1)<p2^{n+1}$ gives $q\le3$.
  Initializing this factor costs at most one square and
  one regular product.

When $h\ge B$, necessarily $j=1$. Also insert one copy of
$X_0$ with sample $i=B-a$ at the cost of a regular product.
Its weight is $2^{n-i}=2^{h-B}$. Replace the seed shift
in the final scan by $h'=h-B+1$, since
$$
2^h=(2^B-2)2^{h-B}+2^{h-B+1}.
$$
Otherwise take $h'=h$. Call the resulting accumulator A.
The right side is exactly
$$
A^p X_0^{2^{h'}}3^R .
$$
This is already enough for the clean-cache option. It
takes one pass over the interior samples and no access
to another row's intermediate values. Both high powers
have been moved by integer exponent addition, so the
identity also holds on zeros and nonunits.

## Moving the remaining bits into the cached power

For run length $\ell$ write $B-j=m\ell+t$ with
$0\le t<\ell$. Define
$$
G=\sum_{i=1}^m2^{B-i\ell},\qquad
p=(2^\ell-1)G+2^j(2^t-1).
$$
Divide $R=yG+r$ with $0\le r<G$. Since $G\ge2^{B-\ell}$
and $R<2^B$, we have $y<2^\ell$. Build one cache
$$
F(\ell,y)=A^{2^\ell-1}3^y.
$$
Inject it at each of the m shifts in G, and inject A at
the last t positions $j,\ldots,j+t-1$. Include the seed
at $h'$ and the binary bits of r in the joint scan. As
$G<2^{B-\ell+1}$ the leading bit of r lies at most at
the first cache injection. The clean option uses $y=0$,
$r=R$ instead.

To build F, at length one optionally multiply A by three.
For odd length above one square the preceding length
with correction $\lfloor y/2\rfloor$, optionally triple
by the final bit and multiply by A. For $\ell=2b$ use
$$
y=(2^b+1)v+d,\quad 0\le d\le2^b,\qquad
F(2b,y)=F(b,v)^{2^b}3^d F(b,v).
$$
Feed d through the b squares. For the exceptional
$d=2^b$, feed b ones and append a full product by three.
This uses $\ell-1$ squares. The clean binary construction
uses $\lfloor\log_2\ell\rfloor+\operatorname{popcount}(\ell)-1$
ordinary products. Charge up to $\lfloor\log_2\ell\rfloor+1$
more, one per doubling and one at length one. In the joint
scan charge one product for every injected factor except
a possible first copy. Reserve a product for that copy
if a correction bit could be leading. The leading factor
must be included even when the top correction bit is zero.

## Price and limit

Use [archived prices](gfn_discovery.md#pricing) of 6.885231 ms
per square with optional triple and 11.020750 ms per general
product. The common allowance includes one spare product,
$n+2$ conversions at .917122 ms, three comparisons at
.803926 ms and ten seconds per span. All quoted counts include
the spare. Search every cache length separately for each row
using worst-case bounds. A shorter correction can cost less.

| B | Option | Runs | Squares | Products | Seconds | Saved | Ratio |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1,584 | Reference | 48, 51 | 4,595 | 1,403 | 57.710212 | | |
| 1,584 | Fold Q and seed | 48, 51 | 3,933 | 1,406 | 53.185252 | 7.84083% | 1.08508× |
| 1,584 | Also fold cache | 48, 226 | 3,852 | 1,396 | 52.517340 | 8.99819% | 1.09888× |
| 1,584 | Floor with common charges | | 3,828 | 1,323 | 51.547580 | | |
| 2,442 | Reference | 66, 61 | 5,873 | 953 | 61.337428 | | |
| 2,442 | Fold Q and seed | 66, 61 | 5,443 | 955 | 58.398820 | 4.79089% | 1.05032× |
| 2,442 | Also fold cache | 814, 488 | 5,318 | 915 | 57.097336 | 6.91273% | 1.07426× |
| 2,442 | Floor with common charges | | 5,312 | 859 | 56.438863 | | |

For the floor suppose each independent row computes the
specified formal monomial using copies, products and squares
with arbitrary constant factors. Start the $n+1$ variables
in distinct connected components. Merge components when a
product first connects them. Every nonconstant register
then has its support in one component. The final monomial
needs all variables, so at least n ordinary products merge
components. Such a product cannot raise the largest individual
exponent seen so far since the inputs have disjoint supports.
Each other nonlinear gate can at most double that maximum.
The first interior requires exponents $2^B-1$
and $(2^B-2)2^{n-1}$, needing at least B and $B+n-1$
other gates. Thus price at least $2n$ ordinary products and
$2B+n-1$ more gates at the lower square tariff, then add
the same fixed allowances. This floor concerns separate
formal monomial computations, excluding ring-specific
identities and changes to the two equations.

At 1,584 an extra 5.192872 seconds of preparation, memory
or verification per span consumes the difference. At 2,442
the margin is 4.240092 seconds. The actual verifier still
needs protected computation of the intended correction,
a valid product representation under its range rules,
independent mutable storage and exact equality and zero tests.
The prior certificate, proof, timing and reliability questions
remain relevant to any campaign estimate.

## Replay

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_schedule.py
~~~

The [replay](gfn_family_four_sign_schedule.py) passed 2,730
exact exponent-vector checks at $B=7$, including first and
last seed insertion. For each prior reduced noncyclic quotient
it checked every correction for cache lengths one through
eight. All 1,530 cache values agreed. Both full interval
geometries used empty, saturated, random and random with
a deliberately nonunit sample on each quotient. The 96 right
sides agreed with separate quadratic powers, within operation
budgets. The arithmetic model explicitly multiplies by the
known inverse scale after a product to simulate the resident
primitive. The price counts a single integrated resident
operation. One low-priority M4 thread used 1.47 CPU / 1.48
wall seconds, peak RSS 79,085,568 bytes.

## Resident test

The [streaming run](gfn_family_four_sign_vector.md#one-million-consecutive-steps-and-two-verification-rows)
implemented both schedules with actual resident products,
including the low-bit convolution. It used 3,850 squares
and 1,382 products for the revised checks on the selected
mixed exponent, without the spare. The two-operand
[range analysis](gfn_family_four_sign_product_bound.md)
covers correctly aligned fixed schedules. All symbolic
and small-quotient checks repeated in 1.56 CPU / 1.57
wall seconds. Device pricing remains open.
