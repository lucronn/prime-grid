# Two transform layers per pass on the M4

## Scope · December 23, 2026

The [paired implementation](gfn_family_four_sign_radix4.h)
starts from the All arm of the [folded square](gfn_family_four_sign_fused.md).
It evaluates adjacent layers in registers, canonicalizes the
forward outputs on their last write and normalizes the inverse
on its last join. Across eleven fields at $n=2^{21}$ this
removes **3,520 MiB of logical array reads and writes per
square** before counting short scale prefixes. The result
counts data-array visits in the loop structure. Cache hits,
register spills, twiddle traffic and elapsed time require
separate measurement.

## Pairing the same butterflies

Take $m=n/8$, with n a power of two from 64 through $2^{21}$.
For parent layer g and group $0\le j<g$, put $Q=n/(4g)$.
Load four NEON vectors $a,b,c,d$ spaced Q words apart
starting at $4Qj+i$ for $i=0,4,\ldots,Q-4$.
The parent splits $(a,c),(b,d)$ with root index $g+j$.
The two children then split $(a,b),(c,d)$ with indices
$2(g+j),2(g+j)+1$. Write the four results once.
The inverse joins the child pairs before the parent pairs.
For parent mirror index $w=2g-1-j$ the child mirrors are
$2w+1,2w$ in that order.

These pairs partition every input position. Each ordinary
butterfly uses the same centered sum or rotation as the
[four-lane arithmetic](gfn_family_four_sign_vector.md#an-exact-four-lane-butterfly-on-this-field-set).
Only the first inverse layer takes an unsigned sum of two
canonical words. The first pair performs this on both child
joins, then uses signed arithmetic on both parent joins.
If $\log_2 m$ is odd, the layer next to the degree-eight
terminal runs alone in both directions, including the
unsigned initial inverse join. For $n=64$ that layer has
four groups. The outer pair exists at every supported length.

### Pending scales

The parent counts start at one and increase by factors of
four. The first five fields use the [fold](gfn_family_four_sign_preweight.md)
with stop $s=\min(1024,m)$ and prefix length $L=n/s$.
At $g=1$ both layers are ordinary. Every pair with
$4\le g<s$ has $2g<s$ since $4g\le m$ and the largest
power of four below 1024 is 256. Consequently $Q\ge L$.

* For $i<L$ both child butterflies and the parent $(a,c)$
  receive their own adjusted roots. The $(b,d)$ parent
  begins at $Q+i\ge L$ and uses its ordinary root.
  At $g=4$ multiply a by its input scale before the parent
  split and by its output scale after the parent join.
* For $i\ge L$ or $g\ge s$ all four roots are ordinary.
  At an unpaired layer inside the fold, $s=m$ and $L=8$,
  so its full octet uses the adjusted roots.
* On the last six fields with nonzero weight the inverse
  carries a pending scale for the first octet of each
  group at $g\ge4$. Use the same positions with $L=8$
  throughout that inverse. At $g=4$ apply the quarter
  factor to a after the centered sum. All six forward
  transforms use ordinary roots.

The terminal receives canonical words in its original order
and runs the existing direct wrap and any folded correction.
The scalar and signed squares both call the existing parity
preparation and carry with the requested bit and trace.

## Normalizing inside the final join

Let $C$ and $T_w$ denote the [single-center operations](gfn_family_four_sign_single_center.md#arithmetic-contract),
$w$ the last mirror value and $\nu$ the plan normalization
including the field's recovery scale. With inputs a,c after
the child joins, the previous final pair of outputs before
conversion to positive representatives was

$$
T_\nu(C(a+c)),\qquad T_\nu(T_w(c-a)).
$$

Instead evaluate

$$
T_\nu(a+c),\qquad T_{\nu w\bmod q}(c-a).
$$

Both expressions are congruent to the original outputs
modulo q. All inputs to this last join have the same
construction as in the [tree certificate](gfn_family_four_sign_single_center.md#actual-tree-certificate).
It bounds both $|a+c|$ and $|c-a|$ strictly below $2^{31}$.
For every multiplier $0\le t<q$ the rounded quotient slope
error is at most $q/2$, giving
$|T_t(x)|\le q/2+(q/2)|x|/2^{31}<q$ on these inputs.
Adding q for a negative result thus gives exactly the same
canonical word, including with the new product twiddle.
Apply the identical argument to b,d.

This removes the rounded shift and multiply-subtract for
the sum, plus one three-instruction rotation per four-lane
last butterfly. At full length this is
$5\cdot11\cdot n/8=14,417,920$ vector arithmetic operations
by the previous counting convention. The final pair computes
one extra combined twiddle per field per square.

## Array accounting

One read and one write of $11n$ four-byte words costs
$88n$ logical bytes. For $k=\log_2 m$ there were $2k$
layers plus the two conversion passes. The paired loops use
$2\lceil k/2\rceil$ passes, with conversions on the edges.

| n | MiB per pass | Old passes | Paired passes | Old MiB | Paired MiB | Removed MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32,768 | 2.75 | 26 | 12 | 71.5 | 33 | 38.5 |
| 2,097,152 | 176 | 38 | 18 | 6,688 | 3,168 | 3,520 |

Of the full-length reduction, pairing accounts for 3,168 MiB
and the two conversions for 352 MiB. The old separate input
and output scale loops also touched $2\cdot5\cdot4L$ words
in each direction, an additional $320L$ bytes for reads and
writes together. This saves 10 KiB at the smaller length and
640 KiB at full length. If weighted, eliminating the separate
quarter-factor visits in the six fixed fields removes another
$6\cdot4\cdot8\cdot8=1,536$ logical bytes at either length.
The figures cover square transforms only. The two direct
checks also include products with different schedules.
