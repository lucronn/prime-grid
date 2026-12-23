# Carry and scalar projections on the 22 middle bits

## Protocol · 2026-12-20

Use the normalized signed quadratics and the two actual
[unary phases](prime_norm_half_lottery_cut.md). Allow any
split of the monomial shift. Test whether summing only a
subset of the 22 free middle bits before constructing either
list can save enough work to supply the coefficient.

* Predict a strict-comparison correction to the product
  of the two middle sums, including the high cyclic wrap.
  For every subset of the four toy middle positions, and
  every fixing of the remaining positions on both sides,
  check the exact matrix rank against elimination. Require
  that a fixed unequal bit can render some lower free
  bits irrelevant. Check the first-differing-bit formula
  on every pair, and the complement rule in the Hasse basis.
* Predict that summing **any** nonzero linear projection
  over the middle coordinates of either actual factor
  still requires over \(2^{156000000}\) entries if
  explicitly expanded. Include the adjacent high difference
  in the raw comparison. Test Lucas contraction before and
  after Pascal substitution on every subset of three bits
  and every nonzero binary functional on those bits. Check
  the isolated-row rank bound and allow repeated keys,
  negative shifts and collisions.
* Take original \((g,F,R)=(16384,1400,4)\),
  \((32768,1400,8)\) and \((65536,2800,8)\). For the
  first two origins \(1\bmod4\) protected at five in each
  panel, use a cubic field with the missing class two
  modulo seven. Take split shifts \(0,-1,1,G/2+3\)
  in the normalized cycle \(G=g/4\). Compare the raw
  projected comparison and the Hasse carry classes
  independently against positive norm counts, including
  every retained representation. Require false matches
  from ignoring the comparison and changed words from
  ignoring the high carry in the Hasse calculation.
* Use one timed low-priority process. Count support and
  pair bounds by exponent arithmetic only. No fitted
  predictors, production labels, accelerator or cloud work.

## Result

The 22 positions can be summed by a comparison with one
cyclic high carry. If the exterior coordinates are given
as ordered lists, a prefix sweep takes linear time in
the supplied list lengths. For a decomposition into
separate linear middle projections, the exact minimum
on unrestricted inputs is **\(2^{22}\) products**.
On the actual signed factors **every nonzero middle
projection** over a field component still has at least
\(2^{156496340}\) occupied high blocks, including after
Taylor expansion and clipping. This is a bound on
forming even one complete projected side. It leaves open
an implicit method finding only useful complementary
pairs.

## A carry that permits early stopping

Use the [normalized grid](prime_norm_half_lottery_cut.md).
Write \(k=166096420,\ G=g/4=2^{2k-32}\),
\(B=2^{d-4},\ R=2^{22},\ H=G/(BR)\),
\(w=G-1-(R-1)B\). The weighted raw inputs are
monomials \(y^x,y^v\), \(y=1+z\), at residues
\[
 x=c\,u(3u-1)/2+\sigma,\qquad
 v=c(8t^2+3t)+\tau,\qquad
 \sigma+\tau=w-ce'_0\bmod G .
\]
Keep the original signed arguments for the two phase
weights. Reflect the second **index** by \(v'=G-1-v\),
using canonical residues. This is bitwise complement.
Write
\[
 x=l+B(m+Rp),\qquad v'=l'+B(n+Rq).
\]
Lucas accepts a raw pair exactly if
\(x+v=w+iB\bmod G,\ 0\le i<R\), equivalently
\(v'-x=(R-1-i)B\bmod G\). Thus
\[
           l=l',\qquad q=p+[m>n]\bmod H .                 \tag{1}
\]
In particular a carry can take \(p=H-1\) to zero.
The low equality has no additional borrow.

Write \(X_{l,p}(m),Y_{l,q}(n)\) for the two lists
grouped by the displayed coordinates, with repeated
weights added in characteristic two. Fix \(l,p\), and
use \(X=X_{l,p}\), \(Y=Y_{l,p}\),
\(\Delta Y=Y_{l,p+1}+Y_{l,p}\) with a cyclic index.
The contribution is exactly
\[
    \left(\sum_m X(m)\right)\left(\sum_n Y(n)\right)
       +\sum_m X(m)\sum_{n<m}\Delta Y(n).                \tag{2}
\]
One sweep on the three sorted lists suffices. The
first term alone keeps invalid pairs and loses valid
ones. Alternatively, for every binary place \(j\)
and common prefix above it, multiply the sum of \(X\)
on the half with bit one by the sum of \(\Delta Y\)
on the half with bit zero. The highest differing bit
puts each strict pair into exactly one such product.
This uses \(1+\sum_{j=0}^{21}2^{21-j}=R\) products
per exterior group on unrestricted inputs. All sums
can be prepared by a binary tree in \(O(R)\) operations.

### Any subset of the free positions

Let \(S\) be the varied positions, the other positions
fixed to \(a,b\) in the two middle indices, with zeros
on \(S\). Put \(h=\operatorname{bits}(a\mathbin{\rm xor}b)\),
using zero for equal strings. Let \(s\) count varied
positions of index at least \(h\) and set \(L=2^s\).
All varied bits below \(h\) can be summed separately.
Indeed the highest fixed difference settles the comparison
whenever the varied higher parts agree. After contracting
the lower bits, the strict-comparison matrix has rank
\[
             L-[a\le b],
\]
and its complement has rank \(L-[a>b]\). These are
strict or inclusive triangular matrices with the indicated
diagonal, repeated along the removed bits. This gives an
exact saving in branches with a high fixed difference.

If the fixed positions agree and \(q=p\), the weak
comparison matrix has rank \(2^{|S|}\). Therefore that
many products of separate linear summaries are necessary
to work on arbitrary inputs in this branch. Taking all
22 positions proves optimality of (2) in that model.
The conclusion about projection dimension is unchanged
by an invertible Pascal transform independently on each
digit. Even allowing independent exterior transforms,
the raw weak comparison is recovered by restricting the
exterior vectors to fixed basis states. This rank bound
does not require arbitrary coefficients on the physical
quadratics to be attainable.

### The same sum in Hasse degrees

Now take *unreflected* Taylor indices
\(l+B(m+Rp),l'+B(n+Rq)\) and compare ordinary
degrees to \(w\). The low digits give \(l+l'=B-1\).
There are exactly two cases,
\[
\begin{array}{c|c|c}
 m& n & p+q\\ \hline
 0 &0 & H-1\\
 1\le m<R & R-m & H-2 .
\end{array}
\]
There is no cyclic wrap on these Taylor degrees. For
nonzero \(m\) the least set bit and all lower bits
are identical in \(m\) and \(R-m\), and all higher
bits are complementary. That gives 22 disjoint
classes plus the zero pair. In a given nonzero
class any varied higher bits still require matching
to their complements. Replacing the high target by
\(H-1\) in both cases loses the carry.

## What a projected side actually contains

Work over any one of the three degree-23 fields.
Each raw coefficient before collecting collisions is
nonzero by the phase rule. For any subset \(S\) of
the middle positions, contract with any fixed nonzero
field-valued row \(a(j_S)\), summing over the Taylor
indices in those positions. Lucas gives the raw
weight on the selected bits \(m_S\),
\[
                 b(m_S)=\sum_{j_S\subseteq m_S}a(j_S).
\]
The Boolean Pascal matrix is invertible, so some
raw \(m_S\) has nonzero weight. The remaining digits
undergo their own Pascal transforms. For instance,
summing over all selected Taylor indices retains just
the raw class with all those bits zero. The following
bound also holds for any nonzero direct raw projection.
The projection can be selected after the draw, but must
act by the same row on the exterior indices.

### Uniform supply for a surviving middle pattern

Fix any complete middle string extending the surviving
one. On each side the entire parameter block
\([-2^{k-18},2^{k-18})\) is inside the clip. In
particular \(8t^2+3t<G\) there and the first quadratic
is smaller still. The two integer quadratics are each
injective on the integers by factoring their differences.
Modulo \(B R\) the map \(t\mapsto8t^2+3t\) is a
permutation since the second difference factor is odd.
For \(u(3u-1)/2\), each residue has two preimages
modulo \(2BR\). Multiply the equation by two and lift
both roots modulo two using the odd derivative \(6u-1\).
These periods divide the block length \(2^{k-17}\)
by the [wheel size](prime_norm_prefix.md). The odd
dilation, any translation and optional reflection
permute the residues. Consequently the complete
middle string occurs **\(2^{k-39}\) times** in
this block on each side.

### Isolate low keys even after deleting bits

Use the [low and high pair bounds](prime_norm_half_lottery_hasse.md)
with \(D=2^{k+384}\) at the original degree scale
and \(D'=D/4\) on the normalized grid. In each
low key modulo \(D'\) erase all 22 middle bits,
even if only a subset is to be projected. Remove from
the counting argument all degrees sharing this key
with any other degree on the same side. To include
the adjacent high difference in (2), also discard
collisions with either neighboring high coordinate
modulo \(D'/(BR)\).

Such a pair has normalized shifted difference
\(\delta B\bmod D'\), \(|\delta|<2R\).
Upon multiplication by four this specifies a single
residue of the original degree difference modulo
\(D\) for each \(\delta\), because the dilation is
odd. For the triangular side the two subtracted ones
cancel. The earlier divisor bound on ordered
distinct pairs removes at most
\[
        2^{24}2^{270}g/D=2^{k-120}
\]
degrees. More than \(2^{k-40}\) of the fixed
middle pattern are therefore isolated against the
entire clipped side. Each gives a low row with
one nonzero high entry, even after summing the
chosen middle bits. For the adjacent high difference
the translated copy does not return to this row,
since \(D'>BR\) and the neighboring keys were
excluded. This handles the raw difference before
the Pascal transform.

### Rank after cancellation and the physical price

Let the high column now denote the quotient by
\(D'\). Coincident columns on the selected degrees
imply an original modular difference strictly smaller
than \(D\) in magnitude. The
[nineteenth-moment bound](prime_norm_half_lottery_hasse.md)
limits the ordered pair count including the diagonal
to \(2^{k+9600000}\), uniformly in the unit dilation.
By Cauchy–Schwarz there are more than
\[
       2^{2(k-40)-(k+9600000)}=2^{156496340}
\]
distinct high columns. Each is witnessed by a row
with only one entry, so this is a rank bound. Pascal
substitution in all remaining low and high digits
preserves rank. Restricting the Taylor degrees through
\(w\) can affect only the final high column since
\((R-1)B<D'\). This proves at least the displayed
number of occupied high blocks even after clipping.

For the full odd inverse, the [same slope event](prime_norm_half_lottery_hasse.md)
of exceptional probability below \(2^{-67}\)
allows replacing the pair bound by \(2^{160}D\).
On its complement the clipped bound becomes
\(2^{k-624}=2^{166095796}\). Both estimates are
simultaneous over all projections, shifts and both
sides, since the counts dominate the full enlarged
supports. There is no union charge over masks.

Even at one bit per occupied block and 320 decimal
GB/s, the uniform bound takes over \(2^{156496273}\)
years to transmit. The [65-bit budget](prime_norm_half_lottery_hasse.md)
of 16,184,124–17,707,258 seconds after input, setup,
proof and independent replay would allow less than
4.23 seconds per product even for only **one**
exterior group at \(R\) scalar products. The rank
count alone would permit that price. Forming a whole
projected side already exceeds the budget. No change
to the sampling law, proof, conditional .50385589
floor or [direct calendar](prime_near_precision.md)
is credited. The open case is to exploit both
quadratics together to locate compatible exterior
groups before building either list.

## Replay

Use [the script](prime_norm_half_lottery_middle.py)
with the [single-thread command](prime_norm_half_mix.md).
All 625 fixed-bit matrix checks agreed, with lower
bits removable on 194 panels. All 24 split choices
across 80 labels agreed with independent positive
counts in both bases. Ignoring comparison admitted
111 false pairs. There were 119 valid carry hits,
including one cyclic high wrap. Omitting the
correction changed 23 raw words and 22 Hasse words.
All 620 subset contractions agreed, with 947 counted
isolated high-block witnesses. The first and only
run used .53 M4 user and .06 system seconds, .73
wall and 55,312,384 bytes peak RSS. The controls
test exact identities. They give no fitted prevalence
estimate or independent target-scale validation.
