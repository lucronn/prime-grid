# Parity of whole radial classes in the signed Gaussian box

## Protocol · December 20, 2026

The [adaptive walk](prime_norm_window_wheel_quarticboxfloor.md)
charges a visit to every modular hit. Test an aggregate
that bypasses this charge. Use \(X=2^a,\ R=X^2,\ D=R/2\)
and signed \(x=1+8h,\ y=4w\) in the padded box
\(-D/2\le h<D/2,\ 1\le w\le D\). Write
\(A(h)=h+4h^2\). Count, modulo two, all points with
\(A(h)+w^2=b+Mn\), \(0\le b<M\) for a dyadic
\(16\le M\le D\). For \(M=R/16,b=0\) the requested
indices are \(n=R+tX+v\), with the usual signed panel.
Use the [earlier mixed differences](prime_norm_window_mixedsteps.md)
as a control for the two unequal coordinate maps here.

* Predict that the first \(5D/M-1\) binary binomial
  moments vanish simultaneously, with the next moment
  a four-bit function of \(b\). Prove the identity for
  any dyadic \(D\ge32\) and test all residues, retaining
  odd and even positions equally. Compare direct point
  counts, cyclic reductions and the bit formula. Include
  the exceptional \(D=16\) and an off-by-one change of
  horizontal origin. Check whether the leading digit
  extends to an exact, smaller calculation for many
  further moments. Reject on a single incorrect parity.
* The prime-researcher agent predicts exact multiplicity
  39 at one for the physical section, and 19 for the
  half-sized box. Test both for \(a=4,\ldots,9\), using
  a second implementation at the larger heights. Verify
  that padding recovers all actual endpoint terms from
  the [joint enumeration](prime_norm_window_wheel_quarticjointbox.md)
  at eight and nine. Recheck the agent's clipping losses
  at heights 8 through 12 independently. Force omissions
  on both coordinate axes.
* Test the exact cyclic shift rank after every nonempty
  binary mask on the 633 rows, including the best possible
  rank under a sparsity budget. Use an independent binary
  elimination for all multiplicity thresholds on the
  signed panel, brute force on short polynomials and
  direct matrix rank on the smallest periods. Test the
  claimed extremizers under both sign conventions.
  Separate a degree bound on an entire sequence from the
  price of one target coefficient. Give calendar credit
  only to a full acquisition method.

One low-priority M4 thread for the integer checks. Use no
training, target expansion, GPU or cloud.

### Extra controls before running

For dyadic \(16\le H\le D/4\) test a contraction of
both factors after removing their powers of \(z=1+q\).
Predict that the first \(H+1\) coefficients are
independent of \(D\). Obtain them from the quotients
of \(A(k)\) by \(H\) and of \(k(k+1)/2\) by \(H/8\).
Try omitting the alternating correction in the second
quotient. Also measure a single rotation of all signed
targets toward the top of the period. Check which high
moments still have to be acquired under Lucas inversion.

### Follow-up after the first attempts

The shifted-box control initially exceeded the array
by moving past the end of a period. Wrap it cyclically.
At \(D=16\) the predicted failure of the leading formula
did not occur. Check the two eighth-order corrections
that may cancel there. At odd \(a\) the largest actual
index is one below the formal end of the band. Using
that actual index gave 1,500 high moments instead of
the agent's 957. Compare both rotations. For \(a\ge9\)
try a sharp minimum over **all** common cyclic rotations.
Project deficits to their low nine bits and group the
two signs and possible carries separately. Use a union
lower bound requiring an extra copy for each distinct
nonzero upper word. Check all 512 origins of the low
part and verify any extremizer on actual signed rows.
Count the union for individual rows, including the cost
of the required moments even if an XOR happens to cancel.

### Extension before the affine check

For any odd multiplier and shift of the radial index
try to show that the best common support is attained
with multiplier \(1\) or \(-1\). A union of at most
957 deficits and their binary subsets leaves at least
150 actual deficits below 512 by the 474 distinct low
words. Use a short difference inside one sign, a gap
in a signed expansion of the multiplier, and reduction
to the quarter-period. Test the other orientation over
all 512 low shifts, the gap constants, and all short
differences and endpoint capacities. Verify the optimum
against independent full cyclic inversion on the two
small panels. The affine assertion is for physical
heights only.

## Which groups can be counted for free?

Let \(C_b(Z)\) record the point parities at successive
\(n\) in the protocol. Use the binary field throughout.
Write \(m_j(C)=[u^j]C(1+u)\), the XOR of the entries
whose index contains all set bits of \(j\). Then
\[
 m_j(C_b)=0\quad(j<5D/M-1),\qquad
 m_{5D/M-1}(C_b)=[b\bmod16\in\{0,2,4,9,11,13,14,15\}].
\]
This holds for every allowed \(D,M,b\), including \(D=16\).
It takes only four low bits of the address to compute the
displayed digit after specifying the scale. It counts the
whole rectangle even when the number of modular hits is
exponential in the input length.

At the physical address \(b=0,M=R/16\) the first nonzero
moment is 39. For each \(a\ge8\) every requested
\(N=R^2+tX^3+vR+1\) is positive and below \(4R^2\).
Every positive representation with odd first coordinate
has even coordinate divisible by four and a unique sign
on the odd one making it one modulo eight. Thus the
coefficient at \(n=R+tX+v\) is exactly the ordinary
[Gaussian parity](prime_norm_window_wheel_quarticgaussian.md).
The larger radii in this array may be clipped. The array
fits in \(Q=2D^2/M=8R\) positions since
\(0\le A(h)+w^2<2D^2\). A half-sized box has leading
moment 19 but can clip the targets themselves.

### Derivation and a contraction to small inputs

Write \(q=1+z\),
\(L_D=\sum_h q^{A(h)}\) and \(W_D=\sum_{w=1}^D q^{w^2}\).
For a permutation of all residues modulo a dyadic \(P\)
the sum of the corresponding powers is \(z^{P-1}\)
modulo \(z^P\). Through degree \(2P-1\) the correction
is \(z^P\) times the polynomial of quotient parities
at those residues, since \(q^P=1+z^P\).
The difference quotient of \(A\) is odd, so \(L_D\)
starts at \(D-1\).

Here is the sign calculation used for the corrections.
For \(J\) a multiple of four and a power of two,
\(f(i)=e+r i+c i^2\) with \(r\) odd and \(c\) even
permutes residues. On \(-J/2\le i<J/2\) the sum of
the integer quotients by \(J\) is
\[
 e-r/2+c(J^2+2)/12-(J-1)/2
 \equiv e+(r-1)/2+c/2\pmod2 .
\]
The formula follows by subtracting the sum of the
least residues before dividing. It holds for negative
quotients as well.

For dyadic \(16\le H\le D/4\), the following two
contractions are modulo \(z^{H+1}\). The first is
\[
 \frac{L_D}{z^{D-1}} =
 1+z\sum_{k=0}^{H-1}
        \left\lfloor A(k)/H\right\rfloor q^{A(k)\bmod H}.
\]
Indeed reduce the correction polynomial modulo
\(z^H=q^H+1\). On each \(h=k+Hi\) the normalized
energy after removing the residue and dividing by
\(H\) has \(r=1+8k,c=4H\). The two extra terms in
the sign formula vanish with \(J=D/H\).

For \(K=H/8,\ T(i)=i(i+1)/2\), the second is
\[
 \frac{W_D}{z^{4D-8}} =
 q\left(1+z^8 \sum_{j=0}^{K-1}
     \left(\left\lfloor T(j)/K\right\rfloor+j\right)
                          q^{8(T(j)\bmod K)}\right).
\]
Odd \(w=2i+1\) give \(1+8T(i)\). The triangular
numbers on \(0\le i<P\) permute the residues modulo
any dyadic \(P\). For a collision the even member of
\(i-i',i+i'+1\) would have to be divisible by \(2P\).
Take \(P=D/2\). For the quotient correction group
\(i=j,-1-j\bmod 2K\) using \(0\le j<K\).
By \(T(-1-i)=T(i)\) these combine into
\(i=j+2K\ell,\ -J/2\le\ell<J/2,\ J=P/K\).
After removing the residue and dividing by \(K\),
the quadratic has \(r=2j+1,c=2K\), giving exactly
the alternating correction. The even terms of \(W_D\)
are \(W_{D/2}^4\). The orders at \(D=1,2,4,8,16\)
are \(0,1,4,16,56\) directly. Induction gives order
\(4D-8\) from 16 onward, with the even contribution
beginning at \(8D-32\) for \(D\ge32\). It does not
enter the displayed contraction.

Thus, after the known initial zeros, the next \(H+1\)
binary coefficients of the product come from two
lists of lengths \(H,H/8\) independently of \(D\).
A binary Pascal transform takes \(O(H\log H)\) XORs
and ordinary polynomial multiplication suffices for
their product. This permits small extra moment queries
when \(M\) is small. For the leading result use just
nine digits. At \(D\ge32\) the first contraction
at \(H=8\) gives \(1+z^3+z^4\), from \(k=5,7\).
The triangular quotient sum at \(P=D/2\) equals
\((P-1)(P-2)/6\), odd. This gives \(1+z+z^8\)
in the second factor. At \(D=16\) both eighth digits
toggle, by direct computation. They cancel in
\[
 L_DW_D=z^{5D-9}
        (1+z+z^3+z^5+z^8+O(z^9)).
\]

In \(L_DW_D=\sum_b q^b C_b(q^M)\), the block of
\(M\) coefficients starting at \(z^{jM}\) is precisely
\(\sum_b q^b m_j(C_b)\) expanded in \(z\).
Converting the first occupied block back to \(q\)
uses the five powers \(z^{M-1-k}\) for
\(k=8,7,5,3,0\). Lucas gives coefficient one at \(b\)
exactly when \(b\) and \(k\) have disjoint bits.
Their XOR gives the asserted four-bit test.
The prime-researcher agent derived the initial
physical order, including the triangular quotient
and the eighth digit. The block argument extends that
calculation to every low class and the longer prefix.

## How many moments identify the signed targets?

For the physical section let \(C=C_0\) and let
\(\nu\) denote order at \(Z=1\). In
\(\mathbf F_2[Z]/(Z^Q-1)=\mathbf F_2[u]/(u^Q)\),
\(u=Z+1\), the cyclic translates of \(C\) span
the ideal \((u^{39})\), since the remaining factor
is a unit. Thus the moments numbered 39 through
\(Q-1\) are independent linear coordinates on this
span. A fixed linear identity valid on all the
translates holds on the entire span. This is a
translation-wide requirement. An isolated input can
have additional structure.

For a nonempty binary mask \(W\) supported on the
633 requested positions, the cyclic response has rank
\(Q-39-\nu(W)\) because reversing a polynomial
preserves its order. The highest moment needed by
the corresponding linear functional is exactly
\(Q-1-\nu(W)\). In fact the coefficient of moment
\(Q-1-k\) in its inverse Pascal expansion is
\[
 \sum_i W_i\binom{Q-1-k}{i}
   =\sum_i W_i\binom{Q-1-i}{k}
   =[u^k](1+u)^{Q-1}W((1+u)^{-1})
   \quad\text{in }\mathbf F_2 .
\]
These moments are all far above 39 at the leading
edge of the inverse expansion.

The agent's sharp bound is \(\nu(W)\le2X+159\).
Remove a common monomial and write
\(W=P_-+Z^{2X}P_+\), where the two polynomials
use exponents \(v+239\) through 478. If they differ,
the order is that of \(P_-+P_+\), at most 478.
If they agree the common polynomial is \(B(Z^3)\),
because only \(v=1\bmod3\) permits both signs.
It has \(\deg B\le159\), with index 79 missing.
The order is \(2X+\nu(B)\), and \(B=(1+Z)^{159}\)
avoids 79. The minimum possible rank therefore equals
\(8R-2X-198\). Odd masks give \(8R-39\).

For a binary polynomial of exact order \(j\) the
number of terms is at least \(2^{\operatorname{popcount}(j)}\).
Split its padded coefficient list into equal dyadic
halves. If the halves differ, folding by XOR preserves
the order and cannot increase the weight. Otherwise
the order loses one high bit and the weight halves.
Induction proves the bound. Under a weight limit
\(2^k\) the maximal orders for unequal blocks are
\(0,256,384,448,464,472,476,478\) for \(k=0,\ldots,7\),
then 478. For equal blocks with limit \(2^{k+1}\)
the additions to \(2X\) are \(0,128,144,152,156,158,159\),
then 159. Take the largest high bits of the respective
degree limit. The corresponding powers of \(1+Z\)
attain the limits. In the unequal case each occupied
index can be assigned to one legal sign because the
five excluded indices all have the missing bit 32.
The equal case uses the powers of \(1+Z^3\) twice.

### An exact optimum over all affine reorderings

For a target at index \(i\) define its deficit
\(d=Q-1-i\). The moments in its inverse expansion
are exactly \(Q-1-j\) for binary subsets \(j\) of \(d\).
For the **individual** 633 answers minimize the size
of the union of those subsets over a common arbitrary
affine permutation of indices, with an odd multiplier.
The exact minima at every physical exponent are
**953 at even \(a\) and 955 at odd \(a\)**.
These are also the counts if the zero moments below
39 are free. Indeed if a subset \(j\ge Q-39\) occurs,
it has at least \(\log_2 Q-6\) set bits, forcing at
least \(Q/64-39\) paid moments. Odd index scaling
preserves order 39 and sends the set of cyclic shifts
to the set of shifts of the permuted array.

Here are the finite reduction and certificate.
A shift placing the formal end of the band at \(Q-1\)
gives deficits \(239-v+(1-t)X\). For reversal use
\(239+v+(1+t)X\). Their 9-bit parts are at most 478
and the \(2X\) bit is separate, so the union sizes
are obtainable on a tiny panel. The indicated shifts
give a cost at most 957 in either orientation.

* Assume a competing union has size at most 957.
  There are 474 distinct residues modulo 512 among
  the deficits because the multiplier is odd. Clearing
  every high bit puts all these residues in the union.
  Therefore at least \(633-(957-474)=150\) actual
  deficits are below 512. Two among at least 75
  such positions in one sign have difference in \(v\)
  of \(1\le r\le6\), since \(74\cdot7>478\).
  For the multiplier \(k\) of \(v\) in the deficits
  this gives \(rk=c\bmod Q,\ |c|\le511\).
* Each deficit has at most nine set bits. Take two
  adjacent multipliers in one sign anywhere on the
  panel. Their difference represents \(k\) modulo
  \(Q\) as a signed sum at at most 18 distinct binary
  positions. Among the 19 four-bit blocks starting at
  \(10,14,\ldots,82\) one is empty. If that block
  starts at \(j\), the sum \(b'\) below the block has
  magnitude less than \(2^j\). Then \(rb'-c\) is
  divisible by \(2^{j+4}\) and has smaller magnitude.
  Thus \(b'=c/r\) and \(k=b'\bmod Q/4\) because
  \(\gcd(r,Q)\le4\). In particular \(b'\) is odd.
* Project the deficits to the quarter-period. This
  cannot increase the subset union. Two signs cannot
  both have low hits because the magnitude of their
  difference before wrapping is between \(2X-478\)
  and \(511(2X+478)<Q/4-511\). Thus one sign has
  all 150 low hits. Their span in \(v\) is at least
  223 by the gate. Even within that sign there is
  no wrap in a difference of low hits, so
  \(223|b'|\le511\). Only \(b'=\pm1\) remains.
* In each orientation write \(j=239\mp v\) and let
  the sign blocks have additional offsets 0 and
  \(2X\). For each shift \(s=0,\ldots,511\) of the
  low nine bits, separate each block by whether
  \(s+j\) carries past 511. Let \(G_i\), \(0\le i<4\),
  be the four resulting sets closed under clearing
  low bits. Their upper words are
  \(h,h+1,h+J,h+J+1\bmod Q/2048\), with
  \(J=2X/512\). They are distinct. If either of the
  last two is zero, each first-block upper word
  has at least \(a\) set bits since it lies among
  \(-J-1,-J,-J+1\) modulo \(Q/2048\). This already
  violates the budget. The zero upper word must
  include the whole union of the \(G_i\), and every
  nonzero word costs at least its own group. Thus
  a lower bound is
  \[
   \left|\bigcup_i G_i\right|+\sum_i |G_i|
                       -\max(|G_0|,|G_1|).
  \]
  The minimum over all 512 shifts is attained with
  \(s=h=0\) in all four cases. At that shift the
  two carry groups are empty.

| Exponent | Forward | Reversed |
|---|---:|---:|
| Even | 953 | 957 |
| Odd | 957 | 955 |

A separate prime-researcher audit used the actual
subsets at \(2X=1024\) after ruling out negative
origins. It reproduced all four extrema. Using the
largest occupied index instead of the formal band
end at odd \(a=9\) cost 1,500 moments in the forward
direction. The single missing endpoint matters.

These are exact acquisition requirements for linear
inversion over all translates with raw moments in
one common ordering. For each chosen optimal ordering,
the high moments themselves are XORs of the radial
entries with deficits contained in the same subset
union. Inverting the triangle recovers all those
entries. This rearrangement offers no efficient source
of the high moments.

## Replay and price

The [controls](prime_norm_window_wheel_quarticradial.py)
checked 1,920 leading bits, 25,680 individual moments
and 128 direct matrix ranks. Dropping the alternating
correction lost 117 digits in the small contractions.
Moving the horizontal origin by one changed 240
leading bits. The two exceptional eighth digits at
16 cancelled. The half-sized box changed respectively
37, 31, 11, 17 and seven physical-row parities at
heights 8 through 12. The padded calculation at eight
and nine reproduced 677 and 657 terminal pairs, 105
and 87 ordinary marks and 93 and 73 FLINT primes.
Ordinary parity still admits composites. The direct
Pascal matrices on the two panels had ranks 632 and
633 immediately before and at inclusion of the last
independent mask digit. All 65,535 nonzero 16-bit
words passed the weight test.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticradial.py
~~~

Eight M4 invocations used 3.20 CPU and 3.63 wall
seconds, peak RSS 103,202,816 bytes. This includes
the wrap mistake, the failed prediction at 16 and
an intermediate carry-group implementation that
shifted a packed bit set by nine instead of 512.
The corrected counts matched independent enumeration.
Agent arithmetic was separate and unmetered. No
GPU, cloud or physical prime decision. The exact
prefix identities supply no high-moment acquisition
price or enrichment. Keep the [T4 and M4 estimate](prime_norm_window_wheel_quarticshears.md)
of 263,653.84 years at .500090532 including proof
and replay. Next try enlarging the interval on which
one integer-valued polynomial recovers all exact
points by using the local norm constraints at every
small prime before the real reduction.
