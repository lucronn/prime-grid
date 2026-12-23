# Whole-level alias parity with the three signed rows

## Protocol · 2026-12-19

Test whether the [natural 45-bit weights](prime_norm_half_quotient.md)
force cancellation of a full dyadic alias level for every
translation of the three starts together. Allow only the
low residues of the actual fixed wheel. Also compare with
all unrestricted translations. Retain a common stride and
separate the two B origins, including equal origins.

* Predict the signed-box polynomial has order \(U+V-2\)
  at one in characteristic two, for coordinate lengths
  \(U=2^{k-2}, V=2^{k-3}\). Predict that after restricting
  to a single odd residue modulo \(M\mid V\) and dividing
  the exponent by \(M\), this becomes \((U+V)/M-1\).
  Check the next coefficient of both permutation sums.
  Compare with the even residues and a translated box.
* Test all dyadic precisions through \(k+1\) on signed
  rectangles at \(k=6,\ldots,12\). At \(k-1\) check
  exact alternation after \(V/M\) further shifts in each
  odd slice. Compare single-point counts and cyclic
  addition of polynomials in independent coordinates.
* Predict the weight order, the cancellation between the
  B rows, and the surviving coefficient of the field cube
  at every common stride. Test widths 4, 8, 16 at several
  starts, including repeated residues, odd and even step
  multipliers and vanishing steps modulo the period.
  Check all component orders, the relative-anchor rank
  when the slots are distinct at a short precision, and
  the exact 45-bit basis at the physical width. Require
  counterexamples to forgetting the field cross term
  and treating a B row in isolation as the whole B sum.
* Reject a predicted equality on one mismatch. Compare
  a selector given every resulting alias level up to a
  cutoff with the stronger selector given all corresponding
  raw anchor bits and the entire stride. Reuse the
  [fixed-wheel bound](prime_norm_half_preselect.md)
  and charge the primary proof and independent replay.
  These are exact parity and information tests. There are
  no learned parameters or sampled prime frequencies.

### Additional rank prediction after the single-level run

Use \(k=9,10,11\), the slices at \(M=4,4,8\), and
three successive levels starting at \(k-1\). When all
tagged slots are distinct modulo \(V/M\), predict that
the joint rank is three times the tag rank. Require
that every later word differs somewhere from every
repetition of an earlier one. Also append an all-one
column and require one additional rank. Compare with
discarding all but the last level.

## Result

Write \(k=166096420,\ U=2^{k-2},\ V=2^{k-3}\).
For the [fixed TF25 rows](prime_norm_prefix.md), let
\(M=2^{d-4}\) divide the normalized common stride \(D\).
All normalized targets \(A=(N-31)/32\) have residue
\(c=M/2-1\bmod M\). This follows from \(N+1\) being an
odd multiple of \(2^d\). Put \(n=2^{22}\) and
\(\delta=2^{v_2(D)}\). At precision \(m\), count **all**
points of the signed box satisfying
\(G(r)+H(s)=A\bmod 2^m\), combining their tags by XOR.

For fixed relative starts and stride, that 45-bit word
vanishes at **every** common translation by multiples
of \(M\) precisely when
\[
           2^m\le U+V-M+(n/4-1)\delta .                     \tag{1}
\]
The quantifier covers a complete translation period.
With unrestricted low residues replace \(M\) in the
subtraction by two. The translations required by (1)
are available on the actual anchor words through
\(m=k+d+396\), by the odd part of the wheel step.

In particular all levels through \(k-2\) vanish. The
first nonzero table occurs at **\(k-1\)** unless the
slope multiplier is divisible by \(2^{k-d-18}\), an
event of probability \(2^{-(k-d-18)}\). This uses
\(D=MW\Delta\) with \(W\) odd and \(\Delta\) uniform
on an interval of length \(2^{k+368}\). At \(k-1\)
every individual slot's alias parity is exactly fair.
The mixed word has a shorter period.

Except on a draw of probability below \(2^{-65}\), every
level from \(k-1\) through the last available complete
period contributes **45 more linearly independent bits
as functions of the common translation**. The same holds
on the formal cyclic domain at larger exponents. No
fixed combination of the earlier tables, even nonlinear,
can uniformly recover a bit at a later level. This is a
function-space rank and period statement. It gives no
entropy estimate for the distribution of the 45 bits.

## First two terms of the signed box

For \(Q=2^m\), work in
\(\mathbb F_2[X]/(X^Q-1)=\mathbb F_2[t]/t^Q\), \(t=1+X\).
An order at least \(Q\) is zero in this ring. The
unreduced box polynomial is
\[
 B(X)=\sum_{-U/2\le r<U/2}X^{G(r)}
        \sum_{-V/2\le s<V/2}X^{H(s)},\qquad
 G(r)=2r^2+r,\quad H(s)=24s^2+9s .
\]
The two sums permute their residues modulo their
respective lengths by odd difference quotients. At
length \(L\), the first term is \(t^{L-1}\), since
\(\sum_{j<L}X^j=t^{L-1}\). The coefficient of \(t^L\)
is the parity of the sum of the quotients on division
of the exponents by \(L\), by \(X^L=1+t^L\).
Subtracting the sum of the residues before dividing
gives respectively
\[
   \frac{(U-1)(U-2)}6\equiv1\bmod2,\qquad
   2V^2-V/2\equiv0\bmod2.
\]
Hence \(B=t^{U+V-2}(1+t+O(t^2))\). Moving the signed
first interval by one flips the first carry, because
the new endpoint minus the old endpoint in \(G\)
is an odd multiple of \(U\).

For any power of two \(2\le M\mid V\), write
\[
 B(X)=\sum_{j=0}^{M-1}X^j B_j(X^M),\qquad
 v=V/M,\qquad L=3v-1.
\]
Expansion in \(1+X^M=t^M\) isolates consecutive blocks
of \(M\) powers of \(t\). In each block the prefix
\(\sum_{j<M} b_j X^j\) has degree below \(M\), so it
cannot carry into another block. The first nonzero
block is number \(L\), starting from zero. Its prefix is
\[
   t^{M-2}+t^{M-1}=X(1+X)^{M-2}
              =\sum_{\substack{0\le j<M\\j\text{ odd}}}X^j.
\]
Thus the order of \(B_c(Y)\) at \(Y=1\) is exactly
\(L\) for every odd \(c\), and greater for even \(c\).
The one-step movement of the first coordinate reverses
those roles.

At \(m=k-1\) the period after slicing is \(4v\).
Modulo \((1+Y)^{4v}\), the leading monomial
\((1+Y)^{3v-1}\) has four blocks of length \(v\),
respectively all ones, zeros, ones, zeros. All terms
of order at least \(3v\) have four identical blocks
because \((1+Y)^{3v}=1+Y^v+Y^{2v}+Y^{3v}\).
Consequently a shift by \(v\) toggles the single-slot
parity, and the table has exactly half ones. This
also holds for each individual anchor at fixed slope
because the actual uniform anchor covers complete periods.

## Contributions of the mask bits

Write the three starts as \(c+Mh_A,c+Mh_0,c+Mh_1\)
and put \(z=Y^{-D/M}\). A common translation by \(Mu\)
selects coefficient \(Y^u\) in \(B_c(Y)\) times
\[
    R(Y)=\sum_{j=A,0,1}Y^{-h_j}\sum_i w_{j,i}z^i .
\]
Here \(w_{A,i}=(1,x_i,x_i^3)\), with \(x_i\) the 22
bits of \(i\) in the polynomial basis \(e_a\) of the
binary field. The B weights are \((0,0,x_i)\) and
\((0,0,x_i+e_{21})\), \(0\le i<n/2\). Use the minimum
order over the coordinates of a vector. A factor
\(1+z\) has order \(b=\delta/M\) and leading coefficient
one; all Laurent monomials are units with value one.

For a row of length \(l\), a mask \(j<l\) requiring all
its one bits in \(i\) contributes
\[
       \sum_{i\supseteq j} z^i=z^j(1+z)^{l-1-j}.
\]
The largest present mask gives the lowest order.
For A parity this is zero, hence order \((n-1)b\).
For A address it is \(n/2\), hence order \((n/2-1)b\).
For the cube the largest mask is \(3n/4\), with
nonzero coefficient
\[
 e_{20}e_{21}(e_{20}+e_{21}).
\]
The order is \((n/4-1)b\). Both B rows also have that
order and the **same** leading coefficient \(e_{20}\).
They cancel at this order for any starts, leaving the
cube coefficient unaltered. The exact B-only order is
\[
 \min\big((n/4-1)b+2^{v_2(h_1-h_0)},\ (n/2-1)b\big),
\]
where the first term is infinite for coincident starts.
At equality the two basis directions \(e_{20}\) and
\(e_{21}\) are independent. This proves the component
orders, including coincidences and very even strides.

Adding the order \(L\) of the box and multiplying back
by \(M\) gives (1). If \(m<\log_2 M\), the single box
already vanishes. Without slicing, apply the same mask
calculation in \(X\), using \(b=\delta\) and box order
\(U+V-2\). At \(m=k-1\) the mixed table survives just
when \((2^{20}-1)b\le v=2^{k-d+1}\), giving the stated
slope exception. All physical row tags sum to zero
on each complete row, so the first mixed table is
unchanged by a shift of \(v\) even though each individual
slot toggles.

## Rank across the levels

Use the [distinct-target event](prime_norm_half_quotient.md).
Two different rows coincide modulo \(M2^{112}\) at
a given pair with probability \(2^{-112}\). There are
fewer than \(2^{46}\) such pairs. Within one row a
collision requires \(\Delta\) divisible by \(2^{91}\)
since any nonzero index difference has valuation at most
21. The total failure probability is below \(2^{-65}\).

On the event, every nonzero binary functional of \(R\)
has order \(r<2^{112}\). Indeed the tags span the entire
45-dimensional space. The B rows alone span the last
field component, and A supplies parity and all address
bits. Reducing modulo \(Y^{2^{112}}-1\) keeps all slot
exponents distinct, so a nonzero projected tag cannot
cancel. Also \(r\ge1\) by the total XOR. As \(k-d\ge457\),
we have \(2^{112}<v/2\).

For a quotient period \(P=2^m/M\ge4v\), each nonzero
functional of the mixed table has order \(3v-1+r\).
At \(P=4v\) its least period is \(v\), since this order
lies in \([3v,7v/2)\). For \(P\ge8v\) its least period
is \(P\). This follows by multiplying by \(1+Y^j\)
to test a period \(j\) dividing \(P\). A stronger direct
test folds the two halves of a table by XOR, returning
the preceding table. Whenever that preceding bit is one,
the two lifts of the translation give different higher
bits and identical lower histories, including all fixed
shifts of those histories. At the first live level the
lower histories are constant while each bit varies.

Lift a table of period \(P\) to any common larger dyadic
period \(P_*\) by repetition. Its polynomial gains a factor
\((1+Y)^{P_*-P}\). The orders of its nonzero functionals
then lie in the interval
\[
 [P_*-P+3v,\ P_*-P+3v-1+2^{112}).
\]
These intervals are disjoint across levels. The least
order in a nonempty sum therefore cannot cancel.
The constant-one column has order \(P_*-1\), above
all intervals. This proves joint rank \(45\) times the
number of levels, with one additional rank for a constant.
In particular the difference of any two levels has
rank 45. Adjacent differences can replace all but the
first table without changing joint rank.

For the actual input law, fix the full slope and the
differences of the three anchor words modulo
\(K=2^{k+400}\). The remaining common word is uniform
modulo \(K\). Its multiplier \(W\) in the sliced coordinate
is odd, and wraps are invisible while \(P_*\le K\). Thus
these rank statements concern actual allowed inputs through
\(m=k+d+396\). For larger \(m\) the complete cyclic table
is a formal extension. Outside the complete-period range
the rank argument alone gives no failure frequency on the
clipped sample.

## Consequence for one proposal

Grant all alias words through a cutoff \(m\), any
independent coins, the entire slope and all corresponding
low anchor bits, for free. The only hidden information is
the independent high part of each anchor. At \(m\ge d-4\)
its length in bits is \(h=k+d+396-m\). For a selected
slot, varying its unknown high part runs through \(2^h\)
consecutive terms in a progression of unchanged prime
support. The [Brun–Titchmarsh bound](prime_norm_half_project.md)
gives success probability at most
\[
      \frac{2}{\rho h\log 2},\qquad
      \rho=\varphi(2^{d+1}W)/(2^{d+1}W)>.03240017066179.
\]
For \(m=k-1\), \(h=d+397\ge117522196\), giving less
than **.000000758**. Through \(m=k+d+217\) at least
179 bits remain, giving less than **.497513**. These
upper bounds allow any computation on the stated data
and a single proposed position. They do not charge for
verification or use GRH.

Consequently the word through \(k-1\) differs from the
exact ordinary word on a set of *successful exact-decoder
draws* of probability greater than .50247340 under the
[reference .5024741660 floor](prime_norm_half_quotient.md).
Indeed, on successes with equal words the same decoder
would still name a prime. The reference floor assumes
Dirichlet GRH, zero prior exclusions, over \(2^{k+377}\)
eligible prime anchors per slot and slope and the stated
execution budget. It charges setup, input, the \(2^{23}\)
slots, 75 reserve days, a primary T4 proof and independent
signed replay, leaving 16,196,707–17,719,841 seconds
for acquisition and retries. The low-level result supplies
no faster exact reader. The [direct 50% estimate](prime_near_precision.md)
remains 139,017–159,354 years on one M4 thread and one T4.

## Verification

Run [prime_norm_half_aliasweights.py](prime_norm_half_aliasweights.py)
with the [single-thread runner](prime_norm_half_mix.md).
The signed grids gave 14 permutation carries, 77 precision
checks, 2,018 slice comparisons including the translated
control, and 16,368 anti-period comparisons. In 288 mixed
panels, all 864 word orders and 4,608 direct words agreed.
There were 56 identically zero panels, 192 mixed period
checks and 32 distinct-label rank checks. The B pair's
order rose above the individual values 256 times. Removing
the field cross terms failed 256 times. The physical basis
had rank 45. The follow-up passed all 24 joint rank and
72 difference rank checks. The first pass stopped on an
undefined test-fixture width before the mixed checks.
All three runs together used **.99 M4 CPU seconds**,
1.08 summed wall seconds and 33,701,888 bytes peak RSS.
No full-size label, GPU or cloud work was used.
