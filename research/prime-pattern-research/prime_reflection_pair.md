# Two reflected products at the same length on the rounded grid

## Result · 2026-12-19

Use the [unscaled reflected observations](prime_reflection.md)
on the [actual rounded shifts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Fix any grid of the stated construction, then draw its uniform
anchor. A path can now use **each length up to three times**,
at distinct slots when repeated. On each occurrence one may observe
the product parity or the second bit of the Hamming distance.
Length, slot, measurement type and anchor remainders can all
be chosen adaptively. Keep \(l-2^{24}\le d<l\) for length
\(d+1\), where \(l=83048426\). Let \(Q\) be the path lcm
of the anchor moduli.

The table bounds the probability that any of six selected
labels is prime **on every attainable observation transcript**.
Take the observation path obtained by assuming all earlier
proof attempts fail. The first successful proposal belongs
to the resulting list. Fix training data and random coins
independently of the anchor. No independence of prime events
or conjectural prime count is required.

| Maximum number of measurements | Type | Repeat restriction | Maximum \(\log_2 Q\) | Sieve exponent \(z\) | Six-choice probability below |
| ---: | --- | --- | ---: | ---: | ---: |
| 2 | Either | Distinct slots | 0 | Interval bound | .00000526 |
| 1,024 | Parity | Distinct slots | 0 | 2,300 | .0475 |
| 1,024 | Either | Distinct slots | 0 | 2,000 | .0546 |
| 1,024 | Either | Distinct slots | 1,024 | 1,500 | .080 |
| 3,200 | Either | Distinct slots | 0 | 280 | .390 |
| 5,000 | Parity | Distinct slots | 0 | 320 | .342 |
| 16,384 | Either | One tag bit apart | 0 | 25,900 | .00422 |

A repeat restriction applies separately at each length. The last
row requires every pair at that length to differ in one bit,
so at most two slots occur there. It allows different edges
of the 24-dimensional cube at different lengths.
For the two-query row the near-uniformity of each
transcript makes a direct progression estimate stronger than
the frequency sieve used for the longer transcripts.

## Every long low block of a true difference has a transition

Write \(n=2l+1=166096853,\ K=2^n,\ k=166096404\),
\(S=2^{k-2046},\ m=SW,\ M=2^{2k+3}\).
The labels at anchor \(0\le a<K\) are
\[
       N_e=c+S(C_e+Wa),\quad 0\le c<S,\quad
       C_e=C_0+W\sum_j e_j\Delta_j.
\]
Here \(W<2^{1590}\) is odd. For two distinct slots take
\(C=C_f-C_e\), \(h\) the number of different tag bits,
and \(P_h\) the product of their \(h\) denominator primes.
The grid identities imply
\[
      P_h C=-D'\bmod M/S,\qquad
      P_h<2^{103h},\qquad |D'|<2^{4068},\qquad P_h\nmid D'.  \tag{1}
\]
Indeed write \(P\) for the full product. The difference
\(D_f-D_e\) of the rounded residuals is divisible by
\(P/P_h\), since every contributing singleton has the
factor \(P/r_j\). Divide the identity by that odd common
factor. Modulo any changed denominator prime the only
nonzero singleton is its own, so the quotient is nonzero
modulo that prime. This also proves (1) for a negative
shift difference.

Let \(u\ge4068,\ u+103h\le l\). The bits of \(C\)
in \([u,u+103h)\) cannot be all zero or all one. Otherwise
the residue modulo \(2^{u+103h}\) has a representative
\(-2^u\le v<2^u\). Then \(P_hv+D'\) is divisible by
\(2^{u+103h}\) and its magnitude is strictly smaller since
\(P_h\le2^{103h}-1\) and \(|D'|<2^u\). Equality to zero
contradicts (1). This is the step excluding the artificial
rank-one example from the distinct-length experiment.

## Reindexing the anchor and pricing the carries

Consider a nonempty product of the parity signs on a
fixed path. Choose one slot \(e\) at its greatest index
\(d\) and use
\[
     B=(Wa+C_e)\bmod K=X+2^lY,\quad
     0\le X<2^l,\quad 0\le Y<2^{l+1}.
\]
The full change is a permutation. The two new words are
independent and uniform. A slot of relative shift \(C_s-C_e\)
has low word \(X+C_s-C_e\bmod2^l\) and high word
\[
     Y+\lfloor(X+C_s-C_e)/2^l\rfloor\bmod2^{l+1}.
\]
Each floor changes at most once. At most \(t+1\) intervals
of \(X\) suffice for all slots of a product of at most
\(t\) signs. Freeze the shifts on one such interval and
extend the resulting formulas to the entire rectangle.
Include the interval indicator as a factor of the low side
when taking the expectation. This keeps the independent
word distribution available for the guard argument.

For an arbitrary real additive phase \(\mathrm e(\alpha a)\),
where \(\mathrm e(v)=\exp(2\pi i v)\), first expand on
the cyclic characters of the full \(K\)-point anchor.
The coefficient at \(s/K\) has magnitude at most
\[
       \min(1,1/(2K\|\alpha-s/K\|)).
\]
The norm is distance to the nearest integer. Take the two
nearest points trivially and sum the harmonic bound in
both directions to get total absolute mass at most
\(3+\log K<2^{27}\). Composition with the inverse affine
permutation sends a cyclic character to a constant times
another cyclic character of \(B\), hence to a product of
phases in \(X,Y\). This costs \(2^{27}\) once per additive
frequency. The calculation uses the whole moving word,
including the low-to-high carry of the reference slot.

## The first surviving mixed bit

If the maximal \(d\) occurs an odd number of times, the
[leading-bit argument](prime_reflection.md) after reindexing
gives correlation at most \(2^{-(d+1)/2}\) with any product
\(F(X)G(Y)\) of functions bounded by one, on the extended
rectangle. At a first differing low bit \(i\), each maximal
term contributes one copy of \(Y_{d-i}\) and the odd sum
keeps that bit. Suppose instead it occurs twice. Denote the two pairs
by \(X,Y\) and \(X+C,Y+D\), with \(D\) fixed on the
carry interval. All additions use the appropriate word
modulus. For a word \(Z\) and shift \(V\) put
\[
       b_i(Z,V)=[V]_i\mathbin{\rm XOR}
                          \mathrm{carry}_i(Z,V),
\]
where the carry is **into** bit \(i\).
Then \([Z+V]_i=[Z]_i\mathbin{\rm XOR} b_i(Z,V)\).
The outgoing carry as a binary function of \([Z]_i\)
has linear coefficient \(b_i(Z,V)\).

Compare two low rows first differing at bit \(i\), starting
from the low end, and put \(j=d-i-1\). The \(Y_{j+1}\)
terms cancel. In the binary difference of the exponents,
the coefficient of \(Y_j\) is exactly
\[
                 b_i(X,C)+b_j(Y,D)+\eta\pmod2,             \tag{2}
\]
where \(\eta\) is the parity of the number of participating
terms at index \(d-1\). All remaining dependence is on
strictly lower high bits. To see (2), the row difference
at index \(i\) is one in both maximal terms. Their sum
leaves the carry into high bit \(j+1\), with coefficient
\(b_j(Y,D)\). At row index \(i+1\) the two differences
differ by \(b_i(X,C)\), because the incoming carries at
index \(i\) agree. At index \(d-1\) each additional term
leaves one copy of \(Y_j\). Smaller indices cannot reach it.
The common lower bits ensure that \(b_i(X,C)\) is shared by
the two rows. Our task is to fix (2) to one on many pairs
of free positions without fixing those positions themselves.

## Independent guard choices

Use disjoint slabs of \(H=103h+88\) consecutive low positions
inside \([4068,d]\). In a slab starting at \(s\) take
transitions \(t\) with \([C]_{t-1}\ne[C]_t\) in
\([s+8,s+H-11]\), now using inclusive endpoints.
There is one at or above \(s+79\), by the nonconstant
block \([s+78,s+H-11]\) of length \(103h\).
For a chosen transition use pivots
\[
                  i=t+1,\qquad j=d-t-2 .
\]
On the high side expose the eight positions
\(j-8,\ldots,j-1\). Unless all eight are complementary
to the shift \(D\), a position with equal bits forces
its outgoing carry to their common value. Thus \(b_j(Y,D)\)
is fixed without any lower digits with probability
\(255/256\). The pivot \(Y_j\) is left free.

There are two cases, decided from \(C\) alone.

1. If some eligible transition follows eight identical bits
   of \(C\), choose one such transition. Expose
   \(X_{t-8},\ldots,X_{t-1}\). With probability \(255/256\)
   at least one matches the old run bit. The carry into
   position \(t\) is then the old bit, opposite to \([C]_t\).
   The carry into \(i=t+1\) equals \(X_t\). Expose this
   independent bit and keep the pivot if (2) is one.
   The total success probability is
   \(p_1=(255/256)^2/2\).
2. Otherwise choose three transitions separated by at least
   ten positions. Indeed from the one at or above \(s+79\)
   each preceding transition is within seven positions
   while in the interior, since eight equal preceding bits
   are excluded. Step backward until the distance is at
   least ten, hence at most sixteen. Repeat once more.
   At each chosen transition expose \(X_{t-1},X_t\).
   Since the two shift bits differ, 00 forces carry zero
   into \(i\), and 11 forces one, regardless of the lower
   digits. Use the one of these two patterns making (2)
   equal one. The success probability per pivot is
   \(p_2=255/1024\).

The low contexts lie in \([t-8,t+1]\). The reflected high
contexts correspond to positions \([t+2,t+10]\) on the
low axis. They fit in their slabs, and the chosen separation
makes different contexts on each side disjoint. All guard
events are independent under the full rectangle. Fix the
guards and all nonpivot bits, also fixing unsuccessful
pivots. The remaining bits on both sides are independent
uniform coins. If \(r\) pivots survived, every two distinct
remaining low rows have a least differing pivot \(i\).
The coefficient in (2) at its partner is one independently
of lower free digits. Averaging over that partner gives
zero, so the \(2^r\) sign rows are orthogonal. The correlation
with bounded separated functions is at most \(2^{-r/2}\)
by Cauchy–Schwarz.

Averaging the conditional bounds gives per slab a factor
at most
\[
 \max\{1-p_1(1-1/\sqrt2),
                  (1-p_2(1-1/\sqrt2))^3\}
                         <.855<2^{-9/40}.                   \tag{3}
\]
There are at least 25,880 slabs for \(h\le24\), and at
least 346,800 for \(h=1\), since \(d+1\ge66271211\).
The resulting correlation bounds on the extended rectangle
are \(2^{-5823}\) and \(2^{-78030}\), respectively. The
odd-maximum case is stronger than either. These estimates
make no prediction about groups with four or more distinct
slots sharing a length.

## Transcript and prime-density calculation

Write \(B_0=5823\) or \(78030\) for the two exponents.
As in the distinct-length proof, the second distance bit
has sign equal to the parity sign times two local signs
and a sign \((-1)^{uv}\) for local bits \(u,v\). The latter
is \(1_{u=0}+1_{u=1}(-1)^v\), a sum of two separated terms
on each carry interval. Expand the binary answer indicators
on a fixed path. For the nonempty subsets, the total cost
relative to transcript mass \(2^{-t}/Q\) at any additive
frequency is at most
\[
 E=Q\,2^{27}(t+1)2^{-B_0}
       \begin{cases}2^t&\text{parity only},\\
                    3^t&\text{either type} .
       \end{cases}                                         \tag{4}
\]
Indeed \(j\) distance terms cost \(2^j\) before summing
subsets. The remainder indicator is an average over \(Q\)
characters and its loss in (4) comes from the normalization.
All additive factors can be combined before the cyclic
expansion. The empty subset retains the anchor progression.
The transcript probability is therefore
\(2^{-t}Q^{-1}(1\pm(E+Q/K))\). At a frequency
\(mh/q\) with \((h,q)=1,\ (mQ,q)=1,\ q>1\), the
geometric sum on this progression has absolute value at
most \(q\) before normalization. The conditional coefficient
is bounded by \((E+Qq/K)/(1-E-Q/K)\).

For two queries and \(Q=1\) the transcript mass exceeds
\((1-2^{-100})/4\). Each slot is a primitive progression
of step \(m\) over all \(K\) anchors. The
[interval Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
gives unconditional prime probability at most
\(2m/(\varphi(m)\log K)\). Divide by the transcript mass
and take the union over six choices to get the first row.

For the other rows use the [Ramanujan square](prime_reflection.md)
through \(2^z\) on squarefree denominators coprime to \(mQ\).
Writing \(G\) for the sum of their reciprocal totients,
the constant is \(1/G\) and the total absolute nonconstant
coefficient mass times \(G\) is at most
\(2^{2z}(1+2z\log2)^2\). The last factor is below \(2^{24}\)
through \(z=2300\), and below \(2^{32}\) at \(z=25900\).
Using \(3^t\le2^{1.585t}\) in (4), each row gives
\[
 2^{2z}(1+2z\log2)^2
             \frac{E+Q\,2^{2z}/K}{1-E-Q/K}<2^{-100}.
\]
For example the mixed 1,024-remainder-bit row costs at most
\(3000+24+1024+27+11+1624=5710\) bits against 5,823,
before the negligible progression and normalization terms.
The harmonic sum gives
\[
  \Pr(\text{any prime among six}\mid\text{transcript})
       \le \frac{6(1+2^{-100})}{z\log2}
                    \prod_{p\mid mQ}(1-1/p)^{-1}.
\]
The product at \(Q=1\) is below 12.59690. For the 1,024-bit
allowance each additional prime exceeds 1129, so the
product is below \(12.59690\exp(1024/(10\cdot1129))<13.81\).
This proves the table.

The proof grants the selector free access to the permitted
observations and counts a prime label as success. Additional
costs for generation, computation, proof and independent
verification cannot raise these ceilings. This is an analytic
calculation with no arithmetic jobs, hardware timing, training
or new prime proof.
