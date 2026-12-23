# An uncorrected parity query on four variables

## Protocol · 2026-12-19

Test using the [raw parameter count](quadratic_line_radius_strip_singular_grid_cmspinoddmass.md)
\(T_1/4\bmod2\) itself to find a singleton. The signed
sum over the common content makes the original target
bit expensive to reconstruct. Predict that dropping that
sum preserves every actual selected prime and can mark
only the same **upper class** of false labels already
charged to the unstruck schedule. Require a direct
coefficient formula with no division in the binary
ring, no factorization of the center, and no explicit
selector. Test the scalar and complete binned counts
against direct prime verification and two independent
integer representations. Include common factors, changes
of the original parity, false marks, negative coordinates
and five-rejected slots.

Use centers divisible by four and prime to five through
64 and then 128. Test heights 3, 5, 7, 9 bits in the
physical \(x\) coordinate. Compare the two factors
multiplied by sparse convolution to separate integer
counts, and to the common-content sum. Test omitting
negative off-axis terms and including both global signs.
Price the real coefficient precision and the surviving
support of the individual factors. Reject an identity
on one mismatch. Run only small low-priority checks.

## A parity with the same false-mark budget

At the [unstruck 55M starts](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
take the original positive labels \(N=2y^2-x^2\)
and the signed address \(x=b\bmod 2^k\) with
\(b=1\bmod4\). Define the binary Laurent series
\[
     \Phi(q,X)=\sum_{\substack{a>0\ {\rm odd}\\c\in\mathbb Z}}
                      q^{a^2+2c^2} X^{ac}.
\]
Return the one bit
\[
 \boxed{
     [q^{4y}X^b]\ \Phi(q,X)\Phi(q^5,X^5)
         \quad\bmod(2,\ X^{2^k}-1).}                            \tag{1}
\]
Take residues of the \(X\) exponents before extraction.
This is a single query for the entire addressed set.
The two integer indices before taking residues are
the coefficients of
\((a+c\sqrt2)^2+5(b'+d\sqrt2)^2=Q+2H\sqrt2\),
where \(H=ac+5b'd\).

For \(Q=4y,\ H=x\) odd in the second coordinate,
parity forces \(a,b'\) odd and \(c,d\) of opposite parity.
Each independent sign change of a whole pair
\((a,c)\) or \((b',d)\) preserves \(Q,H\). Requiring
\(a,b'>0\) takes exactly one point per four-element
orbit, giving \(T_1/4\) before parity. The identity
\[
  2y^2-x^2
  =2\big((2c^2+10d^2-a^2-5b'^2)/4\big)^2+5(b'c-ad)^2
\]
gives the positive norm and the five selection, since
\(5\nmid y\) excludes zero norm modulo five. Thus the
two signs of \(c,d\) are needed in the series, with
no explicit offset list or five mask. The exponent
\(4y\) is about 166.5 million bits long, about half
the bit length of the former \(2y^2\) index.

At a single position [common-content convolution](quadratic_line_radius_strip_singular_grid_cmspinoddmass.md)
gives
\[
     T_1/4=\sum_{j\mid\gcd(x,y)}\chi_{-5}(j)R(x/j,y/j).
\]
If \(N\) is prime the gcd is one and the selected
[ordinary representation bit](quadratic_line_radius_strip_singular_grid_cmspindiltheta.md)
is one. If the sum is odd, some \(R(x/j,y/j)\) is
odd. The divided label \(N/j^2\) remains seven modulo
eight and a nonsquare modulo five. Changing the sign
of the divided coordinate if needed preserves the
positive representation count. Its ordinary bit gives
\(N/j^2=P t^2\) for a prime \(P\), hence
\(N=P(jt)^2\). Every false mark therefore belongs to
the class already charged to the unstruck upper sieve.
For example \(y=12,\ x=-15,\ N=63\) has original
bit one and new bit zero. Equality with the original
parity at every composite is unnecessary for the
singleton decoder.

The same choice of bit must be used at the root and
all descendants. The terminal sieve can delete a false
mark, already charged to the whole group. The proof
of the continuation bound used only a per-slot upper
on false marks. Thus (1) inherits the conditional
28-answer floors .51721024 for the mixed schedule
and .50463850 for the [one-lag bounded assumption](quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.md).
The same 6.31727–7.23562 T4-days per answer must
cover all evaluation and any retries within the .002
acquisition loss assumption. There is no requirement
to factor the input or to recover any \(T_m\) with
\(m>1\). The mean before parity follows from the
\(m=1\) calculation directly, replacing the numerator
of both Euler tails by one. It satisfies the same
numerical bounds.

## Size of a literal computation

The single-factor map \((a,c)\mapsto (a^2+2c^2,ac)\)
is injective for positive \(a\). Indeed \(a^2,2c^2\)
are the roots with sum the first coordinate and product
twice the second coordinate squared. A nonzero square
cannot be twice a square. The zero case also fixes
\(a,c\). Multiplying these coordinates by five
preserves this property.

Take \(k_0=166490620\), less than any scheduled
physical address depth. Restrict to odd
\(0<a<2^{k_0/2-3}\) and
\(0<c<2^{k_0/2-3}\). Even after scaling by five the
first exponent lies below \(4y\) and the second
below \(2^{k_0}\). For those first exponents no
outside term can wrap to the same residue, since
\(2\sqrt2 |ac|\le a^2+2c^2\). Thus each factor
has more than \(2^{k_0-8}\) different surviving terms
under the full address and first-index truncations.
A literal two-list convolution already exceeds the
\(2^{70}\) idealized visits at \(10^{15}\) per second
within the allowance. This leaves a selected product
coefficient or a compressed evaluation open.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddraw.py
~~~

The [integer replay](quadratic_line_radius_strip_singular_grid_cmspinoddraw.py)
compared 1,197 positions, including 592 negative ones,
171 with common content and 477 rejected at five.
All 285 selected primes were marked. All 43 marked
composites had the required prime times square form.
The new and ordinary bits differed at 76 positions.
The convolution matched all 4,420 binned counts.
Using only nonnegative off-axis coordinates changed
658 bin parities. Keeping both signs of a whole
pair changed 702. Exhaustive small checks, **.11 M4
CPU seconds**, .12 wall, 19,333,120 bytes peak RSS.
No prime-density extrapolation from these counts.
