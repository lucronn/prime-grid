# Uniform index dependence at the first three quotient digits

## Protocol · 2026-12-19

Test whether multiplication by \(T^4\) transports the
last four equations of the [secant proof](quadratic_line_radius_strip_singular_grid_cmsecant.md)
uniformly in the old index. Predict period dividing four
in that index through degree \(4L\) of the quotient,
including indices of the same order as the gap \(L\).
The stronger prediction is that its digit at \(4L-1\)
is exactly \(\log_2 L\bmod2\) for every dyadic \(L\ge4\).
Prove a cutoff by explicit coefficient bounds and check
the finite remainder. Compare all four starts at gaps
four, eight and sixteen, and repeat the two smaller
gaps after shifting the starts by four and eight.
Check rational starts by continuity against direct
small lifts. Test period two at the third digit as a
negative control. Reject the stated law at the first
failure. No fitting, large search powers or accelerator.

## Result

Let \(B=1+z+z^3,\ G_i=B^{-i}\gamma_i\), where
\(\gamma_i(0)=\omega\) as in the
[spectral equations](quadratic_line_radius_strip_singular_grid_cmslope.md).
For \(L=2^\ell\ge4\) put \(N=4L\) and \(M=N-2\).
For **every two-adic index** \(\xi\), including
rationals with odd denominator, one has
\[
 \boxed{\frac{G_{\xi+L}}{G_\xi}
       =1+(\omega+(\xi\bmod2))z^M+
           (\ell\bmod2)z^{M+1}+b_L(\xi\bmod4)z^N
                       \pmod {z^{N+1}}.}                       \tag{1}
\]
Here \(b_L\) is a function of four residues. We prove
its index period bound and give its values at small
gaps. The middle digit has no transient or dependence
on the initial index. In particular the alternating
digit correction from the secant proof removes it
uniformly for every gap \(L\ge4\).

The argument uses the [four-block proof](quadratic_line_radius_strip_singular_grid_cmjetfour.md)
and [one-digit extension](quadratic_line_radius_strip_singular_grid_cmsecant.md).
The first step transports the last equations by four
index positions. The second gives a finite threshold
for the middle digit.

## Transport by four

Use the previous notation \(X,\ T=X(1+X),\ I=i+L\)
and let \(P_i\) be the old normalized vector. In the
two branches the sum \(E=H_0+H_1\) supplies the even
columns and \(O=H_1\) supplies the odd ones. Write
\(\sigma X=1+X\). For a trial unit \(u\) at index \(I\)
the interleaved output at column \(j\) must equal
\(u z^{2I+1-d_j}p_j,\ d_j=2\lceil j/2\rceil\).
High residuals, \(j>2I\), are scaled by
\(z^{d_j-2I-1}/u\). At precision \(N+1\) in these
equations the odd low conditions at the last digit
can be fitted freely by adding a polynomial in \(T\)
of degree below \(I\). This has zero even sum, and
the input of the correction arrives later.

By the [translated shift proof](quadratic_line_radius_strip_singular_grid_cmrootcut.md)
at gap four,
\[
 P_{i+4}=T^4P_i\bmod z^4,\quad
 E(P_{i+4})=T^4 E(P_i)\bmod z^5,\quad
 \gamma_{i+4}=\gamma_i\bmod z^4 .                              \tag{2}
\]
Indeed the trial vector there starts with
\((T^4+z^4 T^2)P_i\), and central normalization changes
only a multiple of \(T^{i+4}\) at degree four. Both
correction terms are invariant under \(\sigma\).
The branch commutator with \(T^4\) vanishes modulo
\(z^8\), giving the extra even digit in (2).

Suppose \(L\ge8\). Set \(w=\gamma_{i+L}/\gamma_i\)
and \(y=B^L\), so \(w+y=O(z^M)\). Use the very same
trial ratio \(w\) at start \(i+4\). We show the new
unit \(w\gamma_{i+4}\) solves the scalar equation
through degree \(N+1\) before division by \(z\).

### The known part of the vector

Begin with \(J P_i\), using the multiplier of equations
(4) and (5) of the four-block proof. Remove all high
input monomials of nonnegative deficit as in that
proof and the secant calculation. Explicitly, for
\(\mathcal R=yJ+z^{-2L}J(z^2X^2)\) add
\(z^a X^bP_i\) for every monomial of \(\mathcal R\)
with \(b>2L,\ a\le N\). Those with \(a<N\) are
the two terms of \(z^M H_*P_i\) in that proof.
All coefficients of \(J\) have even \(z\)-degree,
so positive offsets with \(a>N\) cannot enter yet.
Using \(y^{-1}\) on the removed terms would only
change them beyond this precision.

For this known part represent unmatched inputs by
their equivalent output shifts, using the two conversion
formulas of the four-block proof. The resulting output
errors start at \(N-3\), with zero even error there.
Up to degree \(N+1\) in the even output and \(N\)
in the odd output, changing \(i\) to \(i+4\)
multiplies these errors by \(T^4\). The following
details check this as an identity on full output
polynomials, before scaling high columns.

* For the unmatched even inputs the common output
  multipliers start at \(z^M\). The unmatched odd
  inputs give even terms starting at \(z^M O(P_i)\)
  and odd terms starting at \(z^{M-2}E(P_i)\).
  Thus (2) suffices, including its extra even digit.
  Negative deficits beyond the cutoff start at
  \(N+1\) in low odd columns and later in the low
  even and high columns. The trial change from \(y\)
  to \(w\) adds a common multiple of \(JH_e(P_i)\)
  starting at \(M\), and also respects (2).
* The commutator \(H_e(JP)-JH_e(P)\) starts at \(M\)
  for arbitrary \(P\), by the branch calculation
  of the four-block proof. Through \(N+1\) it commutes
  with \(T^4\) on the old vector. To see this at every
  scale, the affine substitution has first error
  \(Z^3X^4,\ Z=z^2\), so the only new affine terms
  are ordinary multipliers on the old branch at \(N\).
  For \(r\ge2\), equation (4) of the secant proof
  gives ordinary multipliers and
  \(z^M D'(1+X^r)\mathcal D(P)\). At \(r=2\) the same
  excess proof applies, changing only the constant
  kernel multiplier at degree \(3r\) in \(Z\).
  The operator \(\mathcal D\) is a sum of \(H_1(P')\)
  and \(Z H_1(XP')\), so it commutes with \(T^4\)
  modulo \(z^4\). Ordinary multipliers from the
  constant substitution must first be collected:
  their sum vanishes below \(M\) by the scale induction.
  At \(r=1\) the multipliers start at \(N-6\).
  All branch terms through \(N+1\) there use Hasse
  derivatives of order at most three, which commute
  with \(T^4\). This also follows by commuting \(T^4\)
  directly modulo \(z^8\) on those last-scale terms.
  The removed high monomials start at \(M\) and have
  the same property. Finally, replacing \(T^4P_i\)
  by \(P_{i+4}\) in the collected error costs at
  least \(M+4=N+2\).

### The last corrections

Let \(R\) be the correcting vector at the old start,
working homogeneously with a unit central input.
It exists because \(w\) is the true ratio. Choose the
central coefficient to agree with that of the known
part. Then \(R\) starts at \(z^{N-3}\) and
\[
       \deg_X [z^{N-3+k}]R\ \le 2I+k,\qquad 0\le k\le4.
\]
Indeed high output delays are \(1,1,3,3,\ldots\),
and the even output at the first digit vanishes
after the low correction, which is invariant there.
Use \(T^4R\) as the new correcting vector.

An output shift by \(X^4\) matches the input shift by
\(X^8\) exactly upon increasing \(I\) by four, up
to the unit ratio \(\gamma_{i+4}/\gamma_i=1+O(z^4)\).
The combined error to be matched on low and central
columns is an input with delay at least one. On high
columns the scaled output also has delay at least one.
Hence the unit change costs at least \(N+2\). The
second output shift by \(X^8\) has matching input
\(z^8 X^{16}R\), already beyond the requested precision.
These comparisons use the homogeneous equations
before high scaling, so a shift crossing the old
center is allowed.

The actual extra input \(X^4R\) has no high coefficient
at the new center \(2I+8\). In the low even columns
the digit at \(N-3+k\) costs at least
\(N-3+k+5-k=N+2\). In the low odd columns it costs
at least \(N+1\), the freely fitted final digit.
This proves the transport. In particular
\[
       G_{i+4+L}/G_{i+4}=G_{i+L}/G_i \pmod {z^{N+1}} .          \tag{3}
\]
For gap four the product of the two consecutive
quotients is the gap-eight quotient, which is one
modulo \(z^{30}\). Each gap-four quotient squares
to one modulo \(z^{28}\). This proves (3) also
in that case.

## Stabilization from gap sixteen

It remains to compute the digit at \(N-1\).
By (3) we can restrict throughout to \(0\le i\le3\).
Use trial ratio \(y+\chi z^M\) with
\(\chi=\omega+e,\ e=i\bmod2\). We prove that the
central error at \(N\) is
\[
                  (\ell-4\bmod2)+c(i)                          \tag{4}
\]
for every \(L\ge16\), with the same \(c(i)\) throughout.
The derivative of the scalar equation is \(\omega^{-1}\)
after division by \(z\). The error in the root is
therefore \(\omega\) times (4) at \(N-1\), so the
error in the quotient by \(y\gamma_i\) is (4) itself.

### Which scales contribute

Write \(V=T^i\). In the secant proof the ordinary
contribution of each correction scale \(r\ge4,\ m=L/r\ge16\)
is one at \(N\), combining the five terms in its
equation (5). The two positive-offset input corrections
cancel at the center. The first scale \(m=8\) has a
fixed contribution by the same calculation directly
on its eight-position polynomials: the five bits are
\((1,0,1,1,1)\), and the two high input exponents
still occur. These same calculations apply at \(r=2\).
There \(\ell_{\rm log}(2)=\log_5(9)=6\bmod16\);
the difference in the \(v^3\) substitution coefficient
in the secant proof is one. Its extra term is
\(\sigma A_m'=A_m'\), whose central coefficient is
zero. Indeed the powers through \(m\) in the derivative
are \(m-4,m-2\), with no constant. This includes \(m=8\).
Consequently the scales \(2\le r\le L/16\) contribute
\(\ell-4\) copies of one, including the empty range
at \(L=16\).

The initial polynomial in \(U=X^{L/4}\) has a fixed
ordinary central contribution for all these \(L\).
Its \(U\)-substitution uses \(w=z^{L/2}\) and only
the coefficients through \(w^8\). For a monomial
\(w^k U^j\) use the formula of the secant proof with
\(r=(L/4)2^{v_2(j)}\ge4\), for which \(k+6r/(L/2)\ge8\).
The resulting polynomial in \(U\) at \(w^8\) is
independent of \(L\), and the central coefficient
is its sum of coefficients from one through four.
Zero-deficit inputs for this initial polynomial also
have fixed exponents in \(U\). These fixed terms can
be absorbed into \(c(i)\).

Here are details at \(r=1\), since this is where the
previous eventual estimate needs an explicit bound.
Let \(A_L,B_L\) be the two last polynomials of the
four-block proof, including its last-scale change.
Write \(\theta=1+X+ZX,\ Z=z^2\). The odd Hasse
formula through \(Z^3\) reads
\[
 H_1(P)=(1+ZX)^{-1}\big(P(\theta)+Z^2 P^{[2]}(\theta)
                         +Z^3 X^4 P'(\theta)\big)\bmod Z^4 .
\]
Indeed, in the notation of the original branch formula,
\(U_0=(1+ZX)^{-1},\ U_1=Z^4X^4\bmod Z^5,\)
\(U_2=Z^4(1+ZX)\bmod Z^6\), and \([Z^6]U_3=0\).
The first two follow from the endpoint exponents.
For the last, a Mahler term of degree three at cost
six would require only degree-two contributions at
cost four, which cannot sum to degree three.

Use the product rule on \(A_LP,B_LP\). The new ordinary
terms at \(N\), including the first branch and with
the factor \(V\) removed, are
\[
 X^4 A_L'+(X^3+X)\sigma A_L^{[3]}+
             X^4\sigma A_L'+(1+X^2)\sigma B_L^{[2]} .
\]
The two fourth-power factors cancel since \(A_L\)
is invariant. Also \(A_L^{[3]}=T^{L-4}\) and
\([T^4](X^3+X)=0\). The last term is
\(\sigma(X^2B_L^{[2]})\). Of the powers of \(B_L\)
through \(L\), the four at \(L-10,L-6,L-2,L-1\)
all pass the second-derivative test. Neither higher
power \(2L+4,2L+8\) passes it. Thus this ordinary
central sum is zero. The two positive input offsets
remain \(6,4\), except that the final change
\(X^L\sigma(a')\) toggles the power \(L+2\) in
\(B_L\). This last contribution is constant in \(L\)
and may be included in \(c(i)\).

It remains to account for differentiating \(P\).
The derivative sum in equation (7) of the four-block
proof, stopping before \(r=1\), is \(T^{L-4}\).
It multiplies the operator
\[
       \mathcal D(P)=H_1(P')+Z H_1(XP')
                      =(1+Z)\sigma P'\bmod Z^2 .
\]
The last scale brings the total at \(M\) to
\(T^{L-2}\sigma P'\). The extra factor on \(\sigma P'_0\)
at \(N\), from the same product rule, is
\[
   T^{L-4}+X\sigma A_L'+\sigma B_L'
               =T^{L-4}(T+T^2+T^3).
\]
The identity follows by inserting
\(A_L'=T^{L-4}+T^{L-2}\) and
\(\sigma B_L'=(1+X^L)X^{L-4}+X^L(1+X)^{L-2}\).
Since \(P'_0=eT^{i-1}\), its coefficient at \(I\)
is zero.

### Bounded offsets at the last four digits

Use the boundary notation of the four-block proof
\[
 \begin{gathered}
 H_*=X^{2L+2}+X^{2L+4},\quad
 B_*=H_*+X^{L-5}+X^{L-3}+\chi T^L,\\
 W=X^{L-2}+X^{L-1},\quad R=XW,\quad
 W_1=X^{L-3}+X^{L-2},\quad S=T^{L-2},\\
 A_*=S(X+X^2+X^3)+R+T^2 .
 \end{gathered}
\]
After the order-\(N\) central contributions just
counted, the needed even and odd source terms are
\[
 \begin{aligned}
 E_{\rm err}&=z^M\big(B_* E(P)+A_* O(P)+S\sigma P'\big)
                       +z^N W V \pmod {z^{N+1}},\\
 O_{\rm err}&=z^{M-2}W E(P)+
       z^M\big((B_*+A_*+R)O(P)+S\sigma P'+W_1 E(P)\big)
                                                  \pmod {z^N}.
 \end{aligned}                                                 \tag{5}
\]
Here the even equality at the last digit is taken
after the separately counted central projection.
These are the earlier boundary equations with three
adjustments. First use \(O(P)\) through its quadratic
digit in the ordinary multiplier, keeping the derivative
term separately. Next the two odd inputs at deficit
one half give \(W_1 E(P)\) and \(XW_1 V=W V\).
Finally the extra trial ratio gives \(\chi T^L\)
in \(B_*\). Zero-deficit negative offsets can reach
only the last low odd equations. Terms on the corrected
high input \(H_*\) commute through the quadratic digit
because all its powers are even.

For clarity the remaining cutoff is checked directly
by dividing these local series by \(V\) and working in
\(T\), with \(X=X(T)=\sum_{a\ge0}T^{2^a}\). Through
degree \(L+3\) their terms have one of two forms.

* A term \(T^L\) times a fixed Laurent series. To see
  this for the powers \(X^{L-b}\) use
  \(X^{L-b}=(T^L+O(T^{2L}))(1+X)^b/T^b\).
  Here \(b\le5\), and division by \(T^i\) can lose
  at most three further degrees. Even \(2L-8>L+3\)
  at the stated cutoff. The terms from \(X^{2L+j}\)
  have no local contribution at this precision.
* A low term \(T^a\) or \(XT^a\) with fixed coefficient
  and \(-3\le a\le3\). The only low source in (5)
  is \(T^2 O(P)/V\) through its quadratic digit.
  In those digits \(O(P)\) has degree at most \(2i+2\)
  in \(X\), by (11) of the earlier proof and
  \(\deg P_2\le 2i+2\). Reduce using \(X^2=X+T\).

The following bounds track these forms through the
corrections. They only require coefficients at \(I\)
through \(I+2\) in the full vector, or at \(L\)
through \(L+2\) after division by \(V\).

1. At \(N-3\) the invariant correction is
   \(\omega(T^{I-2}+T^{I-1})\), entirely of the first
   form. All its branch terms up to three later
   digits have this form since differentiating fixed
   orders commutes with the factor \(T^L\).
2. At \(N-2\) the even low correction divided by
   \(V\) starts with \(T^2\) plus terms of the first
   form. As in the earlier interpolation, multiply
   that even prescription by \(X\) and use an
   invariant polynomial to prescribe the odd jet.
   The low terms of both the correction and its
   translate are combinations of \(T^2,XT^2\).
   At the last digit the order-two even operator
   uses at most one derivative and multiplication by
   \(X\) on these terms. The low exponents therefore
   remain between zero and four. Derivatives on \(V\)
   lower the relative power by at most one.
3. At \(N-1\) the high correction uses at most
   \(X^{2I+1},X^{2I+2}\). At the final digit the
   high corrections use at most \(X^{2I+3}\), because
   the even source at \(N-3\) vanishes. Upon translation
   these powers have low part
   \((1+X)^{2i+j}/T^i\), with \(1\le j\le3\).
   Its low exponents are between \(-3\) and one.
   The interpolation at \(N-1\) multiplies an even
   prescription by at most one extra \(X\). This
   increases the upper offset by at most one.
   Its contribution at \(N\) is just the correction
   itself since the first even operator is the identity.

In these steps the interpolation truncates at \(T^I\)
before division by \(V\). When taking a jet at one,
translate the invariant truncated polynomial first,
then form the local expression. Locally the truncation
only removes coefficients at \(L\) and above after
division by \(V\). Up to degree \(L+3\) the removed
terms are of the first form with fixed coefficients:
for every low offset \(-3\le a\le5\) the only possible
power of two in \(L+j-a,\ 0\le j\le3\), is \(L\)
when \(L\ge16\). This argument also applies to the
one derivative needed on the order-\(N-2\) correction.
Converting the first surviving output coefficients
from \(T\) to \(X\) uses only
\(\binom{I+j}k\bmod2,\ k\le2\), constant under
doubling \(L\). The input side requires only the
top coefficients at \(2I-3,\ldots,2I\) of earlier
low corrections. At delay three this is the explicit
order-\(N-3\) correction, and at delay one the
coefficient at \(2I-1\) comes from the even
prescription at \(T^{I-1}\), since the invariant
part has lower degree. Its low-offset test uses
\(L-1-a\), also strictly between \(L/2\) and \(2L\)
for the same bounds. The central input of every
low correction is zero.

This proves constancy of the remaining scalar term
for \(L\ge16\), and hence (4). The finite check at
sixteen gives digit zero for all four residues.
The checks at four and eight give zero and one,
respectively. The spectral units extend continuously
to the two-adic integers by their dyadic congruences.
Equality on every ordinary nonnegative index then
gives (1) at every two-adic index.

## Evidence and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmuniform.py)
tested 28 quotients through the third reported digit.
It gave the following \(b_L\), coding \(2=\omega\)
and \(3=1+\omega\).

| Gap | Residue 0 | Residue 1 | Residue 2 | Residue 3 |
|---:|---:|---:|---:|---:|
| 4 | 0 | 2 | 1 | 3 |
| 8 | 3 | 1 | 2 | 0 |
| 16 | 1 | 3 | 0 | 2 |

Using only two residues failed 14 comparisons.
All 158 rational reductions at the two smaller gaps
agreed, including zero and negative numerators.
These check the address reduction on the measured
words. The finite lifts use the existing eigenvector
solver with precision \(4L+1\) and the last column
\(2i+4L+1\) at the largest index \(i\).
Two independent paper audits checked the shifted vector
through the extra even digit, the delayed high terms,
the last two branch scales and the finite offset bound.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmuniform.py
~~~

Cost **.53 M4 CPU seconds**, .54 wall, peak RSS
19,644,416 bytes. The uniform two-digit rule requires
only scale parity and one input bit. The third digit
needs at most two input bits for each fixed gap.
Constructing the remaining spectral digits at the
required precision still has unknown cost.
