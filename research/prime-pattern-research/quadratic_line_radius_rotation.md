# Gaussian rotation and the two binary sections

## Protocol · 2026-12-18

Use the [complete radius](quadratic_line_radius.md)
and the single Gaussian source from the
[Euler descent](quadratic_line_radius_euler_sources.md).
Try to count \(x^2+16y^2=N\) with \(x,y\)
positive odd by rotating to odd coordinates
\(x+4y,x-4y\). Predict a product of two
bilateral series \(Q_i(v)=8v^2+iv,\ i=3,5\),
and an Euler product containing just the odd
classes 3, 5 modulo eight and multiples of 32.
Check all normalizations and signs, including
the unrestricted coefficients away from the
candidate line.

* Each \(Q_i\) should permute all residues at
  binary precision \(j\). For the binary
  sections of the rotated series compare the
  explicit surviving products to a digit-by-digit
  dissection. Test whether coincidences, an
  exchange of the two factors, or binary linear
  relations reduce their count after stripping
  the leading monomial of each. Check leading
  shifts separately. Use \(M=2^j,\ 0\le j\le7\),
  residues \(0,M-1,\lfloor5M/8\rfloor-1\bmod M\),
  and the first \(8M\) normalized coefficients
  of each product. Look for a discrepancy on
  dropping the carries. Include at least one
  case where dropping the sign restriction
  changes a bit.
* Also exploit the actual finite coefficient
  window, where the full formal normalized
  series are unnecessary. Try exactly \(X/32\)
  abscissas for \(x^2+16y^2\), two possible
  \(y\)'s on each, with one of each parity of
  the output address. Check a plan for the
  original \(x^2+8y^2\) on the same window.
  At odd \(a=7,\ldots,17\), compare every
  occupied address including cancellations
  against positive points or the direct
  original-coordinate lift. Compare all
  eligible \(U=1,3,5,7,9,11,21,35\) on
  actual labels, every nonempty triangular
  address query through all digits, and at
  least one off-target difference between
  the two forms. Compare both with the
  original Euler product through 8,192 where
  applicable. Test the effect of keeping
  only the first root. Price each method,
  including the target setup and last step.
  One local low-priority thread, small exact
  arithmetic, no accelerator or prediction data.

## One Euler product with an odd residue filter

Use \(a\ge7\) odd, \(X=2^a,\ A=X-1\).
For \(N=A^2-Xw^2>0\) and odd \(w\), a single
[valuation source](quadratic_line_radius_euler_sources.md)
counts the same positive points as the original
theta sum, using \(x^2+16y^2=N\) with both
coordinates odd. This works even when \(w\)
shares a factor with \(A\). In this section
take any \(N=17+16j\), \(j\ge0\), and count
only the Gaussian form. The original form can
give a different answer away from the radius
labels.

Choose the sign of \(x\) making \(x=-1\bmod8\),
possible since \(x^2=1\bmod16\). Both \(x+4y\)
and \(x-4y\) are three modulo eight. They
differ by eight modulo sixteen. Orient the
pair by choosing the sign of \(y\) so the
first is three modulo sixteen. Then
\[
 x+4y=3+16v,\qquad x-4y=-5-16w',\quad
 j=8v^2+3v+8w'^2+5w'.
\]
Conversely the half sum and eighth difference
always give the two prescribed signs and
nonzero coordinates, and their absolute values
give one positive pair. This is an integer
bijection before taking parity.

Write \(\Theta_{b,c}(z)=\sum_{v\in\mathbb Z}
z^{bv^2+cv}\). Over the binary field the new
generating function for \(j\) is
\[
 \begin{aligned}
 G(z)&=\Theta_{8,3}(z)\Theta_{8,5}(z)
      =\Lambda^2_0 E(z)^{51}\\
     &=\boxed{E(z^{32})
       \prod_{\substack{d>0\\d=3,5\bmod8}}(1+z^d)} .
 \end{aligned}
\]
Here \(\Lambda^M_r\) selects indices \(r+Mi\)
and sends each index to \(i\). The first equality
with a section follows by writing
\(\Delta(q)^{17}=q^{17}E(q^8)^{51}\). The
Jacobi products of the two bilateral sums
each have a progression at multiples of 16.
Frobenius turns their product into \(E(z^{32})\).
The remaining progressions are at 5, 11 and
3, 13 modulo sixteen. The odd factors include
**all integers** in the indicated classes.

With \(U=Lu\), put \(T(t)=(t^2-1)/8\)
and \(J_U=(A^2-17-XU^2)/16\). The desired
parity at any address subset \(\mathcal S\)
is
\[
 [z^{J_U}]G(z)\sum_{t\in\mathcal S}
          z^{(X/2)U^2 T(t)} .
\]
In particular it uses \(a-1\) common binary
sections rather than \(a\) in the [first form](quadratic_line_radius_bilateral.md).
For \(M=X/2\) the common residue is \(5M/8-1\)
and the high index is \(\nu=(X-7-U^2)/8\).
After those sections the same triangular
address procedure applies without any change
in the slope exponents. The two common series
need agree only on the queried addresses.

## Exact count of normalized binary products

Put \(M=2^j,\ 0\le r<M\) and \(Q_c(i)=8i^2+ci\).
Both \(Q_3,Q_5\) permute the residues modulo
\(M\), since each difference is the difference
of arguments times an odd number. For each
\(i\bmod M\), fix the unique \(k\bmod M\)
satisfying \(Q_3(i)+Q_5(k)=r\bmod M\).
Use balanced representatives in
\([-M/2,M/2)\). Put
\(e_{ik}=(Q_3(i)+Q_5(k)-r)/M\). Then
\[
 \Lambda^M_r G =
 \sum_{i\bmod M} z^{e_{ik}}
        \Theta_{8M,16i+3}(z)\Theta_{8M,16k+5}(z).
\]
This follows by substituting \(i+Ms,k+Mt\).
Equivalently, lifting one digit, either next
bit of \(i\) is allowed and the next bit of
\(k\) is determined by the required residue
and the old sum's carry. Each node has two
children.

The \(M\) normalized products after removing
the factors \(z^{e_{ik}}\) are linearly
independent even through degree \(8M-1\).
Indeed the magnitudes of the \(2M\) linear
coefficients are all different. Within a list
this follows from the permutation and absence
of sign collisions. Between lists the residues
\(\pm3,\pm5\bmod16\) are disjoint. Each
magnitude is strictly between zero and \(8M\).
A product's first positive exponent is
\[
             8M-\max(|16i+3|,|16k+5|).
\]
These exponents are all different, so any
nonempty sum survives at its least such
exponent. This rules out merging the
normalized products as equal or dependent
series. In a finite computation the leading
shifts and truncation can remove many terms.
The [separate minor](quadratic_line_radius_euler_minor.md)
concerns the actual high words after adding
and truncating.

## A shorter explicit sweep at the true cutoff

Use \(N_i=1+X(5+8i)\) for \(0\le i<X/8\).
For \(d=8,16\) compute the common tape of
parities of \(x^2+dy^2=N_i\). Both \(x,y\)
are positive odd and \(x<X\). Reducing
modulo \(8d\) gives
\[
 x=\pm11\bmod32\quad(d=8),\qquad
 x=\pm25\bmod64\quad(d=16).
\]
These exhaust the roots since an odd unit
square has four roots modulo \(8d\), paired
on reduction modulo \(4d\). For each such
\(x\) let \(H=8X/d\). Take the unique
\(0<y_0<H/4\) with
\[
 y_0^2=(1+5X-x^2)/d\bmod H .
\]
The right side is one modulo eight.
The four roots modulo \(H\) correspond to
the two signs modulo \(H/2\). Since
\(y<X/\sqrt d\le H/2\), just
\(y_0\) and \(H/2-y_0\) need testing.
Their respective addresses differ by
\(H/4-y_0\), always odd. If a query fixes
even one low address bit only one of these
two possibilities can contribute. The full
parity needs both before the upper cutoff.
For any retained point the address is exactly
\((x^2+dy^2-1-5X)/(8X)\).

Thus the Gaussian version makes exactly
**\(X/32\) root extractions and \(X/16\)
candidate visits** before clipping, shared
by all seeds. The original form needs
\(X/16\) roots and \(X/8\) visits. The
[valuation traversal](quadratic_line_radius_euler_sources.md)
of the Gaussian form tried four lifts on
each of \(X/8\) ordinates. Here the root
operation can use successive dyadic bits
or precision doubling. Charge the actual
root and address arithmetic, all writes and
the subsequent query lookups. At least one
bit per visited abscissa already exceeds
\(2^{166096345}\) years at 320 decimal GB/s.
This precludes an explicit sweep and supplies
no paid discovery improvement. The reduced
number of visits alone gives no timing ratio.

## Controls

Use [the replay](quadratic_line_radius_rotation.py)
with the [one-thread command](quadratic_line_supply.md).
All 8,193 Gaussian coefficients matched the
pentagonal powers and the odd-residue Euler
product. Omitting negative indices broke 1,781.
There were 761 normalized products on 21
sections, all with full predicted rank.
The 6,088 combined coefficients agreed.
Discarding the shifts changed 20 sections.

Over 21,840 addresses for each form, the
original sweep used 10,920 roots and 12,248
in-window terms with 4,309 cancellations.
The Gaussian sweep used 5,460 roots and
8,591 terms with 2,650 cancellations. Direct
positive square residues matched every
entry. Keeping just the smaller root broke
1,389 and 2,015 addresses respectively. The
two tapes differed at 4,715 off-target entries.
They agreed at all 697 requested labels over
45 batches and 1,600 nonempty queries, 465
odd. The M4 run used .63 CPU seconds, .66
wall seconds and 44,892,160 bytes peak RSS.
The [parity budget](quadratic_line_radius_moments.md)
requires 19,554–21,918 seconds per answer on
average after reserves, generation, proof
and independent replay. An implicit evaluation
of the final high index remains open.
