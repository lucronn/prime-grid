# Signed square roots on clipped oblique lines

## Protocol · 2026-12-19

Use the [natural three-row law](prime_norm_half_quotient.md),
a primitive integer pair \((a,b)\), and a supplied low
key of \(\ell=ar+bs\). Begin at \(p=k-3\) low bits.
Intersect all integer lifts with the real ellipse. Try
one signed square-root class in place of the two signs,
restoring both signs only at the exact final roots.
Predict that all slots in a progression need one
[plane strip](prime_norm_half_rows.md) per nonsingular
integer line, with common root data across all three rows.
Cover the singular class with exact per-slot checks.
Price the \(a=b=1\) specialization and the best axis
on identical label bounds, including the smaller B rows.

* Separately let the integer line index vary over every
  lift of a lower key. Check whether its quadratic term
  vanishes at the residual precision, allowing one strip
  per slot and low key. Compare a valuation-dependent
  precision to the fixed-slot comparison in the [joint
  lattice calculation](prime_norm_half_batch.md).
* On signed boxes at \(k=7,8,9,10\), with dyadic step
  parameter \(t=k-4\) and normalized slot stride
  \(3\cdot2^t j,\ j=1,2,3,4\), check lower and upper
  origins, repeated anchors, odd and even strides,
  either axis, opposite parity, both odd coefficient
  types and nonunit first coefficients. Compare each
  recovered record and every clipped key to direct signed
  scans and independent positive counts. Include a zero
  complementary coordinate and the singular fallback.
  Reject an equality on any discrepancy. Test losing a
  root sign, the affine correction and the integral inverse.
* For \(k=8\) take three rows of widths eight, four, four
  and all \(4^3\) combinations of four low origins at each
  stride. Compare the full 45-bit mixed words with the
  positive count control. Check the inverse schedule and
  the signed square-root classes on complete small rings.
  Use rational bounds for the physical operation counts.
  These are exact comparisons without label training,
  inferred prime frequencies or large-prime tests.

## Result

For \(\ell=r+s\bmod2^{k-3}\), one supplied key needs
at most **one common dyadic square root and seven plane
strips** over all \(2^{23}\) slots, apart from one
singular residue modulo \(2^{45964765}\). Evaluate
that residue by direct integer square tests. The
full real-line schedule, including the exceptional
tests, takes fewer than \(.417980014\cdot2^{k-3}\)
strips or square tests. The shared-root scan at a
lower precision takes fewer than
\((.75+2^{-4600000})2^{110730968}\) such calls.
The [three-coordinate method](prime_norm_half_batch.md)
still has the smaller cost exponent.

### Exact clipping and one signed square

Write \(x=4r+1,\ y=16s+3,\ N=4x^2+3y^2\).
The [signed box](prime_norm_half_quotient.md) contains
one sign choice for each positive representation.
For a primitive pair \((a,b)\) put
\[
 C=b^2+12a^2,\quad P=16\ell+4a+3b=4ax+by,\qquad
 \theta=bx-3ay,\qquad E=(CN-3P^2)/4 .
\]
Then \(\theta^2=E\). Given a root, invert by
\[
      x=(3aP+b\theta)/C,\qquad y=(bP-4a\theta)/C .
\]
Require both quotients integral, \(x=1\bmod4\),
\(y=3\bmod16\), the requested line and the exact norm.
For a row with maximum label \(N_*\), intersect the
key progression with
\[
          |16\ell+4a+3b|\le\lfloor\sqrt{CN_*/3}\rfloor .
\]
Its real length is \(\sqrt{CN_*/3}/8\).
For each integer line use the symmetric bound
\(|\theta|\le\lfloor\sqrt{(CN_*-3P^2)/4}\rfloor\).
These bounds are sharp on the underlying real ellipse.

Let \(t=117521795\). All [fixed-law labels](prime_norm_prefix.md)
agree modulo \(2^{t+5}\). For \(p\le t\) set
\(w=p+3\). The low square \(E\bmod2^w\) is identical
over every row, every slot and every integer lift of
\(\ell\bmod2^p\). For one separately supplied label
the following also works at larger \(p\).

In a regular class write \(v_2(E)=2\nu,\ m=w-2\nu\ge3\).
Require \(E/2^{2\nu}=1\bmod8\). Odd valuations and
impossible unit residues give no points. Use direct
square tests for unresolved residues near zero.
For a regular residue choose the one root with odd
part \(1\bmod4\), writing
\[
 \theta_0=2^\nu(1+4z),\quad
 2z^2+z=(E/2^{2\nu}-1)/8\bmod2^{m-3},\qquad
 q=w-\nu-1.
\]
The odd difference quotient gives that root by
precision doubling. Every possible \(\theta\), up
to sign, is uniquely \(\theta_0+2^q j\). Allow
negative \(j\) and restore both signs only at an
exact root. Zero is counted once. Testing just the
positive part of this progression can lose solutions.

Let \(E(i)=e+fi+gi^2\) be the target square on a
contiguous interval of indices starting at zero,
with \(2^w\mid f\) and \(2^w B\mid g\) for
\(B=2^{m-1}\). The necessary strip is
\[
 \left(\theta_0/2^\nu+B/2\right)j
   =(e-\theta_0^2)/2^w+(f/2^w)i\pmod B.                   \tag{1}
\]
This follows by replacing \(j^2\) by \(j\) modulo
two after dividing the square equation by \(2^w\).
The coefficient is odd. For a fixed line, \(i\)
is the slot index and \(g=0\).
If the integer \(j\)-span is below \(B\) and its
product with the index span is below \(B\), use
[two modular minima](prime_norm_half_rows.md) to
locate the endpoint indices. The candidates are
collinear by the determinant bound. Substitute the
resulting rational \(j(i)\) in the exact square,
requiring divisibility and both clips. The polynomial
has at most two roots since either \(g<0\) or \(g=0\)
with nonzero linear stride. Empty and singleton strips
are handled directly. If either span test fails, direct
squares always suffice.

### Dyadic line schedule

Opposite parities of \(a,b\) give \(\theta\) odd.
Every integer line admits a low square. To see this,
start with an arbitrary signed point on that line
using primitivity. Its norm is \(31\bmod32\), so
\(E=1\bmod8\) at the requested label too.

For both coefficients odd, \(\theta=b-a\bmod4\).
If \(b-a=2\bmod4\), \(E=4\bmod8\). The condition
\(E=4\bmod32\) admits one in four lines.
If \(b=a\bmod4\), \(H=E/8\) is integral. In both
cases the polynomial after subtracting the fixed
residue from \(E\) and dividing by eight has the form
\[
  H_0-3(4a+3b)\ell-24\ell^2 .
\]
It is a permutation at every dyadic precision. Thus
in the second case the lines for \(\nu\ge2\) are
given by a **single progression** at each valuation,
\[
        H=2^{2\nu-3}\bmod2^{2\nu}.
\]
Invert these targets by precision doubling. For a
cut \(h\) with \(2h-3\le p\), the entire tail
\(\nu\ge h\), including zero, lies in the one
progression \(H=0\bmod2^{2h-3}\). This generates
the possible lines without scanning empty keys.
The regular density sums to at most
\(\sum_{\nu\ge2}4^{-\nu}=1/12\).
This describes the dyadic screen before any odd
wheel restrictions.

### Terminal cost

At \(p=t,\ C=13,\ a=b=1\), the span of \(j\) is
at most \(\sqrt C\,2^{k-q}\), \(k=166096420\).
Thus \(3\nu\le2w-k-26\) suffices for (1) at all
row widths. Take \(h=22982384\). The tail has
modulus \(2^{45964765}\). On every other permitted
line one strip recovers the full progression.

For A put \(u=1\) and for each B put \(u=1/2\).
With \(n=2^{22}\) the fixed sampler gives
\[
 N_*/2^{2k}<e_u=\tfrac{255}{256}(u-1/n)+2^{-27}+2^{-55}.
\]
The last term covers origin rounding, the anchor
interval and the additional slope word. The real
length in units of \(L=2^{k-3}\) is at most
\(c_u=\sqrt{13e_u/3}\). This is below 2.078 for A
and 1.470 for B. At a supplied key modulo \(L\) there
are therefore at most three lifts for A and two for
each B. Seven strips cost at most fourteen modular
minima, seven exact equation solves and 28 inverse
sign checks. At modulus \(2L\) there are at most four
strips in total. A terminal tail key instead needs at
most \(5n\) direct square tests. All lifts of the key
use the same low square.

Over all terminal keys the regular work per row is
at most \(Lc_u/12+h\) strips, with \(c_u/12\)
below .173133002286 for A and .122423505828 for B.
The tail costs at most
\(un(1+Lc_u/2^{45964765})\) direct square tests.
These give the stated total. Visit lines grouped by
\(\ell\bmod2^t\) for fewer than \(2^t/12\) regular
root and inverse preparations shared over the three
rows. The \(h\) schedule inversions are additional.
Streaming in this order needs only polynomial space.

For the same real envelope, before odd restrictions,
the leading ratio to the \(s\)-axis scan is
\(\sqrt{13}/12\), or a 3.328-fold reduction.
This leading dyadic coefficient is minimal over fixed
primitive projections. Mixed parities have \(C\ge1\)
and density one, both odd have \(C\ge13\) and
density \(1/4\) or \(1/12\). The minimum in the last
case is attained by \((1,1)\) and its negative.

### Grouping the real lifts first

For a supplied key of \(b_0\ge p\) bits write
\(\ell=\ell_0+2^{b_0}i\) starting at the first clipped
lift. Fix a slot. Now the square changes by
\[
       -24P_0\,2^{b_0}i-192\,2^{2b_0}i^2 .
\]
The quadratic term vanishes at the entire precision
of (1), since \(v_2(192)+2b_0\ge w+m-1\).
The affine coefficient after dividing by \(2^w\) is
\(-3P_0\,2^{b_0-p}\). This gives a second strip,
now over all integer lifts at one slot. Each setup
can serve either orientation of the index.

At \(p=b_0\), the two spans are bounded by
\[
  \sqrt{Ce_u/3}\,2^{k-3-p},\qquad
  \sqrt{Ce_u}\,2^{k-q}.
\]
Their product is below \(B\) if
\[
         2^{3p-2k+7-3\nu}> Ce_u/\sqrt3 .                 \tag{2}
\]
The same bound suffices for larger \(b_0\) when
the \(j\)-span itself fits. For \(p=t,\ \nu\le6790849\)
both tests hold. Each such key can take the smaller
of its real lift count and the row width as a strip
count. Comparing the two complete envelope bounds
\(Lc_u\) and \(un2^{b_0}\), both rows cross from
grouping to individual lines between \(b_0=k-24\)
and \(k-23\). For higher valuations the earlier
terminal rule is still available.

For a full individual-slot scan choose \(p=P_*+\nu\).
The smallest integral \(P_*\) meeting (2) in this
box is 110730946 on A and 110730945 on B. Through
\(2\le\nu<30000000\) the \(j\)-span fits and
\(q=P_*+2\) is constant. At each valuation there
are \(2^{P_*-\nu}\) keys, hence fewer than
\(2^{P_*-1}\) strips per slot. Up through \(p=t\)
all low roots and slopes of (1) can be prepared once
per such key across the row, with slot-specific
intercepts. The remaining larger precisions require
the individual label, costing fewer than
\(2^{P_*-(t-P_*)}\) additional setups per slot.
The last tail takes fewer than \(2^{106096422}\)
direct real-line square tests per slot. This gives
the stated three-quarter bound against the
[fixed-slot reference](prime_norm_half_batch.md).
The counts refer to different arithmetic operations.
Neither includes a speed estimate for a physical
modular reduction or exact square root.

### Follow-up test for very large coefficients

The ordinary line widths grow with the length of the
chosen projection. Combine the integral inverse with
the residual strip before solving, retaining both
signs separately. Predict that the extra odd modulus
cancels this width growth for a supplied terminal key.
Check coefficients through 71 bits on small actual
signed boxes and compare all regular queries against
an independent scan of the first coordinate. Include
a zero component, even second component, large common
bit prefixes, a negative projection and missed keys.

For **any size of primitive coefficients**, two strips
per slot suffice for a supplied terminal key in a
regular class with \(\nu\le22982390\). The operand bit
lengths still depend on the direction. Choose \(au+bv=1\).
All integer points with the given \(\ell\) have
\((r,s)=(u\ell,v\ell)+d(b,-a)\), hence exactly
\[
 \theta=b-9a+4(bu-12av)\ell\bmod4C .
\]
For each sign of \(\theta_0+2^qj\), impose this affine
congruence in the lift index and \(j\). The power of
two in \(4C\) is at most 64. Indeed \(C\) is odd for odd
\(b\), while for even \(b\) the number
\((b/2)^2+3a^2\) is odd or four modulo eight.
Check its dyadic part by comparing constants.
Combine the remaining condition on \(j\) with (1)
by the Chinese remainder theorem at modulus
\(B C_{\rm odd}\), where \(C_{\rm odd}\) denotes the
odd part of \(C\). Apply the strip to the lift index
at \(b_0=k-3,\ p=t\). Its span is at most
\(\sqrt{C/3}\), and the other span is at most
\(\sqrt C\,2^{k-t-2+\nu}\). After division by
\(BC_{\rm odd}\) their product is bounded by
\[
       \frac{16}{\sqrt3}\,2^{k-2t-4+3\nu}<1 .
\]
The second span alone satisfies the same strict
bound using \(\sqrt C/C_{\rm odd}\le4\).
This costs at most \(2^{24}\) strips over the whole
schedule for such a key. For smaller coefficients use
the earlier real-line method when cheaper. At higher
valuation the unconditional fallback is explicit real
lifts and slot tests. This extension uses only the
integral inverse, independent of any wheel test.

The valuation for a [packed pair](prime_norm_half_project.md)
is often known exactly. Write the displacement as
\(2^j(c,d)\) with both \(c,d\) odd. If \(2j+1<t\),
subtract the two normalized norms and divide by
\(2^j\). With \(X=4r+1,\ Y=48s+9\) at the first point,
\[
 Xc+Yd=-2^{j+1}(c^2+12d^2)\pmod {2^{t-j}} .
\]
Thus the left side has valuation \(j+1\). Any common
primitive key forces \((b,-a)\) proportional to
\((c,d)\) by an odd unit modulo \(2^{k-3-j}\).
Consequently \(\nu=v_2(bX-aY)=j+1\) for every such
direction, including a direction chosen after the pair.

### Replays and calendar

Run [prime_norm_half_oblique.py](prime_norm_half_oblique.py)
with the [single-thread settings](prime_norm_half_jump.md).
The 4,032 square residues and 7,560 line classes passed.
On 288 direction and progression panels, all 1,017
records matched in both orientations, including 1,728
projected lists at three precisions. The integer-line
test made 10,533 strip calls. Restoring the opposite
sign recovered 511 records. There were 1,231
nonintegral inverse attempts and 332 square contacts
requiring the affine correction. A planted point at
\(N=1183,\ (a,b)=(1,-3)\) exercised zero. An extra
precision bit on the lift index passed 21,883 strips.

The first 256 mixed words used only fallback and
empty tests on the tiny grid. A follow-up increased
\(t\) from 4 to 10 and exercised 670 strips on 256
more words. A first variable precision replay passed
the equalities but failed its coverage requirement
because the lines were too short for multiple lifts.
At \(P_*=6\) with a tail starting at four, the
128-position replay covered 1,899 strips, 221 with
multiple lifts, and 847 direct tail lines. Another
case with four distinct starts in a single low class
used 39 setups on the largest row and zero additional
ones on the three shorter rows. All exact answers
agreed with independent positive counts. The large
directions gave 581 tested keys and 288 true points
against the independent coordinate scan. Of 540
strips, 179 needed the extra odd modulus. A further
21 keys were outside the toy cutoff of valuation three.

Six low-priority M4 runs used **3.01 CPU seconds**,
3.31 summed wall seconds and 59,670,528 bytes peak
RSS. No GPU, cloud or physical prime tests. This
checks exact arithmetic without estimating enrichment.
The [fixed-law model](prime_norm_half_quotient.md)
has over \(2^{k+377}\) eligible prime anchors per
slot and slope under Dirichlet GRH with zero prior
exclusions. Its .5024741660 conditional floor needs
the answer inside 16,196,707–17,719,841 seconds after
setup, inputs, slot work, 75 reserve days, a T4
primary and independent signed replay, with .002002
execution loss. Even the variable schedule explicitly
visits \(2^{110730944}\) valuation-two keys per A slot.
The [direct extrapolation](prime_near_precision.md)
remains 139,017–159,354 years for 50% on one M4
thread and one T4. The remaining issue is evaluating
many different strip intercepts together.
