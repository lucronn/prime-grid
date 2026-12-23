# Rejecting empty signed-norm boxes before a solver call

## Protocol · December 20, 2026

Use the [same-band law](prime_norm_window_wheel_sameband.md)
with one six-coordinate query per ordinary word and panel.
Keep the full original relaxation, including spurious witnesses,
and the same rank, unit, score, overrun, proof and replay costs.
The [earlier timing control](prime_norm_window_wheel_bandpilot.md)
found little benefit in changing visitors on empty boxes.

1. Try signed centered multiples of the affine energy and two
   floor sums for exact intersection with the rank progression.
   Use multipliers 1 through 16. Test whether even the smallest
   square interval always covers a period on ordinary words.
   Check the gcd of the quadratic coefficients and the stronger
   test using the actual continuous norm and small moduli.
2. Give each of the five spatial coefficients and the signed
   rank coefficient its own weight equal to its interval span.
   Use stock FLINT reduction on that row and the six diagonal
   rows of modulus times weight. Test each nonzero reduced row
   against the required residue. A failed interval certifies
   emptiness. Pass everything else to the identical isl visitor.
   Validate exact row identities, handle nonunits and include
   every failed prefilter and all solver work. A reduction that
   returns long rows costs time and gets zero rejection credit.
   Independently derive a sufficient physical width by Minkowski
   and bound the pass probability over the carry, unit and seed
   conditional on the rows. Require a certified pass cap under
   .10 for a row meeting the bound. Charge finding such a row.
3. Compare complete outputs to [the direct signed-norm oracle](prime_norm_window_wheel_bandpilot.py)
   on its 16 tiny and 12 width controls, empty and planted.
   Include the raw coefficient calculation from the supplied
   word in each timed arm. Vary both the variable spans and the
   coefficients in a separate group. Use \(b=6,10,14,18\),
   \(\log_2 U=9b+45\), \(V=UR,\ W^2=V/2,\ T=4VW\),
   \(n=\log_2 V-7,\ P=5\), the largest \(J=1\bmod30\)
   below \(2^n/5\), and 488,726 ranks. Use the actual weighted
   bounds, a first-band origin plus \(B\), and the two words
   \(\lfloor U/7\rfloor,\lfloor 3U/11\rfloor\). Draw seed
   and slope using Python Random(314). This miniature tests
   the reader, with no assumption that every rank gap is a unit.
   Guard against coordinates beyond the visitor's signed long.
   Alternate method order. Require equal sets and at least half
   the scaled empty cases rejected with lower pooled CPU for
   a pilot win. Include the direct multiplier check as a separate
   control, outside both main timing arms.
4. Verify the conditional projected law by exhaustive small
   examples, including a nonunit multiplier, a wheel prime lost
   on projection and a bad comparison using an unconditioned
   uniform law. Run one low-priority offline M4 thread, no cloud,
   GPU, fitting or full-width inputs. Target two CPU seconds for
   the paired test, retain the 100,000-operation limit per isl
   request and report failures. A limit is inconclusive. No
   production timing or discovery credit from miniature speed.

## Result

The weighted interval rejected all eight scaled empty boxes.
It took **2.920 ms** pooled, compared with **1,934.933 ms**
for the same answers from isl alone. This is a 99.849% saving
or 662.65× **against that visitor on eight empty inputs**.
The planted group cost 16.20% more. Even a guaranteed row
for every production input still requires processing
\(U=2^{99657846}\) different coarse words.

### Why local checks fail

Write \(m=R^2PJ\), with
\((1-2^{-40})UR^3/128<m\le UR^3/128\).
Use the [weighted ordinary bounds](prime_norm_window_wheel_sameband.md).
The first square coefficient \(a=2\ell_1^2\le2\sqrt6 U\)
has
\[
 aH_1^2\ge .16(165/166)^2 UR^3>20m.
\]
Even the centered coefficient of \(k a\) for
\(1\le |k|\le R^3/4096\) therefore spans an entire period
after multiplication by the free square range. Exact rank
intersection by two [floor sums](prime_norm_window_wheel_shortgate.py)
cannot help that interval test. Nor does the global gcd
help. Every odd prime sees an invertible change of basis
of the primitive form \(2x^2+9z^2\). At least one of the
two basis vectors has odd vertical coordinate. Consequently
the two square coefficients and the cross coefficient have
gcd one.

The continuous norm itself already spans the clipped interval.
The shifted center has weighted length at most
\(3U+.4URW/83<.005URW\) by the two ordinary bounds.
Thus \(E(0,0)<0\). The larger endpoint on the first axis
is at least \(E(0,0)+aH_1^2\), greater than
\((-1.071/9+.16(165/166)^2)UR^3>m\).
Every rank target lies between these values.

For the relaxed monomials every modulus \(d\le H_2^2+1\)
passes separately, because the three free ranges cover
all residues and the gcd is one. For the actual quadratic
and \(d\le2H_2+1\) with prime factors at most \(2^{25}\),
there is also a solution modulo \(d\) in the box. To see
this, write \(u,v\) for the two linear coefficients,
\(q,t\) for the two vertical basis coordinates, and
\(o_x\) for the horizontal centered origin. Then
\(ut-vq=4o_x+1\). At two at least one derivative is odd
and the actual polynomial is onto modulo two, since
its two effective coefficients are \(u+q,v+t\bmod2\)
and cannot both vanish. Lift one bit at a time. At three
the vertical polynomial \(9z^2-2z\) is bijective with
unit derivative. At any remaining prime the transformation
to the two signed coordinates is invertible and
\[
 17+72F(x,z)=(12x+3)^2+2(18z-2)^2 .
\]
The wheel makes the target a unit. Two sets of
\((p+1)/2\) possible residues intersect, and some derivative
is nonzero, so the representation lifts. Combine by CRT
and use the two full residue ranges. If \(H_2<K\) then
\(\ell_1<(10c_*/\sqrt3)KW/R^2\). The
[slope census](prime_norm_window_wheel_skipblocks.md)
bounds the exceptional fraction by \(450K^2/R^3\).
This argument applies to one modulus or to a combined
modulus within range. The linear and nonlinear modular
tests here do not enforce the final equality.

### A short weighted row

Write the spatial energy as \(c_0+\sum_{j=1}^5 a_j x_j\),
and take \(a_6=-R^2PD,\ x_6=i\). The target is
\(t=R^2(h_0+PA)-c_0\bmod m\). For coordinate intervals
\([l_j,h_j]\) use spans \(d_j=h_j-l_j>0\). Form the
integer lattice generated by
\[
 (a_jd_j)_{j=1}^6,\qquad m d_j e_j\quad(1\le j\le6).
\]
Its determinant is \(m^5\prod d_j\), because the first
row has order \(m\) modulo the diagonal lattice. For
a nonzero row \((b_jd_j)_j\) with \(b_j\equiv k a_j\bmod m\)
compute the exact minimum \(L\) of \(\sum b_jx_j\)
over the box. With \(S=\sum |b_j|d_j\), reject if
\[
                         [kt-L]_m>S .
\]
This is necessary even for a nonunit \(k\). The replay
checks the relation entry by entry. A failure to reject
always invokes the complete visitor. No rounding or
probability estimate is used to discard a site.

The cross-polytope of 1-norm radius \(S\) has volume
\(2^6 S^6/720\). By Minkowski and discreteness a row exists
with \(S^6\le720m^5\prod d_j\). The five spatial spans
have product below \(.000017188316 R^{12}\). The rank
span is 488,725 and \(10b-n=-38\), so
\[
 S/m\le(720\cdot .000017188316\cdot488725\cdot
               2^{-38}/(1-2^{-40}))^{1/6}<.052936 .
\]
Finding this row can cost an exact fixed-dimensional
1-norm minimization. The test program instead takes
stock FLINT rows and checks the achieved widths.
As a constructive alternative a size-reduced basis with
Lovász parameter .99 and size bound \(1/2\) gives
\(S\le\sqrt6(.99-.25)^{-5/4}\det(\Lambda)^{1/6}\)
by the successive Gram–Schmidt length inequalities.
This gives \(S/m<.063105\). Charge reduction and exact
checks, including any repair required for this guarantee.

### Projection onto the wheel

Condition on \(F_c\bmod U^2\), the coarse word and \(D\).
The choice of row uses only these inputs and the fixed
parameters. The remaining carry makes \(-c_0\) uniform
modulo \(R^2\). The identity
\[
 17+72F(P_c)+72U^2t\equiv r_0\pmod P
\]
then gives exactly one forbidden residue per wheel prime.
The uniform \(A\) supplies the remaining independent
residue modulo \(J\). Thus \(t\) is uniform on all permitted
residues before finite-seed and collision debits. Conditioning
on the complete prefix or on a successful search could
destroy this law.

Let \(g_0=\gcd(k,m),\ q=m/g_0,\ P'=\gcd(q,P)\).
After division by \(g_0\), multiplication by \(k/g_0\)
permutes the allowed classes up to relabeling and only
the primes in \(P'\) remain. For \(S<m\) some quadratic
coefficient must be nonzero in the chosen row modulo
\(m\) by primitivity. Its magnitude is at least \(g_0\).
Hence \(q\ge H_2^2m/S\). On the Minkowski bound
\(q>130138\). Inclusion–exclusion on the closed interval
of length \(S/g_0\) gives
\[
 \Pr(\text{pass})\le S/m+
     2^{\omega(P')}/\big(q\varphi(P')/P'\big).
\]
With at most five wheel primes the error is below
\(32\cdot85085/(46080\cdot130138)\), and with at least
six it is at most \(64/829440\). Thus the pass cap is
**.053391**. For the size-reduced alternative use
\(q>109160\), giving a cap below **.06365**.
These are marginal expectations. A common seed can
correlate many passes. Retain the full previous solver
work allowance for a probability guarantee, and add
up to \(16U\) row constructions and tests. No calendar
saving follows from the expected rejection fraction alone.

### Matched CPU measurements

| Inputs | Empty / all | Rejected | isl ms | Weighted + fallback ms | Time saved |
|---|---:|---:|---:|---:|---:|
| Tiny | 6 / 16 | 1 | 34.721 | 34.914 | −.56% |
| Fixed radius, empty | 6 / 6 | 5 | 45.704 | 3.199 | 93.00% |
| Fixed radius, planted | 0 / 6 | 0 | 18.190 | 21.137 | −16.20% |
| Growing spans | 8 / 8 | 8 | 1,934.933 | 2.920 | 99.849% |

The small multiplier control rejected zero of 36 boxes.
The direct signed-norm reference, native solver and
filtered solver agreed on all 114 tiny linear witnesses
including four genuine sites and all six planted sites.
In the growing group the two \(b=6\) controls had
\(H_2=35,73\), below the production thick cutoff. The
other six had \(H_2\) from 2,200 to 18,409,795. The eight
minimum width ratios ranged from .022913 to .034146
to six decimal places with lower endpoints truncated.
Six of their eight selected multipliers were nonunits.
All eight achieved the determinant target. These fixed
controls give no sampling interval for physical throughput.
The generic visitor is a particularly expensive comparison.
A separate comparison to the [existing direct coset traversal](prime_norm_window_blocks.py)
is needed.

The [program](prime_norm_window_wheel_emptybox.py)
checked 40 complete projected distributions, 28 different
from uniform on the full projected ring. Independent
prime-researcher review reproduced the bounds and checked
11,760 actual modular targets on all 48 low words of
the two miniature grids, using moduli through 32 with
prime factors at most five. All 192 inert controls at
\(5\parallel N\bmod25\) failed to represent. Its
separate \(R=2,P=35,J=11\) check obtained 1,056
allowed targets and the correct multiplicities for 17
multipliers. The independent run took .12 CPU and .14
wall seconds, peak RSS 22,200,320 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B prime_norm_window_wheel_emptybox.py
~~~

This run took 2.30 CPU seconds, .30 over the planned
target, and 2.44 wall seconds, peak RSS 39,043,072 bytes.
The [prior paired reader](prime_norm_window_wheel_bandpilot.py)
reproduced 743 split calls and the same complete outputs
after extracting shared coefficient and request functions,
in .72 CPU and .74 wall seconds, peak RSS 28,196,864 bytes.
All runs were local M4, single-thread and low-priority.

At 16 panels of 488,726 retain the [previous .500000097092
conditional floor](prime_norm_window_wheel_sameband.md)
only if the entire service fits 19,760,273.640941 seconds
after the guarded proof, independent replay and other
charges. No evidence places \(2^{99657846}\) setups in that
budget. Next test sharing one reduction across many panels
by sharing the rank slope and repricing its dependence.
