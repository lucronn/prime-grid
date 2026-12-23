# All rank labels in one band, with no cropped bits

## Protocol · December 20, 2026

Use the [shared-unit wheel](prime_norm_window_wheel_sharedunit.md)
through \(2^{25}\), but take **zero rank stride** in the
norm label and let the affine high word distinguish every
rank. Require all labels in the original first band above
\(X\). Compare the [relaxed conic](prime_norm_window_wheel_liftrelax.md)
against separate rank bands on the same wheel, and give
context against the older [five-coordinate study](prime_norm_window_blocks.md).

* Take \(V=2^{110730935},\ W=T/(4V),\ W^2=V/2\),
  \(K=1907,\ n=110730928,\ J=1\bmod6P\) the largest
  such integer at most \(2^n/P\). Use one random wheel
  unit per panel. The rank-dependent part of the label
  is now \(t_i=h_0+P[(A+iD)]_J\), \(A,D\) independent
  uniforms modulo \(J\). Check odd and even gaps, zero
  and nonunit slopes, missed residues and the price of
  requiring distinct ranks. Check that the previous
  conditional prime cap and deficit still suffice even
  though ranks and panels can address the same label.
  Charge duplicate or aborted cases explicitly.
* Write the lifted energy as in the previous seven-variable
  construction. Seek **one congruence in six variables**
  with a single interval on energy for exact rank membership.
  A bounded integer search must give a point or report
  emptiness. On a witness, partition at the first differing
  coordinate into at most twelve boxes. Compare the number
  of search calls with bit-by-bit bisection. Include all
  spurious lifted points, empty boxes and thin classes.
  Use a tighter radial bound from \(N<1.071X\). Seek total
  ordinary search calls at most \(17U\), \(U=V/2^b\), at
  16 panels with \(H=488726\). Try \(b=11073080\)
  through 11073090. Require a class exponent below
  99,657,852 with explicit work-tail debit. Test both
  \(2^{-32}\) and \(2^{-22}\) and retain the other
  \(2^{-32}\) reserve. Check predecessor and endpoint
  at the .50 crossing under both losses.
* On two small complete laws verify affine pairs and
  target membership, including bad periods, every wrap,
  a nonunit slope and duplicates. Enumerate miniature
  signed coordinates directly and test the entire
  lifted feasible set on at least two full boxes with
  a deliberately simple search oracle. Require exact
  agreement of true points, counterexamples on deleting
  the energy interval or monomial checks, and the
  search-call bound even with clustered outputs.
  No timing credit from the oracle. Model one T4 plus
  one M4 thread, the full guarded proof and independent
  replay, all previous setup charges and 75 reserve days.
  Use one offline low-priority M4 thread below two CPU
  seconds with no cloud, GPU or fitting.

### Before replay

Test the independent tighter bound using the actual
ellipse. Set \(A=RW\). Projecting the radius onto a
Gauss basis of lengths \(\ell_1,\ell_2\) should give
\(|X|\le\lfloor .4A/\ell_1+.5\rfloor\), and likewise
for \(Y\). Handle \(\ell_1<256W/R^2\) by fixing each
possible \(Y\) and solving an integer quadratic per
rank. Seek a thick box smaller than \(2^{-11}R^{12}\).
Also price one optimization per output and one last
failed optimization by minimizing the injective linear
mixed-radix index. Keep the twelve-way witness split as
primary. Check every floor and use the same bounds on
both overrun choices. Use the original wider cap on
the unshifted wheel as a conservative control.

For the miniature geometry use \(U=16,32,\ R=2\),
\(P=5,\ J=7,11\) and five ranks, including a zero
slope. Use fixed index bounds of one or two units on
selected boxes and test their exact inverse images.
Test \(J=49\) for a nonzero nonunit. Select no cases
by observed primality. Treat a rank collision as a
lost draw at full width.

### Metric refinement before testing the miniature

Compare the Euclidean box to one with squared length
\(x^2+9z^2/2\), using the integer dot product multiplied
by two. The exact ellipse after shifting by \(1/4,-1/9\)
has that metric. Its lattice area becomes
\(3U/\sqrt2\). Increase the thin threshold to
\(1024W/R^2\) for this branch. Require the product
bound \(2^{-15}R^{12}\) on every remaining box.
Test both Gauss reductions on the miniature. Use
the exact angular area in the physical constants. For
pricing compare the previous safe prime and proof caps
to retaining the same lower rate but putting the new
\(n\) into the conditional Brun–Titchmarsh denominator.

## Result

At **16 panels of 488,726 ranks**, the conservative .50
floor is .500000097092 including a \(2^{-22}\) work
debit. One six-coordinate search per ordinary word and
panel, plus the searches needed to list outputs, gives
a cap of \(16.75U\) calls for \(U=2^{99657846}\).
Each call involves very large coefficients. Literal
traversal is still physically prohibitive.

### One band and an odd period

Keep the [shared-unit definitions](prime_norm_window_wheel_sharedunit.md)
of \(T,X,B,M,P\) and the common random 110,729,000 bits
\(v_0\). Draw independent 1,907-bit panel digits \(c\).
For \(V=2^{110730935},\ n=110730928,\ V^2=M2^{1907}\),
put
\[
 F_c=(X+12B-16)/72+Bv_0+Mc,\qquad
 N_i=17+72(F_c+V^2t_i),\quad 0\le t_i<2^n .
\]
All labels lie between \(X\) and \(1.071X\), hence have
exactly 100,000,000 digits. Keep the wheel through
\(2^{25}\) with no further strikes. Use
\(J=1+6P\lfloor(2^n-P)/(6P^2)\rfloor\), so the omitted
fraction is below \(6P^2/2^n<2^{-13925084}\).
Every prime dividing a nonzero rank gap divides \(6P\).
Thus **all** gaps are invertible modulo \(J\).

Take a uniform unit \(r_0\bmod P\) and independent
uniforms \(A,D\bmod J\) per panel. Set
\[
 h_0=[(r_0-17-72F_c)(72V^2)^{-1}]_P,\qquad
 t_i=h_0+P[A+iD]_J .
\]
The label has unit residue \(r_0\). The shift \(h_0\)
may be zero. Conditional on \(F_c,r_0\), any pair of high
indices is independent uniform by the determinant equal
to their rank gap. A collision within a panel requires
\(D=0\), even when \(J\) is composite. Across panels a
collision requires equal \(c\). Charge all such draws
by \(16/J+120/2^{1907}\). Generate 62,333,125 bits per
affine seed and 48,403,047 per unit and reduce into the
respective ranges, costing at most \(2^{-128}\) in total
variation per input. Charge \(2^{-110}\) each for seed
bias and collisions. The original first-band count less
the omitted tail gives over \(2^{221461835-27}\) distinct
attainable prime lifts per rank under Dirichlet GRH.
Ranks draw from the same supply.

### Discovery and proof floor

The conditional prime probability \(q\) at a fixed panel
digit and unit is common to all ranks. Interval
Brun–Titchmarsh at step \(72V^2P\) gives
\[
 q\le Q_1=\frac{6G_{\rm hi}}{(n-48402919-1)\log 2}
\]
where \(G_{\rm hi}\) bounds \(P/\varphi(P)\). Keep
the older larger cap at \(n=110730916\) as a control.
For a rank pair use \(q^2\le Q_1 q\), then average
the unit and the digit before applying the
[prefix deficit](prime_norm_window_wheel_prefix.md) at
the original rank zero. This applies to every rank here.
Use the [high-wheel lower rate and debits](prime_norm_window_wheel_highfilter.md)
including all false marks, Hamming tail and guard.
With \(a_H=Hp_*(1-(H-1)Q_1/2)\) and \(g=16\) the
[39-bit continuation](prime_norm_window_wheel_rowword.md)
before charging any aborted draw gives the net bound
\[
 \min(2/3,1-(1-a_H)^g)-.002002-2^{-d}-2^{-32}
       -2^{-800}-2\cdot2^{-110}-gH d_* .
\]
Here \(2^{-d}\) bounds the output overrun probability.
The 15-panel endpoints fail. The predecessor and first
passing integer at 16 panels are as follows.

| Cap | \(d\) | First \(H\) | Before | After |
|---|---:|---:|---:|---:|
| Earlier | 32 | 488726 | .499999998696 | .500000335278 |
| Earlier | 22 | 488726 | .499999760510 | .500000097092 |
| New | 32 | 488725 | .499999698762 | .500000035346 |
| New | 22 | 488726 | .499999797160 | .500000133742 |

On one T4 and one concurrent M4 thread keep 75 days,
4,999,095.757407 projected seconds for one guarded
base-3 proof and independent base-6 replay, one CPU
second, 9,400 seconds for the wheel and again per unit,
9,411 per panel and .0010043 per rank. Generate the
359,983,533-byte tape at 1 GB/s and transfer it plus
eight bytes per rank and reply at 320 GB/s. At 7,819,616
positions that leaves 19,760,273.640941 seconds or
2.527013301 per position for every remaining operation.

### One congruence and one energy interval

Take \(R=2^b,\ U=V/R,\ W=T/(4V)\). Then
\(W^2=V/2,\ U\mid B\mid U^2\mid M\).
Use the [centered coarse lift](prime_norm_window_wheel_liftrelax.md)
at modulus \(U\) with Gauss basis \(b_1,b_2\).
Write \(F(x,z)=2x^2+x+9z^2-2z\),
\(P_c=(x_0,z_0)+A_cb_1+C_cb_2\) with centered
\(|A_c|,|C_c|\le U/2\). The residual
\[
 E(X,Y)=(F(P_c+U(Xb_1+Yb_2))-F_c)/U^2
\]
has integer coefficients. Replace \(X^2,XY,Y^2\)
by independent \(S_1,S_{12},S_2\). Retain the full
signed coefficients. Use rank \(i\) as the sixth
coordinate and impose
\[
 0\le E<R^2PJ,\qquad
 E\equiv R^2(h_0+P(A+iD))\pmod{R^2PJ}.
\]
The interval makes the residue exactly the selected
energy. Integer column operations reduce the row to
one gcd and zeros. Solve this scalar congruence or
detect emptiness. Substitution of its arithmetic
progression into the inequalities leaves six integer
variables. For each output check all three monomials,
the original bounds and the exact label and norm before
toggling its rank.

### Bounding the five spatial intervals

Use \(\|(x,z)\|_*^2=x^2+9z^2/2\), with integer inner
products after doubling. The lattice area is \(c_*U\)
with \(c_*=3/\sqrt2\) or 1 in the Euclidean control.
Let \(\ell_1\le\ell_2\) be its reduced lengths.
Since
\[
 \|(x+1/4,z-1/9)\|_*^2=(17+72F(x,z))/144 ,
\]
the distance from \((x_0,z_0)\) is bounded in either
metric by \(\sqrt{1.071}T/12+4U+1<\sqrt3 T/20\).
Project perpendicular to the other basis vector,
using sine at least \(\sqrt3/2\). With \(A_*=RW\)
the centered shifts give
\[
 |X|\le H_1,\quad |Y|\le H_2,\quad
 H_j=\lfloor\alpha_j+1/2\rfloor,\qquad
 \alpha_j=.4 A_*/\ell_j .
\]

If \(\ell_1<L_* W/R^2\) take the thin branch,
\(L_*=1024\) for the weighted basis and 256 for the
control. The [slope census](prime_norm_window_wheel_skipblocks.md)
bounds these words by \(6L_*^2W^2/R^4=3L_*^2U/R^3\)
since weighted shortness implies Euclidean shortness.
For each rank fix every \(|Y|\le H_2\), regenerate
the label and solve the positive-leading quadratic
in \(X\), checking both possible roots. Since
\(\ell_2\ge c_*U/\ell_1\), the cap on \(|Y|\)
is \(\lfloor .4L_* /(2c_*)+.5\rfloor\), giving at
most 195 lines in the weighted case and 103 in the control.

Otherwise \(\ell_1\ell_2\le2c_*U/\sqrt3\) gives
\(\alpha_j\ge .4L_*\sqrt3/(4c_*)>m\), with \(m=83\)
or 44. Also \(\alpha_1\alpha_2\le .08 R^3/c_*\).
Put \(f=1+.5/m\). Use nonnegative square intervals and
\(|S_{12}|\le H_1H_2\). The product of the five interval
sizes is at most
\[
 (2f+1/m)^2(f^2+m^{-2})^2(2f^2+m^{-2})
 (.08/c_*)^4 R^{12}.
\]
The coefficients are below .000017188316 and
.000367249975 respectively. Use \(2^{-15}\) and
\(2^{-11}\) as upper bounds.

### Work cap

Condition on the start modulo \(U^2\), fixing the
lattice, centered coordinates and ranges. The remaining
\(2b\) low bits make the quotient uniform modulo \(R^2\).
Hence \(E=0\bmod R^2\) for a fixed relaxed spatial tuple
with probability \(1/R^2\). Given these bits, each
possible high target at a fixed rank has probability
below \(11/2^n\) over the random unit and seeds. Charge
all \(gH<2^{23}\) overlapping rank choices. The mean
number \(Z\) of weighted ordinary outputs satisfies
\[
 E Z<U\,2^{12+10b-n}.
\]
The control has 16 in place of 12. Only marginal
estimates are needed.

Request one witness or an emptiness result. On a witness
partition the other solutions by the **first differing
coordinate** and sign. Keep all earlier coordinates
fixed. The twelve possible children are disjoint and
exhaustive. Including empty branches gives at most
\(16U+12Z\) constructive searches. Visit nonlargest
children first and tail-process the largest. Each
recursive descent at least halves box volume, so the
stack depth is bounded by the initial log volume.

Alternatively minimize an injective linear mixed-radix
index, emit that witness and restrict to larger indices.
This gives \(16U+Z\) optimizations. Partitioning at an
arbitrary witness index also gives at most two children.
Both require longer index coefficients. The original
bisection charges \(2d_{\rm tree}Z\) extra decisions,
with \(d_{\rm tree}<12b+45<2^{27}\) from the product
of the interval sizes.

| Metric | \(d\) | Largest \(b\) by bisection | By 12-way split | By minimization |
|---|---:|---:|---:|---:|
| Euclidean | 32 | 11073085 | 11073087 | 11073088 |
| Euclidean | 22 | 11073086 | 11073088 | 11073089 |
| Weighted | 32 | 11073085 | 11073088 | 11073088 |
| Weighted | 22 | 11073086 | 11073089 | 11073089 |

Require the added calls to fit in \(U\). At \(b=11073089\)
we have \(n-10b=38\), so \(E Z<U2^{-26}\). Abort above
\(U/16\) outputs at loss below \(2^{-22}\). With
\(C_s\) for shared setup, \(C_p\) for one panel offset,
\(C_f\) for a witness call, \(C_z\) for checking one
output and \(C_e\) for a thin rank-line solve, the
sufficient service allowance is
\[
 U\left(C_s+16 C_p+16.75 C_f+C_z/16+
    3\cdot1024^2\cdot195\cdot16H R^{-3} C_e\right).
\]
Here \(U=2^{99657846}\). The disjoint
[shared-unit plan](prime_norm_window_wheel_sharedunit.md)
used \(2^{99657863}\) classes at its stated 136-bit
margin. Different work debits and bounds contribute
to the change. The [older five-coordinate plan](prime_norm_window_blocks.md)
has \(15\cdot2^{99657852}\) nominal ordinary reductions.
The new witness cap is 57.31× smaller, 98.26% fewer
calls comparing different populations and dimensions.
Equal prices per call are unverified. One nanosecond
per remaining shared setup would already exceed
\(2^{99657791}\) years on a single stream.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_sameband.py
~~~

The [replay](prime_norm_window_wheel_sameband.py)
checked 30 exact affine pair laws. Periods 8 and 9
broke the gap condition. Slope 7 modulo 49 preserved
all five labels. On 192 complete boxes with 153,144
spatial tuples, the list oracle returned 680 witnesses
in 4,328 calls. The three dependence tests retained
34 sites. Omitting the interval admitted 3,904 extra
witnesses. The 64 clustered outputs took 190 calls.
The oracle enumerates tiny lists for correctness.
Independent review verified the metric, traversal
and probability constants. One M4 run took .12 CPU
and .14 wall seconds, peak RSS 22,855,680 bytes.
No cloud, GPU, fitting or production candidates.
