# Skipping complete vertical lift classes across a shared binary line

## Protocol · December 20, 2026

Start with the [binary line](prime_norm_window_wheel_binaryline.md),
but share the low \(s=110729000\) bits of all \(v_j\).
Assume each \(v_j\) is marginally uniform, with no independence
needed for the work estimates. Price 108 panels of up to 524,287
ranks. Retain the true positive norm, rank words, clips and
complete proof and replay charges. Test against one inverse at
every supplied vertical coordinate on this identical draw.

1. Write \(M=2^{110730963+s}\). Use a **larger** congruence
   modulo \(V^2\), \(V=2^v\le2^{110730963}\), with
   \(v=110730943,110730947,110730951,110730955,110730959,110730963\).
   For each signed vertical low word use one shared horizontal
   root and one two-dimensional lattice basis across all panels.
   Test that the slope is an exact two-to-one map to the even
   residues. Count the exceptional words permitting a short
   difference vector. Require an unconditional aggregated work
   bound even for arbitrary intercepts.
2. In ordinary classes try to reject the entire lift box or
   recover one surviving pair per panel using **only short words**
   after common setup. In basis coordinates the panels change
   only \(2v-\log_2 M\) bits of two centered fractions. Reduce
   all four box inequalities to these words by rational slope
   approximation and one exact correction threshold each.
   Reject on any decision disagreeing with the long coefficients.
   On short-vector exceptions enumerate the single permitted line
   with no walk through empty vertical lifts. Charge the shared
   setup, exceptional scans, every qualifying pair, repeated
   panels and all final comparisons. Use marginal uniformity to
   bound expected work with no independence gain.
3. On two disjoint dyadic scales exhaust low words, all panels
   and both signs with small unequal clips. Compare the exact
   integer sites with direct positive norm counts or exhaustive
   signed lifting. Include zero and nonunit slopes, centered
   wraps, identical panels, opposite endpoints, empty lines,
   narrow classes and a last incomplete rank block. Check all
   inequality corners for small signed coefficients and larger
   adversarial operands. Require counterexamples to deleting the
   threshold correction, deleting exceptions and accepting the
   modular matches uncorrected. Check the full marginal count
   on complete little start laws. Use symbolic physical sizes,
   less than one CPU second on a single low-priority M4 thread,
   no fitting, physical labels, cloud or GPU. A reduction in work
   counts alone gets no credit for physical discovery time.

### Removing the exceptional panel setup before the first replay

Try the stronger rule on every slope. With a Gauss basis of
determinant \(V\), call the two determinant coordinates \(A,C\),
the second using the shorter basis vector. Put \(D=V^2/M\) and
\(h=M/V\). The projection interval for \(C\) should force a
unique centered lift. When it contains at most one value in the
common low class modulo \(h\), solve the entire remaining interval
for \(A\) just once. Otherwise predict \(|A/h|<2D^2\). Compress
the four inequalities on this larger short-word box, normalizing
by the larger coefficient and allowing the correction threshold
on either coordinate. Require **no long arithmetic per panel
until a modular pair actually survives**. Check all short-word
intervals against long coefficient tests and include the added
grid point \(v=110730941\). Compare the grid with charging
one equal cost per shared setup and full correction, at the
expectation and at a Markov tail of \(2^{-32}\).

Use the parent grid points \(108\times519443\) and
\(110\times509479\) for marginal work pricing, without
reestimating their discovery probabilities in this experiment.
For the arithmetic replay use \(V=128,512,1024\) and lift
widths 8 and 4. Exhaust the shorter marginal laws at \(V=32\)
with lift widths 4 and 2. Inspect the ordinary and exceptional
branches separately. Include all grid points with a varying
panel-specific high word and at least one duplicated word.

### Matched supplied-block timing after the exact grid

All 13,056 panel blocks passed. At \((r,v)=(33,27),(39,33)\)
take the actual binary intercept and rank formulas with \(B=V\),
\(M=V^2/1024\), 110 panels and 509,479 ranks. Use vertical
low words 0, 1 and \(V-1\), all 4,096 lifts each. Select the
first valid planted horizontal lift in increasing order in the
box for that low word and an identical panel set for both engines.
Time one modular root per vertical input followed by direct
quotient lookup against the new complete-block skip. Include
per-block setup, the lookup table or short tests and every
correction. Exclude the common creation of planted inputs.
Use both timing orders. Require exact equality of all triples
including duplicate panels. These timings measure only an
individual supplied block and carry no production speed credit.

## Result

One low vertical word now covers **all its lifts in every panel**.
The same modular root, reduced lattice and four compiled comparisons
serve the whole vector of panel starts. At \(v=110730943\) a block
contains \(2^{55365467}\) vertical inputs. Each panel uses two
1,923-bit residues and short comparisons to skip the block or
request exact corrections. The expected number of corrections
across all 110 panels is .4296875 per block averaged over all
blocks. This leaves \(2^{110730943}\) blocks, far too many for a
literal traversal.

On six planted small blocks the new method took 1.268 ms against
77.411 ms for one modular inverse per vertical input followed by
quotient lookup. This saves **98.36% of CPU, or 61.05×**, on the
supplied-block comparison. No end-to-end speedup has been measured.

### One lattice per low word

Write \(r=166096404,\ T=2^r,\ L=2^{2r-6},\ B=2^{110730963}\),
\(M=B2^{110729000}=2^{221459963}\). Use the positive norm on
the binary line with starts
\[
 F_j=(T^2+12B-16)/72+Bv_j=F_*+Mt_j,\qquad
 N_{ji}=17+72(F_j+iL).
\]
The \(v_j\) share their bottom 110,729,000 bits. Each is marginally
uniform on \(w=221461835\) bits in the expectation calculation.
The deterministic algorithm allows arbitrary high words \(t_j\),
including repeats. For \(H\le524287\) we have \(F_j+iL<HL\)
on the original support. Use the exact signed correspondence
\[
 x=|12n+3|,\quad y=|18z-2|,\quad
 F(n,z)=2n^2+n+9z^2-2z .
\]
These signs are unique, since \(x=3\bmod6\) and
\(y=\pm2\bmod18\). The whole real support fits in
\([-64T,64T)\times[-32T,32T)\), by \(HL<2^{13}T^2\).

Take \(110730941\le v\le110730963\), \(V=2^v\),
\(h=M/V,\ D=V/h,\ W=128T/V\). Here \(W^2/V\le1/2\),
\(V\mid B,\ B\mid M,\ M\mid V^2,\ V^2\mid L\).
For each \(0\le z_0<V\) solve \(F(n_0,z_0)=F_*\bmod V\)
for \(0\le n_0<V\) by Newton doubling. The difference quotient
of \(2n^2+n\) is odd. Write \(n=n_0+Vu,\ z=z_0+Vb\) with
\[
           -W/2\le u<W/2,\qquad -W/4\le b<W/4 .
\]
For \(d=(4n_0+1)^{-1}\bmod V\), put
\[
 \lambda=(2-18z_0)d,\quad
 a=d(F_*-F(n_0,z_0))/V,\qquad a_j=a+hd\,t_j .
\]
Expanding the conic gives the **exact** equivalence
\[
       F(n,z)=F_j\bmod V^2
       \quad\Longleftrightarrow\quad u=\lambda b+a_j\bmod V.
\]
Thus both the common mod-\(M\) test and another \(\log_2D\)
bits can be imposed with a single lattice. At a surviving pair
check \(F(n,z)-F_j=iL\) over the integers with \(0\le i<H\).
Toggle the corresponding rank tag on equality. This last step
removes wrong upper words, ranks outside the clip and all aliases.

### Testing a whole box using two short digits

Gauss reduce the basis \((V,0),(\lambda,1)\) once. Write the
shorter vector as \((p,q)\), the other as \((s,t)\), with
\(pt-qs=V\), lengths \(l_1\le l_2\) and absolute cosine at
most \(1/2\). Then \(l_1l_2\le2V/\sqrt3\). Use determinant
coordinates
\[
 A=tu-sb,\qquad C=-qu+pb,\quad
 (u,b)=((pA+sC)/V,(qA+tC)/V).
\]
The congruence is equivalent to \(A=ta_j,\ C=-qa_j\bmod V\)
by applying the inverse basis matrix to the affine lattice.
Write \(A=A_0+hX,\ C=C_0+hY\), with \(A_0=[ta]_h,\ C_0=[-qa]_h\).
Only the following two digits change with the panel:
\[
 X=\lfloor ta/h\rfloor+td\,t_j\bmod D,\qquad
 Y=\lfloor -qa/h\rfloor-qd\,t_j\bmod D .
\]
Reduce all coefficients and the supplied panel digit modulo
\(D\) once. At \(v=110730943\) this is \(2^{1923}\).
Retain the original panel word for final comparisons.

The box forces \(|C|\le E=(|q|W+|p|W/2)/2\).
By Cauchy, \(E\le\sqrt5\,Wl_1/4<V/2\) since
\(l_1^2\le2V/\sqrt3\) and \(W^2\le V/2\).
Hence the centered representative of \(Y\bmod D\) is unique.
The two endpoints of its allowed interval are common. In
particular a cheap failure here discards every lift in that
panel and block.

If that interval has only one integer, fix its \(C\), intersect
the four box inequalities in \(X\) once using long arithmetic
and keep the lower endpoint modulo \(D\) and the length capped
at \(D\). The first offset in the desired class modulo \(D\)
decides emptiness exactly. Even a very long interval needs no
further long arithmetic on misses. If the interval is empty
discard all panels immediately.

Otherwise \(2E\ge h\) and \(l_1\ge2h/(\sqrt5 W)\), so
\[
 |A|\le\sqrt5 Wl_2/4\le5W^2V/(4\sqrt3 h).
\]
Consequently \(|X|\le 2D^2\), including the low remainder.
Each box bound becomes a linear inequality in \(X,Y\), e.g.
\[
       pX+sY\le
       \lfloor((W/2-1)V-pA_0-sC_0)/h\rfloor.
\]
The minus-one is required at the excluded positive endpoint.
Four such inequalities also include the other three edges.
Compile them as below, intersect the resulting interval in
\(X\) at fixed \(Y\), then take just the requested residue
class modulo \(D\). Each actual survivor costs a long lift
and the exact final equality check.

### Retaining the exact threshold

For \(|X|,|Y|\le R=2D^2\), consider \(aX+bY\le c\).
Resolve constant cases by the extrema on the box. Swap the
variables and reflect the first if necessary so that
\(a>0,\ |b|\le a\). Take the last continued-fraction convergent
\(P/Q\) of \(-b/a\) with \(Q\le4R\), including the exact
rational if reached. Then \(\delta=-Qb-Pa\) has
\(4R|\delta|<a\) by the next-denominator bound. Equivalently
\[
 QX-PY\le \left\lfloor\frac{Qc+\delta Y}{a}\right\rfloor .
\]
The right side has range less than one before rounding. Its
minimum \(k=\lfloor(Qc-|\delta|R)/a\rfloor\) is increased by
one precisely when
\[
 \operatorname{sgn}(\delta)Y\ge
       \left\lceil ((k+1)a-Qc)/|\delta|\right\rceil
\]
for nonzero \(\delta\). Store the threshold capped at \(R+1\).
The numerator \(P\) has magnitude at most \(4R\), and
\(|k|\le8R^2+2\). Thus even the constants need only about
\(4\log_2 D+7\) bits. Undoing a swap can place the correction
on the unknown \(X\). Intersect separately on each side of
the cut and take the hull of the nonempty results. The original
inequality is linear, so the integer solution is contiguous.
This handles zero coefficients and narrow intervals as well.

### Work bounds

As \(z_0\) varies the slopes cover every even residue exactly
twice. For two inputs with difference divisible by \(2^k\)
the horizontal low roots also agree modulo \(2^k\). In the
difference of the ratios \((1-9z_0)/(4n_0+1)\) the contribution
of the denominator change is divisible by \(2^{k+2}\).
The numerator change preserves the exact valuation \(k\)
when the vertical difference has that valuation. Reduce the
ratio modulo \(V/2\) and multiply by two.

For a Euclidean shortest vector of length at most \(U\le W\),
orient a witness \((p,q)\) to \(1\le q\le U\). A horizontal
vector alone would have length at least \(V\). For each \(q\)
write \(g=\gcd(q,V)\). Among \(|p|\le U\) the multiples of
\(g\) each admit \(g\) slopes modulo \(V\), giving at most
\(2U+g\le3U\) incidences. Over \(q\) and the two low words
per even slope this bounds the exceptional words by \(6U^2\).
The unique \(C\) puts all surviving points on one line parallel
to the short vector. To bound the number of extra points use
the **maximum-coordinate norm** of that vector. The same
incidence bound applies to maximum-coordinate length at most
\(U\), and \(k\) extra points force that length at most \(W/k\).
Summing \(6(W/k)^2\) gives fewer than \(10W^2\) extra pairs
per panel. The deterministic cap is \(G(V+10W^2)\) on \(G\)
arbitrary panel starts, with no conditioning on earlier replies.

For the sharper mean, \(n_0,\lambda\) are fixed before any
intercept bits since \(V\mid B\). At fixed \(z_0,b\), varying
\(v_j\) makes \(a_j\) uniform on one class modulo \(B/V\)
among the residues modulo \(V\), as \(2v-\log_2 B\le w\).
The width \(W\) is a multiple of \(B/V\), so the mean number
of allowed \(u\)'s is exactly \(W/V\). Over all blocks and
panels the mean number of long corrections is **\(GW^2/2\)**.
This counts every modular pair before the rank and parity tests.
There are \(V\) shared setups and at most \(GV\) short tests.
No independence is used. The estimate also holds for marginally
uniform low digits through \(V^2/B\) with any later selections
above those digits that retain the clips and congruences.

For the 110-panel law the expected correction count divided
by \(V\) is 27.5 at \(v=110730941\), .4296875 at 110730943,
.000104905 or less at 110730947 and below \(3.73\cdot10^{-19}\)
at 110730963. On equal prices for one long setup and one full
check, ignoring short tests only in this comparison, the minimum
over the displayed integer range is \(1.4296875V\) at 110730943.
On 108 panels it is \(1.421875V\) at the same point. Multiplying
the mean by \(2^{32}\) in a Markov cap and including setup gives
the minima at \(v=110730954\), with \(1.21484375V\) and
\(1.2109375V\), respectively. The cap can abort the draw.
Subtracting \(2^{-32}\) from the parent grid floors leaves over
.50000012096 at \(110\times509479\) and .50000043238 at
\(108\times519443\). The floors assume Dirichlet GRH, the
parent's continuation model and timely exact acquisition.

All shared root and basis operations, inequality compilation,
short tests, rejected lifts, output handling and arbitrary
correction work must fit the residual calendar after setup,
tape, 75 reserve days, post-screen, deterministic proof and
independent replay. Even a nanosecond per low word is over
\(2^{110730888}\) years at the mean optimum. A physical gain
needs a way to skip the low words themselves.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_skipblocks.py
~~~

The [replay](prime_norm_window_wheel_skipblocks.py) agreed with
literal lifts on 13,056 panel blocks, including 11,693 empty
and 68 with several surviving pairs. It rejected 987 aliases.
The three larger grids gave 122 actual sites checked independently
by positive norms. All four marginal totals agreed. Of 11,250
small-inequality intervals, 604 nonempty answers changed when
omitting the threshold correction. Both the single-value and
variable-\(Y\) algorithms were exercised.

The six supplied-block comparisons included two duplicate hits
per block and both timing orders. The per-scale CPU totals were
37.718 vs .876 ms at 33 bits and 39.693 vs .392 ms at 39 bits,
or 43.06× and 101.26×. These are selected small input timings,
with no confidence interval for production speed. Both methods
agreed on all twelve sites. Two low-priority local M4 executions
used .27 CPU and .30 wall seconds, peak RSS 20,135,936 bytes.
Independent review checked the centered intervals, incidence
bound and threshold correction. A further replay bounded the
empty-line gap sentinel below by minus one and supplied only
the low panel digit to the short lookup. It reproduced the
counts, sites and extrema in .18 CPU and .19 wall seconds,
peak RSS 19,890,176 bytes. The six blocks took 1.438 versus
76.665 ms including low-digit extraction, 53.31×. No cloud,
GPU, fitting or physical labels.
