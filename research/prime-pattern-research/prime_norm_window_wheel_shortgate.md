# Testing the next rank bits before lifting a lattice point

## Protocol · December 20, 2026

Start with [the high wheel](prime_norm_window_wheel_highfilter.md)
and [the reduced block basis](prime_norm_window_wheel_skipblocks.md).
Use 13 panels, 483,584 ranks, and \(v=110730941,110730942\)
with the panel-specific digit width \(K=2v-221459963\).
Predict that every modular survivor can be screened by at
least 64 further random bits using only short coefficients,
without allocating a table of rank keys or rebuilding either
full coordinate on a miss. Charge all surviving pairs and
the setup of every block. Reject on a missed true site, a
wrong retained rank, a wrong carry or a hidden full-width
operation per failed site.

* Expand the residual norm in determinant coordinates. On
  bounded boxes predict the rank from a fixed-point estimate
  within \(1/32\) of the normalized energy. Use the guaranteed
  fractional band to reject ambiguous ranks. On a single
  exceptional line use an 83-bit test against all cropped
  ranks via two floor sums, with at most one short period
  traversed and long output deferred until a pass.
* Check every low word in two miniature settings
  \((V,W,D)=(512,16,4),(2048,32,8)\). Use three ranks and
  four panels including a duplicate. Compare the arithmetic
  and final sites with independent positive-square sums.
  Check an incomplete last period and a long interval with
  more than \(2^{60}\) points, testing the repeated classes
  symbolically. Check floor-sum decisions against direct
  access including tied ranks. Require failures on dropping
  a linear term, dropping negative coordinates or using
  one fixed rank for all direct words.
* Count short tests, long lifts and CRT work on the same
  supplied geometry. State precisely which expectation needs
  independent seeds and charge the tail of each type. Use
  one low-priority M4 thread under one CPU second, no GPU,
  cloud, fitting or physical draw.

## Result

The next 64 bits can be tested with short words before either
full coordinate is recovered. On the exceptional lines the
test uses 83 bits and a pair of integer floor sums. Neither
test needs a rank table. At \(v=110730941\) this reduces the
cap on the combined number of long setups and candidate
corrections by approximately **8,400×** compared with the
13-panel calculation at \(v=110730954\). The new setup
includes extra reductions, coefficient preparation and up to
78 short site tests per low word averaged over all low words.
The ratio counts long operations at equal unit prices. Even
the new method still visits \(2^{110730941}\) low words.

### Recovering the next digits

Keep the [block basis](prime_norm_window_wheel_skipblocks.md).
Write \(V=2^v,\ h=M/V,\ D=V/h=2^K,\ W=128T/V\). The
panel digit is \(0\le k<D\). On the rank-dependent high line
the desired equation is
\[
 P(n,z)=2n^2+n+9z^2-2z=F_*+Mk+V^2 d_i+iL.
\]
Here \(d_i\) is the sampled high word after wheel selection.
The first \(n_{\rm free}-48403200\) low bits of \(d_i\)
are the untouched bits of the cropped affine draw. The
compressed stride is \(L=2^{2r-6}\), with
\(L/V^2=2^{n_{\rm free}+4}\). All first digits through
\(V^2\) are constant over the panel.

Fix one low vertical \(z_0\), its root \(n_0\), and put
\[
 \alpha=4n_0+1,\quad\beta=18z_0-2,\quad
 e=(P(n_0,z_0)-F_*)/V,\quad a=-e/\alpha\bmod V .
\]
Use \(n=n_0+Vu,\ z=z_0+Vb\). The reduced homogeneous
basis is \((p,q),(s,t)\) with \(pt-qs=V\), and
\(\alpha p+\beta q=\alpha s+\beta t=0\bmod V\).
With \(A_0=[ta]_h,\ C_0=[-qa]_h\), define
\[
 u_0=(pA_0+sC_0)/h,\qquad b_0=(qA_0+tC_0)/h .
\]
Both are integers by the determinant identity. Write the
two determinant coordinates \(A=A_0+hX,\ C=C_0+hY\).
The lift satisfies
\[
 u=(u_0+pX+sY)/D,\qquad b=(b_0+qX+tY)/D .
\]
At every admitted modular pair the two divisions are exact.
Precompute
\[
 E_0=(De+\alpha u_0+\beta b_0)/V,\quad
 E_1=(\alpha p+\beta q)/V,\quad E_2=(\alpha s+\beta t)/V .
\]
For the first numerator, substitute
\(ta=A_0+hX_*,\ -qa=C_0+hY_*\). It becomes
\(D(e+\alpha a)-V(E_1X_*+E_2Y_*)\), a multiple of \(V\).
Expansion gives
\[
 (P(n,z)-F_*)/M
     = E_0+E_1X+E_2Y+D(2u^2+9b^2).
\]
To obtain \(c=(P-F_*-Mk)/V^2\bmod 2^\ell\), reduce the
displayed coefficients and the two lift numerators modulo
\(D2^\ell\) once, use the exact divisions by \(D\) to get
\(u,b\bmod2^\ell\), subtract \(k\) in the last display
and divide by \(D\). Thus multiplying the long basis vectors
by fresh site coordinates is unnecessary on a miss.

### Bounded boxes

On the branch with several allowed \(Y\)'s the previous
inequality calculation gives \(|X|,|Y|\le R=2D^2\).
For \(A=VW\) define the normalized coordinates
\[
 \xi=(4n+1)/(4A),\qquad \eta=(9z-1)/(9A).
\]
Both are affine in \(X,Y\), since \(n=n_0+h(u_0+pX+sY)\)
and likewise for \(z\). The coefficients are bounded in
absolute value by a constant on this branch. Indeed the
longer basis vector has length at most
\(\sqrt{5/3}\,WD\) from the lower bound on the shorter
one when multiple \(Y\)'s fit. Also
\(|u_0|,|b_0|\le 2\sqrt{5/3}\,WD\).

Floor each affine coefficient at scale
\((1+2R)2^{32}\). Either resulting coordinate differs
by less than \(2^{-32}\), even for signed \(X,Y\). Use
\[
       \widehat Q=(A^2/L)(2\widehat\xi^2+9\widehat\eta^2).
\]
The exact expression is \(P/L=(A^2/L)(2\xi^2+9\eta^2)
-17/(72L)\). The clip gives \(|\xi|\le1/2+1/(4A)\),
\(|\eta|\le1/4+1/(9A)\). Since \(A^2/L=2^{20}\)
physically and is smaller on the two grids, the error
is at most \(7\cdot2^{-12}+17/(72L)<1/512\).
This sharper bound matters for the actual fractional test.

Keep only \(\{\widehat Q\}\in[7/8,31/32]\). A genuine
label has fractional part between \(8/9\) and
\(8/9+1/16+2^{-20}\), so it passes. Every retained
estimate has the same floor as \(P/L\). Reject a rank
outside \([0,H)\). At a retained rank compare \(c\) with
the first 64 direct bits, requiring only 82 low seed bits
per affine coefficient. A later exact comparison removes
any aliases.

### A single allowed line, including very long intervals

On this branch the common setup fixes \(Y\) and solves one
interval \([l,r]\) in \(X\). The selected class is
\(X=l+g+D j\) for \(0\le g<D\). The next-bit expression
depends on \(X\bmod D2^\ell\) and so has period dividing
\(P_0=2^\ell\) in \(j\). Divide the span just once,
\[
        r-l=D(P_0 Q+R_0)+r_0,\quad
        0\le R_0<P_0,\qquad 0\le r_0<D .
\]
The number of points is \(P_0Q+R_0+[g\le r_0]\).
On a miss only the flag \(Q>0\), \(R_0,r_0\) and
\(l\bmod DP_0\) are required. Test indices below
\(P_0\) if \(Q>0\), or below \(R_0+[g\le r_0]\)
otherwise. On a pass at index \(j_0\) expand exactly
\(Q+[j_0<R_0+[g\le r_0]]\) copies separated by \(P_0\)
in the index. This charges even the surviving last
partial period. A huge loop counter need never be read
or incremented for a failed trial.

Use \(\ell=83\), crop \(b=18\), \(R_c=2^{\ell+b}\)
and the low \(\ell+b\) bits of the two affine seeds \(A_c,B_c\).
For a proposed residue \(c\) count
\[
 \sum_{i=0}^{H-1}\left(
 \left\lfloor\frac{A_c+iB_c-c2^b}{R_c}\right\rfloor
 -
 \left\lfloor\frac{A_c+iB_c-(c+1)2^b}{R_c}\right\rfloor
 \right).
\]
Each term is precisely the indicator of the requested
cropped value, including a modular wrap. Two Euclidean
floor sums give this count on short integers. Reject on
zero. A nonzero result permits a long reconstruction
to locate the actual rank. The input to this test
requires 101 low bits of each seed, no per-rank storage.

### Probability and cost

Fix the complete low geometry, including the panels'
\(K\)-bit words, before the two seeds per panel. Each
ordinary test then asks for one fixed uniform 64-bit
value. Each exceptional test asks for any of \(H\)
uniform 83-bit values. The union probability is at most
\(H/2^{83}<2^{-64}\) regardless of dependence. This
applies separately to every copy of a repeated residue.
No independence between candidate sites is needed.

The [original marginal bound](prime_norm_window_wheel_skipblocks.md)
gives \(GW^2/2\) expected modular pairs at \(G=13\), using
only the uniformly distributed low words. The deterministic
cap is \(G(V+10W^2)\). The next table gives work divided
by \(V\), with one shared setup and at most 13 initial
panel tests per low word in addition to these counts.
The long-lift cap uses Markov at loss \(2^{-32}\). For
the final wheel unranking apply another \(2^{-32}\) tail
to the unconditional full direct-word match, whose
probability is at most \(2^{-(n_{\rm free}-48403200)}\)
per original modular pair at its fixed actual rank. It
already includes the first bit test.

| \(v\) | \(K\) | Direct bits | Mean pairs | Short tests at most | Long lifts at most | CRT requests below |
|---:|---:|---:|---:|---:|---:|---:|
| 110730941 | 1919 | 62,327,716 | 3.25 | 78 | \(3.25\cdot2^{-32}\) | \(2^{-62327682}\) |
| 110730942 | 1921 | 62,327,714 | .40625 | 21.125 | \(.40625\cdot2^{-32}\) | \(2^{-62327683}\) |

At 13 panels of 483,584 ranks the random tapes are
373,720,195 and 373,720,192 bytes. The earlier
\(v=110730954\) plan costs \(1+13/512\) shared setups
plus full lifts in units of its own \(V\). Counting
only these two categories, the smaller exponents remove
99.9881% and 99.9762% of the cap, or approximately
8,400× and 4,200×. In total arithmetic, each setup
also has to produce the additional short coefficients.
All short inequalities, floor sums, surviving comparisons,
rank words, random tape, proofs and independent replay
must be paid. Even a nanosecond per remaining setup costs
over \(2^{110730886}\) years at the smaller exponent.
There is no measured end-to-end search speedup.

## Checks and replay

The [program](prime_norm_window_wheel_shortgate.py) uses
the existing lower root, basis and short inequality
compiler. Its independent oracle enumerates the signed
coordinates through the positive squares and tests exact
labels by integer square roots. The two grids use one and
three direct bits, two cropped bits and three ranks.
The bounded test uses one bit on both grids. The line
test uses every direct bit available in that grid. The
scaled hit frequencies have no role in the physical bound.

The two grids gave 504 and 2,156 modular pairs. Of these
2,287 used the bounded branch, 373 the single-line branch.
The short tests retained 137 and 167 pairs. All 16 exact
sites agreed with the positive-square oracle. Dropping
the \(E_1X\) term changed 1,147 low codes. Thirteen sites
had a negative coordinate and freezing the rank word lost
eight. All 5,376 floor-sum checks agreed, including 904
with multiple matches.

An incomplete 62-point line took eight short decisions per
seed, admitting 16 or 47 lifted points. At \(V=2^{144}\)
a zero slope gave \(2^{63}\) points in one line. With
six low bits, 64 decisions per seed admitted zero or
1,729,382,256,910,270,464 copies. The check established
all multiplicities by division and independently sampled
the first, middle and last copy in every residue. Expanding
those huge admitted sets would still incur their full cost.

~~~sh
/usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_shortgate.py
~~~

Two Apple M4 runs including the revised missing-term
control and extra planted long-line seed took .54 CPU
and .57 wall seconds in total, peak RSS 30,179,328 bytes.
No GPU, cloud, production inputs or fitted model.
