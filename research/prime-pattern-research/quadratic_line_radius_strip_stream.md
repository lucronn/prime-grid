# Streaming a complete binary search from the common section

## Protocol · 2026-12-18

Use the six independent groups and all 453 high
blocks in the [23-reply design](quadratic_line_radius_strip_blocks.md).
Adopt the [permuted 288-block windows](quadratic_line_radius_strip_kernel.md)
with offsets \(0,85,127,148,158,163,165\).
Test the whole route through finding a slot.
Count setup, construction of the common arithmetic,
selection, fallback on a zero step, binary descent
and the cost of an ordinary terminal proof. Compare
the following ways to obtain the same responses.

* Use independent positive point counts on
  \(x^2+8y^2=N\), sharing the bit for equal absolute
  labels. Keep a separate cost for obtaining the
  same flags by the deterministic quarter power.
* Build the shared binary section by exactly matching
  square residues for the first form. Charge its
  preparation even when no question is positive.
* Compute the seven windows and recovery data
  directly from the paired addresses of the second
  form \(x^2+16z^2=N\). Use the [Gaussian orbit](quadratic_line_radius_strip_norms.md)
  as one source and an independent split at half
  the low precision as the other. Try to keep a bit
  per position without building the high section,
  the signed tape or any table of full-width keys.
  Check the roots and carries on the entire Gaussian
  section before timing. Require equality to point
  counting on each sampled label and recovery path.
* Use \(a=9,11,13,15,17\), \(X=2^a,L=1\), four
  low vertices, sieve prime seven and the first
  prime cofactor above 1,812. Use seed 231655 and
  fresh draws at each height. This preserves the
  cofactor unit condition, with deliberate padding.
  Check both signed preimages, multiple visits
  and dropped contributions. On a separate test
  include zero and nonunit steps, merged roots,
  undersized orbits, a nontrivial wheel and
  repeated and opposite addresses. Scale the
  fused methods and the terminal control alone to
  \(a=19,21\). Include a no-hit path, an exact
  pair cancellation and every possible first
  positive row as separate decoder controls.
  Reject any disagreement. One low-priority thread,
  no target powers or accelerator.

The production cost test also considers discarding
whole classes of Gaussian addresses by using the
wheel congruence before the sweep. Derive the
sampling and exact lift counts before assigning
any saving. Compare with the earlier full sweep
and the one-label determinant calculation.

## A linear congruence in the top halves

Let \(a\ge7\) be odd, \(W=2^{(a-5)/2}\) and
\(X=32W^2\). Use the [orbit orientation](quadratic_line_radius_strip_norms.md)
\(x=25+64d,\ z=1+4t,\ -X<x<X,\ 0<z<X/4\).
The second representative is \(z-X/4\). Then
\[
 x^2+16z^2=1+128F(d,t),\qquad
 F=5+25d+32d^2+t+2t^2 .
\]
The condition on the norm is
\(F=5X/128\bmod 2W^2\), with address
\(h=(F-5X/128)/(2W^2)\) and companion
\(h'=h+X/8-z\).

Split \(d=d_0+WD,\ t=t_0+WT\), low parts in
\([0,W)\). Each \(d_0\) determines one \(t_0\)
modulo \(W\), since the difference quotient of
\(t+2t^2\) is odd. Put
\[
 c=(F(d_0,t_0)-5X/128)/W,\quad
 l=25+64d_0,\quad r=1+4t_0 .
\]
Exactly \(-W/2\le D<W/2,\ 0\le T<2W\) cover
the oriented box. For each \(D\) the solution and
its address are
\[
 T=-(c+lD)/r\bmod 2W,\qquad
 h=(c+lD+rT)/(2W)+16D^2+T^2 .
\]
At each advance of \(D\) first add
\(s=-l/r\bmod 2W\) to \(T\) without reducing.
The first difference of \(h\) starts at
\((l+rs)/(2W)+32D+16+2Ts+s^2\) and increases by
\(32+2s^2\). If the provisional value \(T'\)
wraps, subtract \(r+2W(2T'-2W)\) from the new
address and \(4Ws\) from its next difference.
Advance \(z\) by \(4Ws\) and subtract \(X/4\)
on wrap. All large products here are setup per
low pair or shifts. The inverse table for the
small replay can be replaced by lifting \(t_0\)
one bit at a time. Emitting the two addresses
still takes \(W^2=X/32\) rows.

## Routing an address in reverse

For each emitted \(h\), require \(X-7-8h>0\)
and divisibility by \(L^2\). Test its quotient
for an exact square \(y^2\). Since
\(N_y=(X-1)^2-X(Ly)^2=1+X(5+8h)\), this handles
clipping, including lifted points outside the
radius. Use both \(j=(\pm y-1)/2\), because the
two signs can occupy distinct slots. With
\(Q=PH>Y\), the signed arguments produced this
way already lie inside the sampled interval.

For each group and each such \(j\) solve
\(b_H i=j-a_H\bmod H\). With \(g=(b_H,H)\)
there are no matches unless \(g\mid j-a_H\).
Otherwise enumerate one progression modulo \(H/g\)
inside the retained list, checking the accepted
low digit \(r_{i\bmod m}=j\bmod P\) at each visit.
At \(g=H\) this visits all positions when the
intercept agrees. Otherwise in production \(H/g\)
exceeds \(2^{20}\), giving at most one index.
The low digit can be generated from the eleven
directions on demand. XOR into that position's
bit. This combines any multiplicity of points
and preserves opposite and repeated labels for
later restrictions. The [point-count identity](quadratic_line_radius_euler_sources.md)
justifies comparison with the other quadratic form
at all the addresses requested here.

The production flag array would take 695,808 packed
bytes. This avoids storing a 115,571,215,024,128-byte
list of individual addresses. The toy uses a byte
per slot, explicit low residues and ordinary lists
for bisection. This internal array contains more
information than the 23 parities reported to the
decoder. Both inverse methods reconstruct the
proposal from the winning slot and sampled parameters
before applying the quarter power and a separate
FLINT primality check.

## Moving the wheel ahead of the split

Combine \(F=5X/128\bmod 2W^2\) with
\(128F=A^2-1\bmod L^2,\ A=X-1\).
This is one class modulo \(2(WL)^2\).
Split both coordinates at \(S=WL\) in place of
\(W\). There are exactly
\[
          W\prod_{p\mid L}(p-\chi_{-1}(p))
\]
low pairs modulo \(S\) for the production wheel.
Indeed each odd prime is coprime to \(A\) by the
[order check](quadratic_line_radius_strip_coset.md).
The two affine coordinates are invertible at that
prime. In the split case \((x+4iz)(x-4iz)=A^2\)
has \(p-1\) solutions. In the other case a nonzero
norm in the quadratic field has \(p+1\) preimages.
CRT and the binary permutation give the claimed
count. The next congruence is linear modulo \(2S\)
and has \(2S\) solutions per low pair on the full
residue square, since the two coefficients never
vanish together at any prime. The oriented box
truncates those solutions. Even visiting the low
pairs alone costs at least \(W=2^{83048206}\)
iterations. This rules out the explicit low list
for acquiring even one reply.

## Checks, timings and scale

The [replay](quadratic_line_radius_strip_stream.py)
matched the full independent Gaussian table on
21,844 address pairs. All 97,848 slots agreed
between the two inverse methods, including 8,584
positive visits, 30 marks on composites and 3,572
negative-sign toggles among 8,007 toggles. The
two additional cases had periods \((7,55)\) and
\((17,35)\), with wheel 1 and 7 respectively.
Each of the nine paths found and confirmed a
miniature prime. The separate controls cover every
possible first positive row, zero and cancellation.
There is substantial padding and reuse here. These
experiments estimate neither density nor chance of
finding a prime at the target size.

Single M4 process CPU milliseconds through recovery
on the main draws, each with 10,872 positions and
\(P=7,H=1823\). Timers include sampling, forward
construction where used, the full arithmetic and
the terminal checks. The direct and quarter methods
share work for equal positive labels. The last two
columns pay for inverse routing and square tests.

| \(a\) | Distinct positive | Quarter | Positive points | Shared table | Orbit | Split |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 9 | 3.584 | 3.542 | 2.798 | .605 | .630 |
| 11 | 16 | 3.578 | 3.840 | 3.104 | .736 | .703 |
| 13 | 29 | 3.799 | 6.630 | 3.359 | .814 | .706 |
| 15 | 71 | 3.770 | 25.736 | 4.524 | 1.371 | .942 |
| 17 | 121 | 3.623 | 201.923 | 11.379 | 3.953 | 2.121 |
| 19 | 229 | 4.476 | | | 17.142 | 8.675 |
| 21 | 534 | 4.734 | | | 63.330 | 27.630 |

At production the [root sweep](quadratic_line_radius_rotation.md),
orbit and split each need \(2^{166096412}\) rows.
Even one bit per row at 320 decimal GB/s would
take over \(2^{166096345}\) years. The prior
[one-label determinant](quadratic_line_radius_midpoint.md)
at \(2^{110730943}\) seeds and the
[wheel chart](quadratic_line_radius_wheel_chart.md)
above \(2^{110730941}\) orbits per label both
cost less even across millions of labels. All
these explicit scans exceed the [annual allowance](quadratic_line_radius_strip_blocks.md)
of 799,246–895,870 seconds per reply. The shared
scan changes no production probability estimate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_stream.py
~~~

One run with all controls used .97 user and .05
system seconds, 1.06 wall seconds and 96,927,744
bytes maximum RSS. No target powers or cloud.
