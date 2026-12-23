# A simultaneous lift using split wheel primes

## Protocol · 2026-12-19

Modify the [joint three-coordinate scan](prime_norm_half_batch.md).
Take \(T=2^pF\) near \(T_*=2^{110730954}\), using
squarefree \(F\) supported on TF25 primes congruent
to one modulo three. Retain the exact three rows,
clipping, signed norm and deterministic proof law.
Count initial residue pairs, basis reductions, row
projections and line clips separately. Compare with
\(T_*\) dyadic reductions and \(3.75T_*\) clips.
One reduction may be reused only when the entire
homogeneous congruence agrees. Test opposite points
of the local conic, nonunit derivatives and a slot
coordinate divisible by some or all of \(F\).

* Predict \(\rho T\) starting classes,
  \(\rho=\varphi(F)/F\). Bound all extra lines
  with the local average over both short differences
  before bounding the high valuation tail. Aim for
  at most \(3\rho(T+8UVn)\) clips including empty
  ones. Verify the local average and compare its
  worst pointwise failure with the complete sum.
  Price affine hits on full anchor intervals,
  including incomplete periods at odd primes.
* Start with all split primes to \(2^{25}\). Omit
  one prime above \(2^{23}\) if useful to put
  \(\tau=T/T_*\) near \(2^{-1/3}\), the stationary
  value for this clip bound. Use integer intervals
  for products and bit lengths. Compare with the
  dyadic setup on the original sampler. Also try
  multiplying the odd step by a second copy of
  a prefix of the split primes, up to 6,750,000
  extra bits. Adjust the power of two to preserve
  the full progression lengths, reprice proof
  distance, primary, independent replay and
  count the sign choices that truly share a
  reduction. Include acquisition of each intercept
  despite this sharing.
* A separate prime-researcher will test the lift
  against exact small signed scans. Reject the
  construction on any identity failure and give
  no wall-time credit for savings in only one
  operation. No sampled prime-density claims.

## Result

Let \(T_*=2^{110730954}\). Incorporating split primes
in the lift gives **fewer than \(.267593T_*\) initial
classes and \(1.204169T_*\) line clips**, including
the empty ones. The corresponding dyadic counts are
\(T_*\) and \(3.75T_*\). A change to the sampler
lets \(2^{312450}\) sign choices share one basis,
but each still has its own offset. These improvements
are counts of operations of different sizes. The
number of offsets alone rules out a physical scan.

### Residues and homogeneous bases

Use \(k=166096420,\ n=2^{22}\), row lengths \(n,n/2,n/2\),
the [full fixed progression](prime_norm_half_quotient.md)
and \(E(r,s)=2r^2+r+24s^2+9s\).
Write the normalized labels as \(A+iD\), where
\(D\) is the physical stride divided by 32. Keep
\(T=2^p F\) dividing every difference of labels,
with \(F\) a product of distinct split wheel primes
and \(p\ge2\). For each pair \(0\le x,y<T\)
with \(E(x,y)=A\bmod T\), use \(r=x+Tu,\ s=y+Tv\).
The low graph is common to all rows. At two it has
one \(y\) per \(x\). At each prime \(l\mid F\)
it has \(l-1\) points, parametrized by one nonzero
factor in \((2X+\sqrt{-3}Y)(2X-\sqrt{-3}Y)=N\),
\(X=4x+1,\ Y=16y+3\). Thus there are exactly
\(\rho T\) classes, \(\rho=\varphi(F)/F\).
Use CRT over the factors to stream them.

With \(\alpha=4x+1+2T,\ \beta=48y+9,\ \delta=D/T\),
the [joint affine equation](prime_norm_half_batch.md)
is still exact for \(E=A+iD\bmod4T^2\):
\[
      \alpha u+\beta v-\delta i=(A-E(x,y))/T\bmod4T .
\]
Indeed \(2T(u^2-u)\) and \(24Tv^2\) vanish.
The norm is a unit at each odd prime and \(\beta\)
is odd. Thus \(\gcd(\alpha,\beta,4T)=1\), even
when both derivatives separately have common factors
with \(4T\). Put \(g=\gcd(\beta,4T),\ M=4T/g\).
To solve for a given right side \(b\) at slot zero,
take \(u=\alpha^{-1}b\bmod g\) and
\(v=(\beta/g)^{-1}(b-\alpha u)/g\bmod M\).
Use zero at modulus one. The kernel basis has rows
\[
 (g,-\alpha(\beta/g)^{-1}\bmod M,0),\quad
 (0,M,0),\quad(u_\delta,v_\delta,1),
\]
with the last two spatial entries from the same
solve at \(b=\delta\). Its determinant is \(4T\).

The directions at a prime \(l\mid F\) coincide
exactly when the defining nonzero rows
\((X,3Y,-\delta)\) are proportional modulo \(l\).
When \(l\nmid\delta\) the last coordinate fixes
the scalar one. Otherwise it is \(1\) or \(-1\)
by the fixed nonzero norm. Opposite points are
distinct. At two the ratio \(\alpha/\beta\bmod2^{p+2}\)
fixes \(x\bmod2^p\), since a change in \(x\)
alters the numerator with two more factors two
and the denominator with four more. Consequently
the exact number of distinct kernel reductions is
\[
                  \rho T/2^{\omega(\gcd(\delta,F))}.
\]
Enumerate the sign choices within a kernel before
advancing to the next. Each requires the three row
offsets, unless identical data are explicitly reused.

### Extra lines and incomplete periods

Set \(U=2^{k-2}/T,\ V=U/2,\ \tau=T/T_*\), real
widths. The span of the integer lifts in either
coordinate is strictly below its width, even when
the number of integers rounds up. Scaling by
\(U,V,n\) gives determinant \(128\tau^3>16\)
for the choice below. Apply the same two reductions,
one top-plane projection and the line clips of
the [dyadic calculation](prime_norm_half_batch.md).
Every extra line beyond one in the most expensive
of the three projections gives two signed spatially
nonzero differences
\[
 \alpha a+\beta b=\delta c\bmod4T,\quad
 |a|<2U,\ |b|<2V,\ |c|<2n .
\]
This comparison includes lines with empty clips.

Let \(f\) be the bit length of \(F\) and \(J=f+4096\).
Write \(j=\min(v_2(a),v_2(b))\). For \(j<J\),
\(v_2(\delta)>J+2\) and the dyadic argument gives
\(a=2^j a', b=2^j b'\) with both odd,
\(a'+b'=0\bmod4\), and at most \(2^j\) low
dyadic points per difference. At fixed \(c,j\)
and each prime \(l\mid F\), summing over all
\(a',b'\bmod l\) gives \(l(l-1)\) incidences.
Each of the \(l-1\) conic points has exactly
\(l\) solutions of the one linear equation.
This includes differences vanishing modulo \(l\).
Over \(F\) the average is exactly \(\rho\).

For the two mod-four possibilities, partition
each interval into residue classes modulo \(4F\).
The contribution per \(j,c\) is bounded by
\[
           2^{j+1}\rho(U/2^j+F)(V/2^j+F).
\]
Here \(F2^J/V<2^{-2000000}\). Summing with
\(4n-1\) slot choices costs at most
\((16UVn-4UV)\rho(1+2^{-1999998})\).

For \(j\ge J\) retain the [large-valuation
bound](prime_norm_half_batch.md) at the dyadic
modulus \(2^p\) alone, then grant all \(F\) odd
choices. The derivation uses \(2^j<2U\), hence
at most \(8V/2^j\) choices of the second reduced
difference in place of six. With that allowance
the tail divided by \(UVn\) is at most
\[
   2^{25} F(2^{-J}+2^{p/2}2^{-J/2}/U)<2^{-2000},
\]
since \(2^{p/2}/U<2^{14}/\sqrt F\). The two errors
fit in the strict \(4UV\rho\) saving. Thus fewer
than \(16\rho UVn\) signed differences are charged.
Including the possible first line, the clip bound is
\[
              3\rho(T+8UVn)
       =3\rho T_*(\tau+1/(4\tau^2)).
\]

To bound root calls in expectation, put \(B=1\)
on the original sampler. In the second design below
\(B\mid F\) is duplicated in the odd step. Let
\(M_0=2^{d-4}\). At a given slot the normalized
anchor step is \(M_0WB\), whose gcd with \(4T^2\)
is \(G=M_0FB\). The graph modulo \(G\) has density
\(\rho/G\). Each odd conic point lifts in exactly
\(l\) ways when \(l^2\mid G\) by a unit derivative.
The signed widths exceed \(G\) by over \(2^{458}\)
in ratio since \(G\le m/32<2^{k-461}\).
The anchor covers full periods of length \(4T^2/G\)
plus a remainder below \(2^{-450}\) of its length.
Rounding the rectangle and the anchor interval
therefore gives total expected affine hits over
all slots within relative \(2^{-450}\) of
\(\rho UVn/2=\rho T_* /(64\tau^2)\), using the
actual anchor margin of over 50 million bits.
Every nonempty clipped line has a hit of this
congruence. The exact integer quadratic on that
line still has to be solved.

### Choice of odd factors and cost of reuse

Among all TF25 split primes omit 17,385,691.
The [directed products](prime_norm_half_hybrid.py)
give 1,031,626 primes, \(f=24196668,\ p=86534286\)
and
\[
 .793700144<\tau<.793700145,\qquad
 .337146174<\rho<.337146175 .
\]
The omitted prime tunes \(\tau\) near \(2^{-1/3}\),
the minimizer for fixed \(\rho\). Products use
blocks of 512 primes with lower and upper integers
after each shift, retaining 96 significant bits.
The class count divided by \(T_*\) is between
.267592967 and .267592968. The clip upper bound
divided by \(T_*\) is below 1.204168932 and the
expected number of affine hits below .008362293
in these units. A uniform slope modulo \(F\) gives
mean reduction fraction \(\prod_{l\mid F}(1-1/(2l))\)
of the classes. The interval of \(2^{k+368}\)
slopes incurs absolute fraction error at most
\(F/2^{k+368}\). Thus the mean number of reductions
is below \(.156101562T_*\) in the original design.

For guaranteed reuse, let \(B\) be the product
of the first 312,450 included split primes, ending
at 9,362,581. It has 6,750,000 bits. Use \(WB\)
in place of \(W\) in the [original step and origin](prime_norm_prefix.md),
lifting the same units at repeated primes, for
example one at every power above seven. Use the
new odd bit allowance \(\ell\) prescribed there
and \(d=k-\ell\). The step bounds and prime support
are identical. The pair and single estimates depend
on this support, the interval margins and the same
GRH error bound, valid also at repeated powers.
The proof-distance argument uses the odd step
factor being invertible modulo \(2^d\). With
\(\ell\le55324621,\ d\ge110771799\) we have
\(3d-2k-24\ge122533\). The common low precision
still gives \(d-4-p-J\ge36745\). Each sign at
every prime of \(B\) now shares its kernel. The
remaining slope average gives fewer than
\(.262524494\,T_*\,2^{-312450}\) reductions on
average. The number of offset tests is still
three per original class.

At most 553,613,877 squares and 775,034,917
linear operations per [T4 proof and signed
replay](prime_cube_compact.md) leave 16,079,393–
17,629,527 seconds, versus 16,196,707–17,719,841
for the original sampler. This charges 75 reserve
days, 10,800 setup seconds, 16–80 input seconds,
83,048,406 packed bytes and .001 seconds per slot.
All other work, including the new CRT and each
sign-specific offset, would have to fit this time.
Both laws retain the [conditional .5024741660
floor](prime_norm_half_quotient.md), \(2^{23}\)
slots, over \(2^{k+377}\) eligible prime anchors
per slot per slope under Dirichlet GRH and zero
prior exclusions. The explicit offset count
alone exceeds \(2^{110730952}\). No gain against
the [direct calendar](prime_near_precision.md)
is justified.

### Reproduction and controls

Use the [low-priority settings](prime_norm_half_mix.md)
with [prime_norm_half_hybrid.py](prime_norm_half_hybrid.py)
and [prime_norm_half_hybrid_check.py](prime_norm_half_hybrid_check.py).
The first checked 19,008 nonzero and 24 zero
local differences, 600 complete means and 72 sign
cases. The independent prime-researcher used
\(T=112,104,364\) on eight panels. The 1,536
classes used 936 reductions and 4,608 projections.
There were 333 line clips, 140 affine triples, 139
root calls and 49 exact points matching all 64
positive counts. In 608 classes the second derivative
coefficient was a nonunit, in 64 both were nonunits,
and 320 slot shifts needed both coordinates.
The 1,344 agreeing and 1,344 disagreeing sign
comparisons matched the criterion. Keeping just
the first sign lost 19 records and dropping the
offset lost 47. The [original batch replay](prime_norm_half_batch.py)
also passed after extracting its matrix reducer.
The three timed checks used **3.08 M4 CPU seconds**,
3.25 summed wall seconds and 51,494,912 bytes
peak RSS. No physical candidate, GPU or cloud run.
