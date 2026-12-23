# A stopping bound for explicit lists of tangent classes

## Protocol · 2026-12-19

Allow the [two-list reader](prime_norm_half_orbits.md)
to choose any even \(T\) after seeing one slot.
Permit odd prime powers, extra primes beyond the
wheel and the factor three. Work with \(N=31\bmod96\)
coprime to \(T\). Use the same signed rectangle and
the exact affine level \(Q=4T^2\). Count entries in
explicit lists grouped by identical homogeneous
lattice and count every actual affine point in
the box. Give all other work for free. Compare
with taking only part of a sign group or partitioning
groups differently. The goal is to decide whether
optimizing this whole class of algorithms could
justify a larger empirical study.

* Test whether odd prime powers allow more than
  two local points per tangent kernel, including
  the exceptional factor three. At frequencies
  \((u,v)\), expand the complete congruence at
  its square root \(L=2T\). Predict at most
  \(24\cdot2^{\omega(L)}\gcd(u,v,L)\) surviving
  spatial residues modulo \(L\). Compare with
  direct graph counts and complex character sums
  on small rings. Check both axes, imprimitive
  frequencies, mixed prime powers, inert and
  split primes, repeated slopes, and nonunit labels
  as adverse controls. Reject every failed bound.
* Aim for a deterministic lower bound of
  \(2^{106740000}\) explicit records for one
  qualifying input, simultaneously over all
  moduli in this model. Use full periods for
  small moduli and elementary Fourier completion
  through \(\log_2 T=109000000\). Above this
  threshold bound the number of distinct primes
  by the TF25 primorial. Count all setup and
  memory costs separately if the bound leaves
  any option near the annual budget. No fit or
  physical search.

## Result and scope

For one slot and every even \(T\) coprime to the
label, the following two charges together exceed
**\(2^{106740000}\)**. There is no averaging over
anchors, slots or the choice of modulus.

1. Cover all low solutions modulo \(T\) using
   pairs of entries from two explicit lists per
   group. Each pair names at most one low solution
   and each group uses a single homogeneous lattice
   for the lift modulo \(4T^2\). Count the lengths
   of the lists, including generated entries that
   are discarded immediately. Allow any partition
   of a tangent class and any memory budget.
2. Enumerate the actual lifts in the signed box
   satisfying the congruence modulo \(4T^2\),
   prior to checking integer equality. Count even
   the ones that fail the final check.

This prices the [planar range algorithm](prime_norm_half_orbits.md).
It gives a stopping criterion for extending its
wheel or changing the split. A method might
instead sum whole regions, solve for contacts
without listing the intervening affine points,
or prune low solutions before forming the lists.
Even a unit price of one bit at 320 GB/s on
the explicit work exceeds \(2^{106739933}\)
years. This result concerns prime selection in
the signed norm representation.

### Tangent multiplicity

Use \(k=166096420,\ R=2^{k-2},\ N=31\bmod96\),
\(A=(N-31)/32\), and
\[
 E=2r^2+r+24s^2+9s,\quad X=4r+1,\quad Y=16s+3,
 \quad \nabla E=(X,3Y),\quad 32E+31=4X^2+3Y^2 .
\]
For any modulus \(m\) supported on primes of
\(2T\), write \(H(m)\) for the number of solutions
of \(E=A\bmod m\). Let \(\nu(m)\) count the
distinct primes at least five dividing \(m\).
The two univariate terms permute every dyadic
ring. At three \(X\) is a unit and either of
the two choices of its sign lifts for every
\(Y\). At \(l\ge5\) the conic has
\(l-\chi_{-3}(l)\) points and each lifts in
exactly \(l\) ways at each further power of
\(l\). Thus
\[
 \frac{H(m)}m=2^{[3\mid m]}
    \prod_{l\ge5,\ l\mid m}(1-\chi_{-3}(l)/l)
       \ \ge\ \frac1{1+\nu(m)}.                            \tag{1}
\]
The lower bound uses the telescoping product
over integers \(2,\ldots,\nu(m)+1\), each no
larger than the corresponding prime.

For the ordinary gradient direction modulo
a prime power \(l^e\), count the low solutions
with any one prescribed projective direction.

* At \(l\ge5\), two solutions on the same ray
  differ in \((X,Y)\) by a unit scalar whose
  square is one. This gives exactly two choices
  on every attained ray since \(l\) is odd and
  the norm is a unit.
* At three, write \(3Y/X=3z\bmod3^e\). Then
  \(Y=zX\bmod3^{e-1}\) and
  \((4+3z^2)X^2=N\bmod3^e\). There are two
  choices of \(X\) and three lifts of \(Y\)
  per choice, including \(e=1\).
* At two the ratio \(X/(3Y)\) changes in
  valuation exactly two more than the change
  in \(r\), since \(s\) changes by the same
  valuation as \(r\). Thus at most four low
  points have a given direction. For the actual
  [affine lift](prime_norm_half_hybrid.md) the
  ratio is \((X+2T)/(3Y)\) at two extra bits.
  The same difference rule then distinguishes
  all low \(r\bmod2^e\) for \(2^e\Vert T\).

Primitive linear rows over a prime-power ring
have the same kernel exactly when they differ
by a unit scalar. One may take a vector mapping
to one under the first row and subtract multiples
of it to reduce every vector to that kernel.
Consequently at most \(6\cdot2^{\nu(T)}\) low
points share any one homogeneous lift lattice.
This includes all possible groupings, even if
no efficient parameterization is available.

### Large moduli force many entries

Let \(t=\log_2 T\), \(t_0=109000000\). From the
[TF25 primorial bound](quadratic_line_radius_strip_grh.md)
the product of the 2,063,687 primes from five
through \(2^{25}\) has log base two above
48,000,000. Any further prime costs over 25
bits. At \(t\ge t_0\) we therefore have
\[
        \nu(T)\le 4503687+(t-t_0)/25=:w(t) .
\]
This also holds when some of the smaller primes
are omitted, by comparison to the smallest
possible product. Below the cutoff use 4,503,687.

For a group containing \(s\) distinct low classes,
the sum of its two list lengths is at least
\(2\sqrt s\ge2s/\sqrt{6\cdot2^{\nu(T)}}\).
Sum and use (1). The total entry count is at least
\[
             \frac{2T}{(1+w(t))\sqrt{6\cdot2^{w(t)}}}.
\]
Its logarithm increases for \(t\ge t_0\), and
at \(t_0\) is above 106,748,124. Even if each
kernel could be handled in one operation without
lists, their number exceeds \(2^{104496280}\)
in this large-modulus range.

### A uniform lower count for smaller moduli

Now let \(t\le t_0,\ L=2T,\ Q=L^2\). The signed
box has consecutive lengths \(R,R/2\). The
full-period main term is
\[
       M=\frac{R^2 H(Q)}{2Q^2}
          \ \ge\ \frac{2^{2k-7-2t}}{1+\nu(T)} .             \tag{2}
\]
When \(Q\le R/2\) take only whole periods inside
the box. This gives at least \(M/4\) points.
Otherwise the zero-frequency interval weights
are at most \(R/Q<2\).

Write \(e_Q(z)=\exp(2\pi i z/Q)\). In the complete
sum of \(e_Q(ur+vs)\) over \(E=A\bmod Q\), first
choose the low point \((r_0,s_0)\bmod L\). The
lifts \((r,s)=(r_0,s_0)+L(a,b)\) satisfy
\[
       Xa+3Yb=(A-E(r_0,s_0))/L\bmod L .
\]
The gradient is primitive at every prime. Summing
over this affine line gives zero unless
\(3Yu-Xv=0\bmod L\), and otherwise has magnitude
\(L\). Put \(d=\gcd(u,v,L)\). The ordinary direction
is fixed modulo \(L/d\) with multiplier a unit
locally. Each surviving residue there lifts in
\(H(L)/H(L/d)\) ways to the low ring. By (1),
each new prime contributes at most two in addition
to the factor \(d\), and a prime already present
contributes no further density factor. The local
direction bounds above therefore give the complete
sum estimate
\[
                    24\cdot2^{\nu(T)} Ld.                  \tag{3}
\]
This also handles frequencies zero modulo \(L\)
but nonzero modulo \(Q\). It requires no square-root
cancellation across surviving low points.

For an interval write \(V(u)\) for the absolute
geometric sum divided by \(Q\). For \(a\mid L\)
the sum of \(V(u)\) over nonzero frequencies
divisible by \(a\) is at most \(U/a\), with
\(U=1+\log Q<2^{28}\), by the geometric series
and the harmonic sum on each half. Use
\(d=\sum_{a\mid d}\varphi(a)\). For both
frequencies nonzero their weighted total of
\(d\) is at most \(U^2\sum_{a\mid L}1/a\le U^3\).
The two axes contribute at most
\(2(R/Q)U\tau(L)\), with \(\tau\) the number
of divisors. Thus the error against (2) is bounded
by
\[
       24\cdot 2^{\nu(T)} L
               (U^3+2(R/Q)U\tau(L)).                       \tag{4}
\]

Use \(\tau(L)\le2^{24}L^{1/4}\). For primes
at least 16 use \(e+1\le2^e\le l^{e/4}\).
For each of the six smaller primes a factor
16 suffices, by checking \(e<32\) and comparing
successive ratios afterwards. For \(t\ge96000000\)
the product \((R/Q)\tau(L)\) is below one since
\(k-7t/4+26<0\). Below that threshold bound
\(R/Q<2\) and use \(L^{1/4}\le2^{24000001}\).
In the two ranges, respectively,
\[
 \begin{aligned}
  3t_0+4503687+256 &<2k-7,\\
  3\cdot96000000+4503687+24000000+256 &<2k-7.
 \end{aligned}
\]
Here 256 bits cover the constants, the logarithms,
the factor \(1+\nu(T)\) in (2) and the factor
two for a half-main-term margin. Thus (4) is
less than \(M/2\) throughout. Even \(M/4\)
exceeds \(2^{114192807}\). This proves the
claimed stopping bound, with no event of bad
anchors to subtract.

### Replay and decision

Run [prime_norm_half_kernel_limit.py](prime_norm_half_kernel_limit.py)
using the [low-priority runner](prime_norm_half_mix.md).
The 321 unit prime-power panels had 12,264
distinct dyadic secant directions, 1,452 sixfold
and 8,373 twofold ordinary directions. Among
nonunit controls six panels had singular points
and five exceeded multiplicity two. On 462 complete
sums, 126 on the axes and 99 imprimitive, all
9,172 surviving low points satisfied the predicted
bound and their phases reproduced the direct
complex sums to the stated tolerance. Omitting
the gcd factor from the local direction count
failed 122 times. The analytic inequalities and
integer exponents give the proof. A prime-researcher
independently checked the Fourier argument, the
short-period case and the list-count inequality.
The replay took **.91 M4 CPU seconds**, .99 wall
seconds and 49,938,432 bytes peak RSS.

Retire explicit wheel extensions of this two-list
method. No discovery or proof credit changes.
The [direct calendar](prime_near_precision.md)
still gives 139,017–159,354 years for 50% under
its reference assumptions. An evaluator of the
parity of the exact contacts without enumerating
the affine level remains open.
