# Keeping the short mask at a non-dyadic period

## Exact transfer of a lag cover · 2026-12-19

Take a fixed choice of unit residues from the
[wheel protocol](prime_cache_period.md). Write \(U_0=X/2^a\)
for its physical period, and \(H_0\) for the smallest
positive lag passing every difference test. The tests are
symmetric in the lag. The full rectangle has
\(\lvert4x^2+3y^2-N\rvert<X\), so any new physical
period \(U\) satisfying
\[
        U\equiv U_0\pmod W,\qquad H_0U\ge X,\qquad 32\mid U
\]
works with the original fixed targets. The
[normalized circle](prime_cache_rect.md) has length \(L=U/32\).
Here \(W\) is the product of the odd primes through \(2^{20}\).

Use the [rounded shift identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
with the [23-shift parameters](prime_cube_compact.md). Put
\[
 S=2^{d+1},\quad B=S/32=2^{164585015},\qquad
 T=X/S=2^{167607788},\qquad m=SW .
\]
For the product \(P=\prod r_j\) of the 23 distinct sampled
denominator primes write
\[
 h_j=(P/r_j)b_j,\qquad Q_j=u_j/S,\qquad
                 PW\Delta_j=8T h_j-Q_j .
\]
The subscripts \(e\) on \(h,Q\) denote subset sums.
We have \(h_e<23P/2048\), \(0\le Q_e<46WP<2^{1513302}\).
Multiplying **all** normalized exponents, including the
target and both unaries, by \(P\) permutes coefficients
when \(\gcd(P,L)=1\).

### An odd normalized length

Take the first odd \(L\ge X/(32H_0)\) with
\(32L\equiv U_0\bmod W\). Try this and its next 23
successors of step \(2W\) until \(\gcd(P,L)=1\).
Each denominator prime forbids at most one of these
24 choices. This adjustment takes place after the draw
and preserves every fixed filter. For
\(\rho'=H_0L-X/32\) we obtain
\[
 0\le\rho'<48WH_0,\qquad
 -Pm\Delta_j/32\equiv B Q_j+8\rho' h_j\pmod L .
\]
Thus the mask requires two short blocks even at an odd
period. Omitting the second block would require an
additional congruence. An odd period does not give the
low section used below.

### Retaining the low section

Instead use \(L=BJ\) and apply the same 24-choice rule
to odd \(J\ge T/H_0\) with \(SJ\equiv U_0\bmod W\).
Now \(\rho=H_0J-T\) satisfies
\[
 0\le\rho<48WH_0,\qquad
             -PW\Delta_j\equiv Q_j+8\rho h_j\pmod J .       \tag{1}
\]
Every scaled normalized mask exponent is a multiple of
\(B\). In the unscaled unaries take just the section of
their product at
\[
       (N_*-31)/32\equiv B/2-1\pmod B ,
\]
since \(N_*+1=2^dc_*\) with odd \(c_*\). Equivalently,
take the scaled section at \(P(B/2-1)\bmod B\), retaining
the carry when dividing the target by \(B\). The
remaining cyclic length is \(J\). In this high coordinate
the whole mask in (1) fits in 1,513,324 bits per subset
for \(H_0<2^{25}\), using
\[
 Q_e+8\rho h_e<(46+384\cdot23H_0/2048)WP<2^{28}WP .
\]
The common low section exists because the physical
period is divisible by \(S\). No averaging over unknown
prime flags enters either construction.

The small remainder can be obtained without the dense
quotient. Take \(\rho_0\) to be the least nonnegative
residue of \(H_0-T\) modulo \(2H_0\), then put
\(\rho=\rho_0+2H_0 i\). Compute
\((T+\rho_0)/H_0\bmod WP\) by reducing \(T+\rho_0\)
modulo \(H_0WP\) before exact division. A single
congruence on \(i\bmod W\) enforces \(SJ\equiv U_0\),
and the 24 choices are checked modulo \(P\). This also
works when \(H_0\) shares factors with \(W\). For the
odd-length version replace \(T\) by \(X/32\) and \(S\)
by 32. This costs a modular powering with a roughly
1.52-million-bit modulus, short exact division, modular
arithmetic for the progression and at most 24 gcd checks.
Forming all offsets takes 23 correction products in
addition to the original construction. These are operation
counts, with no hardware timing.

## Preserving many more dyadic levels by square scaling

There is a second construction for which even the
non-dyadic part can be short. Before drawing the grid
choose \(e\equiv a\bmod2\) and a positive odd \(r<2^{102}\)
coprime to \(W\), with \(H_0 r^2\ge2^e\). Put
\[
    s=\log_2 T-e\ge0,\qquad J=2^s r^2,\qquad
    U=SJ,\qquad q=U/U_0=2^{a-e}r^2 .
\]
The rational \(q\) is a unit square modulo every odd
wheel prime. Replace each fixed target \(n_p\) by
\(q n_p\bmod p\), except that the target at five stays
two. At three \(q=1\). At five \(q=\pm1\), so symmetry of
the difference set suffices. At all other primes scaling
both coordinates by a square root of \(q\) bijects the
old local solutions with the new ones. Thus
\[
        A_p(qn_p)-A_p(qn_p)=q(A_p(n_p)-A_p(n_p)).
\]
Every surviving and deleted lag is identical, including
the first survivor. Compute the new \(c_0\) once from
these fixed targets. The proof conditions at three and
five are preserved. Keeping an arbitrary old target when
\(q\ne\pm1\) would need a separate invariance check.

The period is automatically coprime to the sampled
denominators. In the high coordinate use
\[
    -PW\Delta_j\equiv Q_j+2^s\gamma_j\pmod{2^sr^2},
    \qquad \gamma_j=(-8\cdot2^e h_j)\bmod r^2 .           \tag{2}
\]
This follows directly from \(T=2^{s+e}\). All original
low offsets are retained when \(2^s>46WP\). Only one
additional reduction per shift and one short residue
per shift are needed. To form the new targets one
may compute \(q\bmod W\) once and adjust the target
at five before constructing the odd CRT representative.

For the \(a=25,\ H_0=20,657,772\) smallest-first
cover the following values from the cover calculation
give checkable examples. Checking \(\gcd(r,W)=1\)
suffices. The relative excess over \(X/(32H_0)\)
is exactly the third column divided by \(2^e\).

| \(e\) | \(r\) | \(H_0r^2-2^e\) | Relative excess |
|---:|---:|---:|---:|
| 65 | 1,336,393 | 182,298,611,236,396 | \(<4.942\cdot10^{-6}\) |
| 125 | 1,434,937,512,238,771 | 2,890,139,213,183,084,804,531,020 | \(<6.795\cdot10^{-14}\) |

The first example has \(L=2^{H-70}r^2\) for \(H=\log_2 X\),
with \(r^2<2^{41}\). The odd part of the second fits in
101 bits. Neither requires the 24-choice search. A new
cover can use the same construction after recomputing
the integer threshold and checking the unit condition.

## Normalization by three and the remaining length

Since \(3\nmid x\), odd \(x\) gives \(4x^2=4\bmod96\).
For \(y=\pm3\bmod16\) one has \(3y^2=27\bmod96\).
Also \(N=31\bmod96\). Hence one can use the physical
period \(3U\) and divide all shifted exponents by 96.
This leaves exactly \(3U/96=U/32\) positions. At the
original period \(U\) the test at three already forces
every surviving lag to be a multiple of three. Since
\(3\nmid L\), multiplication by three in the new circle
recovers precisely the old exponents. Even prescribing
a lift \(n=1\bmod3\) modulo \(3^b\) does not remove
further lag classes using independent projections.
Every \(n-3y^2\) is a unit square there by lifting from
modulo three. The differences of two squares fill the
ring since \(t=((t+1)/2)^2-((t-1)/2)^2\). Thus the
difference set is exactly the multiples of three.

Finally, \(W\) itself always passes the difference
tests as a lag. For a single full rectangle certified
only by these tests and the absolute bound \(X\), this
forces \(L\ge X/(32W)>2^{330681876}\). Even granting
the low section for free leaves \(J\ge T/W>2^{166096861}\)
when \(B\mid L\). This obstruction applies to dense
section evaluation. An implicit method must exploit
more than shortening this circle. No physical parity
read or change to the priced discovery time follows.
