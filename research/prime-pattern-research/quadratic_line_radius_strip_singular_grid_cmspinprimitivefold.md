# Common-divisor corrections at a single signed window

## Protocol · 2026-12-19

Use the [even spin](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
and impose primitive content by including the squarefree divisors
of both pure coordinates. Work modulo two and retain a formal
exponent for the reduced norm \(N/d^2\) at each divisor \(d\).
Try to cancel the corrections by grouping equal low digits of
this norm across a complete [signed window](quadratic_line_radius_strip_singular_grid_cmlength.md).
Test three claims before pricing a parity answer.

1. At a single eligible label the odd terms have an exact
   divisor-toggle pairing except for prime powers. Test the
   role of the exponent of the prime in the square part.
2. If the common signed address is one modulo \(L=2^\ell\)
   with \(7\ell\ge3H+10\), equality of the reduced norms
   modulo \(2L\) forces equal divisors, even when a divisor
   exceeds \(L/2\). Test a shorter modulus for failures.
3. A shared divisor between labels in one window satisfies a
   stronger gap bound than the unrestricted size of the norms.
   Check both equal and opposite roots and their mixed CRT
   cases. Price the resulting support at the production lags.

Compare the individual divisor bits with direct spins and a
separate progression sieve on all admitted labels at \(K=5\)
through 8, then 9 through 12. Group the labels by all signed
residues for lags 1, 2 and 3. For the dyadic claim, separately
test all positive labels at the proposed precision for
\(K=12,\ldots,40\) and every odd \(d\le511\) with \(d^2\mid N\).
Reject each exact identity on one failure. Test only small
integers and do not construct a physical production array.

## What can cancel

For a scheduled window write
\[
 H=2K+3,\quad K=166490646,\quad X=2^{K-a-1},\quad
 z_i=w+iX,\quad N_i=2^H-z_i^2,
\]
where \(a=20,21,22\). Restrict to any subset of its admitted
positions, so \(N_i=7\bmod8\) and \(N_i\) is a nonsquare
modulo five. Let \(r(n)\) count positive solutions of
\(2u^2+5v^2=n\). For \(L=2^\ell\) use the polynomial
\[
 C(T)=\sum_i\ \sum_{\substack{d^2\mid N_i\\d\ {\rm squarefree}}}
               r(N_i/d^2)\, T^{N_i/d^2}
               \quad\bmod(2,T^{2L}-1).                            \tag{1}
\]
Each \(d\) records the representations with both coordinates
divisible by \(d\). Evaluating at \(T=1\) imposes primitive
content by Möbius inversion. The [prime-power identity](quadratic_line_radius_strip_singular_grid_cmspinprimitive.md)
then gives exactly the genuine-prime parity at these heights.

At **\(\ell=142706271\)**, all terms with a given \(d\)
land at the same residue, different divisors land at distinct
residues, and every \(d>2^{38}\) can occur at only one position.
These statements hold before the parity of \(r\) is taken,
including for divisors that are not squarefree. Consequently
after screening all primes through \(2^{38}\), every surviving
term of (1) with \(d>1\) occupies a separate coefficient. The
coefficient at \(-1\bmod 2L\) is the ordinary window parity.
The scalar evaluation can still cancel across residues.

### The exact pairing at a single label

For any eligible \(N\), if two or more primes have odd
valuation, every term in (1) is even. Otherwise write
\[
        N=P^{2m+1}s^2,\qquad P\ \mathrm{prime},\quad P\nmid s.
\]
Then the squarefree divisors with odd coefficient are precisely
\[
         d=P^{m\bmod2}f,\qquad f\mid\operatorname{rad}(s).          \tag{2}
\]
Indeed \(n=N/d^2\) retains both congruences at eight and five.
The [ordinary count](quadratic_line_radius_strip_singular_grid_cmdebris.md)
is odd precisely for a single odd prime exponent congruent
to one modulo four. Equivalently, the norm ideal count has
one factor \(e+1\) for each split prime of exponent \(e\),
inert exponents must be even, and conjugation divides the
count by two. In the one-odd-exponent case the prime is
seven modulo eight and a nonsquare modulo five, hence split.
Subtracting \(2v_P(d)\) gives (2).

For \(s>1\) choose any \(p\mid s\) and toggle its membership
in \(f\). This involution pairs all the terms at \(T=1\).
The number with \(d>1\) is \(2^{\omega(s)}-[m\ {\rm even}]\).
When \(s=1\) a single term survives. At production sizes
\(N_i=-1\bmod 2^{K-W}\), with \(W=2753536\) or \(1180672\).
Odd powering is bijective on the units of this modulus,
so a proper odd prime power would have base at least
\(2^{K-W}-1\) and exponent at least three, exceeding \(2^H\).

The toggle requires knowing a prime of the square part other
than the odd-exponent prime. It is a counting identity. It
does not itself locate that prime or generate the occupied
coefficients.

## Distinct divisors cannot merge at the stated precision

The following argument works on the larger collection of
all signed \(z=1\bmod L\) with \(z^2<2^H\), taking \(L\ge4\)
and \(A=2^H/L^2\ge1\). Suppose
\[
                  L\ge1024 A^3,\qquad 7\ell\ge3H+10,           \tag{3}
\]
where these two conditions are equivalent. Write
\(n=(2^H-z^2)/d^2\) for a positive integer \(d\) making \(n\)
integral. Then \(d\) is odd and
\[
               n=7\bmod8,\qquad nd^2=-1\bmod 2L.
\]
Thus the exponent residue depends only on \(d\).

Suppose two records with divisors \(d,e\) have reduced
norms \(n_1=n_2\bmod 2L\). If the norms are equal as
integers, the [reduced-norm injection](quadratic_line_radius_strip_singular_grid_cmspintail.md)
gives equal records. For completeness, for a common \(n\)
the two ratios \(z_1/d,z_2/e\) are square roots of \(-n\)
modulo \(2^H\). Their sum or difference is zero modulo
\(2^{H-1}\). But \(|z_1e\pm z_2d|\le2^H/\sqrt n<2^{H-1}\)
by Cauchy–Schwarz and \(n\ge7\). Thus the two vectors are
proportional up to sign. Equal norms, positive divisors and
the common signed convention force equality.

Now take \(n_1>n_2\) and suppose \(d\ne e\).
Then \(n_1>2L\), whence \(d<\sqrt{AL/2}<L/2\).
Since \(d^2=e^2\bmod 2L\), one of the sum and difference
of the two odd numbers has valuation one and the other
is divisible by \(L\). Thus \(e=kL\pm d\) for an integer
\(k\ge1\), giving \(e>L/2\) and \(n_2<4A\).
Write \(z_2=1+JL\). Then
\[
           (J+1/L)^2+n_2(k\pm d/L)^2=A .
\]
Here \(|J|\le\sqrt A+1,\ k\sqrt{n_2}\le2\sqrt A\) since
\(kL\le2e\), and \(d\sqrt{n_2}<\sqrt2 A\sqrt L\).
Consequently the distance from the integer \(J^2+n_2 k^2\)
to \(A\) is at most
\[
  \frac{2(\sqrt A+1)}{L}+\frac1{L^2}
    +\frac{4\sqrt2 A^{3/2}}{\sqrt L}+\frac{2A^2}{L}<1
\]
by (3). The integers must be equal. Subtracting gives
\[
       |2JL+1| = n_2 d\, |2kL\pm d| \ge n_2 d kL .
\]
It follows that \(n_2 d^2\le (2\sqrt A+1)^2\le9A\).
But \(1+n_2d^2=0\bmod2L\) by the original collision,
and \(0<1+n_2d^2<2L\), a contradiction.

The smallest \(\ell\) in (3) is \(142706271\).
Both [start widths](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
give \(z_i=1\bmod 2^{K-W-1}\). Thus the argument works after
discarding 21,030,838 or 22,603,702 bits respectively from
this common prefix. It does not need a random start.

## When can the same divisor occur twice?

For \(i\ne j\) put \(h=|i-j|\) and \(B=4\cdot2^H/X^2=2^{2a+7}\).
By the real endpoints \(0<h<\sqrt B\). Then
\[
                 \gcd(N_i,N_j)\ \mid\ h(B-h^2).                 \tag{4}
\]
Indeed modulo each prime power in the gcd the two signed
coordinates are square roots of the same unit, so they agree
or are opposite. In the equal case the prime power divides
\(h\), since \(X\) is invertible. In the opposite case
\((hX)^2=4\cdot2^H\) modulo the prime power. The two
alternatives can differ at different primes. The odd parts
of \(h\) and \(B-h^2\) are coprime.

For \(d^2\mid N_i,N_j\) this forces
\[
         d^2\le h(B-h^2)\le\frac{2B^{3/2}}{3\sqrt3}<2^{76}.
\]
The last inequality uses \(a\le22\). Each prime \(p\mid d\)
also has \(p^2\le B\), so \(p\le2^{25.5}\).
In particular screening through \(2^{26}\) already suffices
to isolate every \(d>1\) that survives the screen. On
unscreened slots the aggregate bound \(d<2^{38}\) still holds.

The reduced polynomials of different screened positions, with
their \(d=1\) terms removed, now have disjoint supports.
Their binary rank is precisely the number of positions with
at least one odd correction. At eligible production positions
these are exactly the cases (2) with \(s>1\). This is a
statement about the polynomial representation. It gives no
lower bound on evaluation at one and no estimate of how
often these exceptional cases occur.

## Replay and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinprimitivefold.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinprimitivefold.py)
checked 8,160 spin words against 6,924 eligible labels and 893
windows at the three small lags. The windows reuse labels.
There were 168 same-label pairs on 164 labels. Ignoring the
parity of \(m\) changed one support. Ordinary parity differed
from primitive parity in 269 windows. A nontrivial \(d\)
occurred with odd multiplicity at two or more positions in
47 window-divisor records. Of 31,863 pairs with nontrivial
gcd, 270 used both branches of (4).

For the high-precision test all 356 reduced records passed,
including 17 with \(d>1\). At \(\ell=2\) on the smaller spin
heights there were 693 incidences colliding with an earlier
different divisor. For instance \(K=5,\ z=-67\) gives
\(N=3703=7\cdot23^2\), so \(d=1,23\) both give residue
seven modulo eight. The initial replay expected the earlier
sieve to return the full prime support. It returned the
first prime, so the replay now finishes the small quotient
by trial division. Including that first run, cost **.36 M4
CPU seconds**, .38 wall, peak RSS 25,493,504 bytes.

No production array, fitted model, accelerator or cloud was
used. The exact grouping loses the hoped-for cancellation
across large common divisors. To improve the
[24-answer price](quadratic_line_radius_strip_singular_grid_cmspinbudget.md),
one still needs a way to implement a cancellation that
changes the reduced norm, or to calculate the scalar before
separating the divisor terms.
