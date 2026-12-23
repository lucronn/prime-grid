# Two certified empty intervals for the wide row

## Construction and control · 2026-12-19

At a partially clipped label an even total representation
count can leave odd parity. Require the actual norm equation
to have **no solutions** throughout both guard intervals.
Compare one and two powers of each guard prime, keeping the
[selected row](prime_moment_row.md), its wheel through
\(2^{20}\), the same rounded slope law, and the
[signed trace proof](prime_cache_compat.md). This is a
paper cost and probability audit.

Fix \(h=2^{18},\ l=13987640\) and
\[
  {\cal G}=\{-h,\ldots,-1\}\cup\{l,\ldots,l+h-1\}.
\]
For each \(g\in{\cal G}\) take a different prime \(p_g=2\bmod3\)
in \((2^{32},2^{33})\). The same [modulus-three
estimate](prime_cache_span.md) under Dirichlet GRH also
applies to the second reduced class. Subtracting at the two
endpoints gives more than
\[
 \frac{2^{32}}{2\log(2^{33})}
   -.11(2^{33/2}+2^{16})\log(2^{33})>90000000
\]
choices. An actual sieve or individual prime checks must
produce the guard list. Fix it before both random draws.

Write \(P=\prod_g p_g\). Use \(e=1\) or \(2\) throughout.
Let \(W\) be the old odd wheel, \(U=WP^e,\ w=\operatorname{bits}(U)\)
and take \(\ell\) the least odd integer at least \(w+457\).
With \(k=166096404,\ X=2^{2k}\) use
\[
 d'=k-\ell,\quad D'=2^{d'},\quad S'=2D',\quad
 m'=S'U,\quad K'=2^{k+\ell-w-8}.
\]
Then \(X/256<m'K'<X/128\), and \(K'\) is \(2^{k+449}\)
or \(2^{k+450}\). Choose the fixed \(0<t<m'\) by CRT,
\[
             t=0\bmod S'W,\qquad t=1\bmod P^e.
\]
Use the unique \(0<c_0<2U\) odd for which \(D'c_0-1\)
has the original unit residues at every prime of \(W\)
and the following additional residues:
\[
 D'c_0-1=
 \begin{cases}
     g\bmod p_g & e=1,\\
     g+p_g\bmod p_g^2 & e=2.
 \end{cases}
\]
Put \(A_0=m'\lceil3X/(4m')\rceil+D'c_0-1\) and
\(A=A_0+m'a\), with \(a\) uniform on \([0,K')\).
For the independent wide draw retain \(C=2^{32}\),
\(J=\lfloor8X/(Cm')\rfloor\), the original \(191\)-bit
prime \(r\), and the numerator \(b=1\bmod(2^{24}-1)\)
in \((r/C,2r/C)\). Set
\[
       \Delta=\lfloor CJb/r\rfloor,\qquad
       s=m'\Delta-t,\qquad N_i=A+is .
\]
The negative correction gives \(X/2^{30}<s<X/2^{28}\).
All retained labels are still in \((3X/4,7X/8)\). With
the two guard intervals the endpoints stay in \((X/2,X)\).
At \(p_g\), \(N_i=g-i\bmod p_g\). Thus every retained
label is a unit at every guard prime, since
\(0<|g-i|<2^{24}<p_g\).

## Certifying the guard intervals

For \(p=p_g\), the form \(4x^2+3y^2\) is anisotropic
modulo \(p\), since \((-3/p)=-1\). Divisibility forces
both coordinates to vanish modulo \(p\), hence forces
divisibility by \(p^2\). In the squared version \(N_g=p\bmod
p^2\) deterministically. In the single-power version,
at fixed slope \(N_g/p\bmod p\) has increment \(m'/p\)
as \(a\) increases. This increment is a unit. Abort on
any square hit, at a joint cost bounded by
\[
        \sum_g(1/p_g+1/K')<2^{-13}+2^{19}/K'.             \tag{1}
\]
This is an unconditional subtraction from the probability
before rejecting. No postselection independence is needed.

One exact check suffices for all guards. Precompute
\(G=g\bmod p_g^2\) for each \(g\) by CRT. With
\(Z=(A+Gs)\bmod P^2\), we have \(P\mid Z\). Accept
precisely when \(\gcd(Z/P,P)=1\). This avoids reducing
each full label separately. It also gives an independent
check on the squared version. Every accepted draw has zero
representations on each guard, even with arbitrary clipping.

The compact rounding formula stays positive. Define
\(R'=(8X/S')\bmod(CU)\), \(\rho=CJb\bmod r\).
The displacement satisfies
\[
       0<8u/S'=bR'+U\rho+r t/S'<4rU,\qquad u=Xb-rs/8 .
\]
One remainder modulo \(CUr\) gives both \(R'\) and
\(J\bmod r\) by division by \(CU\). For primes dividing
the tag order \(2^{24}-1\), \(u=Xb\bmod p\) is still
nonzero since all those primes divide \(W\). Thus the
geometric unit test and the label expansion
\(rN_i=rA+8Xib-8iu\) apply without a phase change.

## Transfer and ordinary marks

Write \(\gamma=\prod_g p_g/(p_g-1)\). It is the same
for both choices of \(e\), with
\[
  1<\gamma\le\exp(2^{19}/2^{32})<1.000123.
\]
For every fixed index the prime count uses a reduced class
modulo \(m'\), at rate \(\gamma\) times the original
main term. The endpoint errors in the [wide-row
argument](prime_moment_row.md) retain their slack because
\(J\ge K'/2^{22}\), \(2^{24}J\le8K'\), and
\(2^{29}\sqrt X/J<2^{-300}\). The estimates for the
sampled integer \(\Delta\) use the same numerator interval
and upper and lower bit-length bounds as before.

For the pair argument with \(i<j\) put \(x=a+i\Delta\).
The first prime indicator is evaluated at \(A_0-it+m'x\).
The second has fixed intercept \(A_0-jt\) and progression
step \(m'(j-i)\) in \(\Delta\). A prime dividing \(j-i\)
outside \(m'\) would divide the first prime if it divided
the second, since the difference is \((j-i)s\).
Such a prime is too small. The local gap multiplier
therefore stays at most \(1+2^{-20}\). The blur is still
on \(x-i\Delta\), and its Fourier norm and support bounds
are the same. On the enlarged intervals the shift in either
intercept has magnitude below \(2^{24}m'\), well inside
the physical endpoint slack.

Let \(\ell_0,h_0,p_2,\varepsilon\) denote the original
lower marginal, upper marginal, pair upper and per-slot
ordinary charge on the wide row. One can use
\(\gamma\ell_0,\gamma h_0,\gamma^2p_2,\gamma\varepsilon\)
respectively. Indeed, in an extra ordinary mark \(pf^2\)
the cofactor is coprime to \(m'\) and bigger than \(2^{20}\).
The small-cofactor estimate uses the same two endpoints
and reduced class after dividing by \(f^2\). The large
tail and endpoint allowances use \(K'\ge2^{k+449}\)
and the same bound on \(m'\) as in the [wheel
calculation](prime_cube_wheel.md).

Even discarding the marginal gain, the lost amount is at
most
\[
 (\gamma^2-1)l(l-1)p_2/4+(\gamma-1)l\varepsilon<.000143 .
\]
Here \(lh_0<1.52,\ p_2/h_0^2<1.000001049\) and
\(l\varepsilon<.000002\). Starting at .56049595 and
charging (1) only for the first option gives conditional
floors above **.56023** for the single-power guard and
**.56035** for the squared guard. These assume Dirichlet
GRH, zero prior exclusions and correct acquisition inside
budget. A qualifying prime still needs the stated proof
and replay.

## Distance and cost

As \(w\le1510927+33e\,2^{19}\), the largest \(\ell\)
is 18,812,889 for one power and 36,114,393 for two.
In particular \(3(d'-1)>2k\), excluding a higher odd
prime power as in the [distance proof](prime_cube_certificate.md).
At a retained position \(c_i=(N_i+1)/D'\) is odd and
increments by \(2U\) with the anchor. Since \(D'/2\mid K'\),
it is uniform among the odd residues modulo \(D'\) before
the optional abort. The proof's forbidden distance is
less than \(2^{2\ell}\). The probability of any failure
is bounded by
\[
       l\,2^{2\ell+1-d'}<2^{3\ell+25-k}
                                \le2^{-57753200}.
\]
This fits the existing \(2^{-60}\) allowance with the
sampler caps. The signed paths still use the prescribed
classes at three and five. Each takes \(3k+\ell-4\)
squares and \(4k+2\ell-5\) linear operations. Relative
to the original \(\ell=1511385\), the combined additional
price is
\[
         2(\ell-1511385)(.0066899224+2c)
\]
seconds at \(0\le c\le.001\) per linear operation.
It is below 301,100 seconds with one power and 602,200
with two. Against the original slow-end allowance of
17,026,668 seconds this leaves at least **16,725,568**
and **16,424,468** seconds respectively for acquisition,
including the extra setup and verification work.

The odd modulus needs at most 18,812,431 or 36,113,935
bits respectively. The common guard checker uses \(P^2\)
of at most 34,603,008 bits. The stored value \(8u/S'\)
requires at most \(w+193\) bits. Charge the segmented
prime sieve, CRT products and inversions, dense start,
optional guard test, any increase over the old input
expansion allowance, and the full coefficient reader
against the remaining time. These are arithmetic bounds
and projected budgets without production measurements.

Keeping the original \(d\) while appending \(P\) to the
anchor modulus would leave at most
\(1+2^{k+458-16777216}\) anchor positions even across
an interval of length \(X\). The existing GRH endpoint
error then exceeds the main term. Reducing \(K\) further
cannot repair this proof. The construction here keeps the
anchor range large by reducing the known power of two.
