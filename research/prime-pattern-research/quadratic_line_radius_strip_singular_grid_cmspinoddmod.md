# Odd radius transfers at one signed theta address

## Protocol · 2026-12-19

Use the [ordinary schedule](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
and its selected binary theta coefficient. Test first if the
unstruck full sum and both one-bit addresses vanish for every
even center divisible by four and prime to five. Seek a
transfer for a deep address by acting on the common dyadic
section of its series with odd-square extraction. Predict that
the orders of these extracted series already force a large
linear state space, including a fixed residue of the final
radius-square index. Keep the preliminary strike bound.

Test separately a linear transfer on genuine square radii.
Use an odd-coordinate solution of \(2y^2-x^2=P\) for fixed
prime \(P\). Rescale by a squarefree product and compare the
address at centers given by ratios of divisors of the product.
Predict a triangular binary matrix with ones on the diagonal.
Check whether the address itself can be placed at one of the
actual scheduled starts. Distinguish an arbitrary even center
from the scheduled narrow range and its fixed power of two.

Check small even centers through 64 and then 256, including
the selector at five and controls striking seven. For the
dyadic sections plant the allowed residual by CRT, compare
actual coefficient orders to disjoint bounds on two small
prime lists, and force shared factors in the input. Check the
genuine square matrix on products of three, then five primes
using exact modular and norm arithmetic. Check that admitting
the prime core among the multipliers can change the diagonal.
Reject each exact assertion on one mismatch. Use only small
local integers, no production powers, model training or sieve.

## Two shallow transfers

Let \(X=\Delta(q),\ Y=\Delta(q^5),\ Z=X+Y\), with \(\Delta\)
the binary sum of the positive odd squares. In this section
\(y\) is any even positive center prime to five. For
\(N=2y^2-x^2>0\) with \(x\) odd, five cannot divide \(N\).
At these labels the [ordinary seed](quadratic_line_radius_strip_singular_grid_cmspindiltheta.md)
therefore agrees with \(X^2Y+Y^3\), because both the correction
to \(X^2Y\) and the extra \(Y^3\) are supported on multiples
of five. With the [level-five equation](quadratic_line_radius_strip_singular_grid_cmappell.md)
\(XY=Z^6\), the unrestricted signed product becomes
\[
                   X(X^2Y+Y^3)=Z^8.
\]
Its coefficient at \(2y^2\) is \([v_2(y)=1]\).
In particular all odd multipliers prime to five preserve it.

For the signed address \(x=5\bmod8\) write \(X=qL(q^8)\)
with \(L(t)=\sum_{n\ge0}t^{n(n+1)/2}\). The address takes
exactly the odd exponents in \(L\). Its quotient by \(X\) is
\[
 \left.\frac{tL'(t)}{L(t)}\right|_{t=q^8}=V(q^8),\qquad
 V=\sum_{j\ge0}X^{2^j}.
\]
Indeed the Jacobi product \(L(t)=\prod_{n\ge1}(1+t^n)^3\)
in characteristic two gives the parity of the number of odd
divisors, which is one just for a square odd part. The answer
is \([q^{y^2/4}]ZV\). With \(U_2\) the even section,
\[
                U_2(ZV)=U_2(ZX)=X+Z^3.
\]
This has only odd exponents. Thus **both** signed addresses
modulo eight give zero for \(4\mid y\), using the unrestricted
sum for the other address. These formulas precede the strike
mask. They give an independent check on the low coefficients
of the [odd-center tree](quadratic_line_radius_strip_singular_grid_cmspinoddstart.md).

## A genuine square-radius matrix at a single addressed start

For stride \(T=2^{K-a-1}\), \(a=22,21,20\), let \(A_b(v)\)
denote the ordinary selected bit at center \(v\) for \(x=b\bmod T\),
with multiples of every prime through \(B=2^{20}\) removed
from \(2v^2-x^2\). As in the [ordinary population](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
take \(K=166490646,\ d=118490646,\ W=48000000\).

Consider a proposed linear state \(\mathbf v(v)\) on even centers
with a fixed readout \(A_b(v)\) and matrices taking \(\mathbf v(v)\)
to \(\mathbf v(pv)\) for each odd prime \(p>B\). For any finite
family of multiplier words \(p_i\) and starting centers \(v_j\),
the binary matrix \(A_b(p_i v_j)\) has rank at most the state
dimension. In this paragraph \(p_i\) may be products of primes.
The matrix proof also applies if states are required only at
the intermediate centers used by those words.

Take \(P=2^{31}-1\), prime by the small Lucas–Lehmer check,
and write
\[
       x+y\sqrt2=(1+2^{15}\sqrt2)(3+2\sqrt2)^n,\qquad
       2y^2-x^2=P .
\]
These have odd \(x\), even \(y\), and \(3\nmid x\) by reduction
modulo three. Taking \(n=1\bmod6\) gives \(5\mid x\) since
the unit has order dividing six modulo five. For a given large
\(D\) choose the first such \(n\) with \(y\ge2^D\). Then
\(y<2^{D+16}\), since \(x<\sqrt2 y\) and
\((3+2\sqrt2)^6<2^{16}\).

Let \(c\) be a product of \(l\) distinct primes in \((B,2^{27})\).
There are enough for \(l=1000000\): at \(z=2^{27}\),
\[
 \log_2\prod_{p\le z}p\ \ge\
 z-\log_2(z+1)-\sqrt z\log_2 z .
\]
Indeed the central binomial coefficient divides
\(\operatorname{lcm}(1,\ldots,z)\) by the valuation formula,
and only primes at most \(\sqrt z\) contribute extra powers.
Divide by 27 and discard the primes up to \(B\).

### Placing the address

Use \(C=c^eR\), \(e=1\) or \(2\). Choose \(R\) by CRT to give
\[
            b=Cx=1+2^{d-1}(27+90u)
\]
for an allowed start parameter \(u\). Specifically divide
\(c^exR=1+27\cdot2^{d-1}\bmod90\cdot2^{d-1}\)
by five. The right side is divisible by five since \(d=2\bmod4\).
The remaining coefficient of \(R\) is a unit modulo
\(9\cdot2^d\), as is the right side after division. Choose
\(R=1\bmod 5P\). At each prime \(7\le q\le B\), avoid
\(R=0\) and \(2^{2K+3}-(c^exR)^2=0\bmod q\), at most
three forbidden classes. Three and five cannot strike any
scheduled label. This ensures both \((C,P\prod_{q\le B}q)=1\)
and that the coordinate survives the actual preliminary
mask, since the production centers agree with \(2^{K+1}\)
at those odd primes.

Take \(R\) between its CRT modulus and twice that modulus.
The [primorial bound](quadratic_line_radius_strip_singular_grid_cmspinmaskseven.md)
gives \(R<2^{d+4+2^{21}+31+1}=2^{120587834}\). Use the rows
below. In both cases \(b\) is above the prescribed constant
and \(b,Cy<2^{163337852}\), so \(0\le u<2^{W-75}\).
Also \(y^2>cP\).

| \(e\) | \(l\) | \(D\) | Rank at least |
|---:|---:|---:|---:|
| 1 | 1,000,000 | 14,000,000 | \(2^{999973}\) |
| 2 | 625,000 | 9,000,000 | \(2^{624975}\) |

### The triangular matrix

Take a single dyadic interval of divisors of \(c\) containing
at least \(2^l/(27l+1)\) divisors. Use them, in increasing
order, as both \(p\) and \(r\) in
\[
                     A_b\big((Cy/r)p\big) .
\]
Their ratios are below two, so even the largest radius has
only \(b\) as a possible signed coordinate of that address.
For \(p<r\), the residual is negative since
\[
  2y^2\left(1-\frac{p^2}{r^2}\right)
        \ge 2y^2/r>P .
\]
For \(p=r\) the residual is \(C^2P\). This passes the selector,
has no small prime factor, and gives \(\tau(C^2P)/2\) odd.
Thus the matrix has diagonal one and vanishes strictly above
it. The stated ranks follow. In the second row every prime
used by every multiplier already divides the entering center
\(Cy/r\). The bound in that row therefore still holds if an
operator can branch on whether the incoming center is divisible
by its prime. In either case an explicit binary vector at the
claimed dimension exceeds the annual budget even to visit once.

These are genuine radius squares, with the address in the
production range. The varying centers are general even integers.
The argument does not require them to have the frozen production
valuation \(d/2\) or to lie in the thin box of scheduled centers.
It tests a universal linear state and allows repeated prime steps.

There is also a single-prime variant if all addresses must be
supported. Choose \(D=51000000\) and take \(p,r\) prime in
\((B,2^{100000000}]\) other than \(P\). At the one base
center \(y\) use rows \(py\) and columns the residue of the
sign of \(rx\) that is one modulo four. There are no competing
representatives in these addresses. The same inequality applies
since \(y^2>2^{100000000}P\), and the diagonal label \(r^2P\)
survives. The central binomial estimate gives rank exceeding
\(2^{99999972}\) for any representation separating the moving
prime and the address by a linear sum.

## Odd sections of the series at a fixed address

Here keep the production power of two, but work before
restricting the remaining index to actual squares. Put
\(J=2^{d+1}\). Let \(G(q)\) be the product of a nonempty
subset of the scheduled offset monomials \(q^{x_i^2}\) and
the ordinary selected seed, optionally depleting that seed
by all the strike primes. Set \(x=\min |x_i|\). When the
start parameter is at least \(2^{40000000}\), the initial
coordinate \(x_0\ge2^{158000000}\) and \(x\ge x_0\).
The exceptional fraction of starts is \(2^{-7999925}\).
Any two distinct squared coordinates differ by at least
\(2T x_0\), by the [offset spacing](quadratic_line_radius_strip_singular_grid_cmspindiltheta.md).

For a fixed residue \(b\bmod2^h\), \(0\le h\le1000000\),
consider the series with coefficients
\[
               [q^{Jp^2(b+2^h j)}]G,\qquad j\ge0 ,
\]
taking the least nonnegative \(b\). This first applies
\(U_J\) and then \(U_{p^2}\). Even if \(b\) is a prescribed
square residue, **more than \(2^{7000000}\)** distinct prime
sections are linearly independent after the last low-bit
restriction.

### Supply of primes

Use \(X_0=2^{7250000}\) and the symbolic product
\(\prod_{i=1}^{X_0}(1+4Pi^2)\). Every prime \(p\) in it is odd,
different from \(P\), below \(2^{14500034}\), and has
\(-P\) a square modulo \(p\). There are more than
\(n=2^{7000001}\) such primes. Otherwise split their sum at
\(Z_0=2^{7125000}\) to obtain
\[
 \sum_p\frac{\log p}{p-1}
 \le \log Z_0+\log4+2+\frac{n\log Z_0}{Z_0-1}
 <\log Z_0+4 .
\]
For the small primes use \(\log(Z_0!)\) and the primorial
bound on \(\sum\log p/p\), then
\(\sum_{m\ge2}\log m/(m(m-1))\le\sum_{m\ge1}1/m^2<2\)
by telescoping. For the rest use monotonicity. Each prime
power has at most two root classes, so the log product is
bounded by
\[
       2X_0(\log Z_0+4)+2n\cdot14500034\log2
         <2X_0(\log X_0-1).
\]
This contradicts the lower bound \(2\log(X_0!)\).
Discard primes at most \(B\).

### Separated leading terms

Plant a residual \(Pt^2\) at the nearest coordinate by solving
\[
 Pt^2=Jp^2 b-x^2\bmod J2^h,\qquad
 Pt^2=-x^2\bmod p^2,\qquad
 t=1\bmod P\!\!\prod_{3\le q\le B,\ q\ {\rm prime}}q .
\]
The first right side divided by \(P\) is one modulo eight.
For the second take \(t=x/\sqrt{-P}\bmod p^2\) by simple
lifting, also valid when \(p\mid x\). Thus a positive solution
exists below \(2^{150587898}\) by the CRT product bound.
Then \(Pt^2<2^{301175827}\) is selected, passes the entire
strike mask, and has odd ordinary bit. It is smaller than the
gap to every other squared coordinate. Consequently the first
nonzero remaining index \(b+2^h j\) lies in
\[
   \left[\frac{x^2}{Jp^2},
         \frac{x^2+2^{301175827}}{Jp^2}\right].
\]
The intervals are disjoint since \(2^{301175827}/x^2\le
2^{-14824173}<1/p\). Their distinct leading orders prove
linear independence. This obstructs a common explicit
linear space for odd-square extractions at the same address.
It permits a method acting solely on integer-square indices
in the prescribed narrow box. Neither rank result proves a
time bound for an individual target query.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddmod.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddmod.py)
matched 103 even centers and 9,378 labels against direct ternary
enumeration. Striking seven changed 81 one-bit histograms.
The two prime lists gave 27 disjoint leading orders, including
six with \(p\mid x\). For the matrix test the smaller prime
\(P=127\) allowed direct placement at width 182. The two
dimensions 8 and 32 checked all 564 diagonal and upper triangular
entries. Adding the prime core to the scale changed its bit.
Time **.07 M4 CPU seconds**, .09 wall, peak RSS 20,054,016 bytes.
No large prime lists, production powers, model training,
accelerator or cloud use. The remaining test is whether
restricting to the actual integer-square center box collapses
the prime-transfer state.
