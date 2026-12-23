# Can the current dyadic row predict a slope child?

## Paper test · 2026-12-19

In the [172-start sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
let a predictor see the current signed row modulo a power of
two \(Q\ge8\), the real sign of \(t\), the width and the entire
previous history. It may choose a separate child of **every**
parent at paired slope period \(P/2\), \(P\ge8\) a power of two.
Credit any prime in the selected children, even with free
evaluation, decoding, proof and replay. Compare to the full
slope set on exactly the same wheel and clipped band. Reject
this proposed route if even that success probability is below
one half. More generally allow a row-dependent set of slopes
and charge its size as a fraction of all \(P/4\) paired classes.

Write
\[
 K=166490646,\quad d=111490646,\quad D=2^d,\quad
 X=T'^2/2,\quad Y=2^{-128}X,\qquad X>2^{2K-5}.
\]
For
\[
                 \log_2(PQ)\le54999500                         \tag{1}
\]
the joint supply estimate below assumes both the
[finite ray field GRH](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpivot.md)
at \(P\) and GRH for the primitive unitary Hecke characters
of the biquadratic field specified below. The latter includes
infinite-order characters. No assertion of independence of
the representations is an input.

## Why the sign at two matters

Let \(E=\mathbb Q(\sqrt2)\), \(F=\mathbb Q(\sqrt{-6})\) and
\(B=EF=\mathbb Q(\sqrt2,\sqrt{-3})\). Take primes with
\[
     p=D-1\bmod 2D,\qquad p=1\bmod3,\qquad Y\le p<X.
\]
In \(F\), prescribe **one signed** slope \(r/z=\rho\bmod P\)
of \(r+z\sqrt{-6}\) at a prime above \(p\). This specifies
one class in the quotient of size \(DP/2\) from the finite
ray calculation. Its conjugate specifies the opposite
slope. Hence there is exactly one such \(F\)-ideal for a
rational prime in the paired class \(\{\rho,-\rho\}\).

In \(E\), use a totally positive generator
\(\alpha=h+t\sqrt2\). These exist since the ring is Euclidean
and \(1+\sqrt2\) is a unit of norm minus one. The ambiguity
is a power of \(g=3+2\sqrt2\). For an odd norm the residue
of \(\alpha\bmod Q\) determines its norm modulo \(2Q\).
Fix that norm to be \(-1\bmod 2Q\), as (1) ensures \(Q<D\).
Then \(t\) is odd and \(h=\pm1\bmod8\). For every odd
\(t\bmod Q\), \(h^2=2t^2-1\bmod 2Q\) has two roots modulo
\(Q\). Indeed there are four modulo \(2Q\), paired by
addition of \(Q\). The \(Q\) possible pairs split into
two sets of \(L=Q/2\) according to \(t=\pm1\bmod4\).

Multiplication by \(g\) sends \(t\) to \(2h+3t=t\bmod4\).
It has order exactly \(L\) modulo \(Q\). The coefficient of
\(\sqrt2\) in \(g^j\) for \(j>0\) has valuation \(1+v_2(j)\)
by the odd-power expansion and repeated squaring. At \(j=L\)
the rational component is also one modulo \(Q\), by squaring
\(g^{L/2}\) and using the norm-one equation. Thus each set is
a single free orbit. Conjugation interchanges them. Replacing
a generator by its negative would also interchange them but
would violate total positivity.

Fix a target residue \(\xi=(h,t)\bmod Q\) with \(t=1\bmod4\).
Each rational prime in the paired slope has exactly one
\(E\)-ideal admitting a totally positive generator in
\(\xi\). All these primes split completely in \(B\).
The four degree-one primes of \(B\) above each one realize
the four independent pairs of choices of \(E,F\) ideals by
relative ideal norms, by the biquadratic Galois group.
Consequently exactly **one** prime of \(B\) qualifies before
the real centering test. This accounts for the common
dyadic condition without multiplying two local densities.

For a generator in \(\xi\), put
\[
     x=\frac{\log(\alpha/\sqrt p)}{\log g}\pmod L
\]
using the positive \(\sqrt2\) embedding. Its ambiguity is
exactly \(L\mathbb Z\). The [centered representative](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
has residue \(\xi\) precisely when \(x\) lies in
\((-1/2,1/2)\bmod L\), since this is \(|2t|<h\).
Specifying the real sign of \(t\) selects the corresponding
half interval. Write \(b=1\) or \(1/2\) for its length.
None of the endpoints can occur for these primes.

## The nonconstant angular characters

Write \(e(u)=\exp(2\pi i u)\). For a nonzero integer \(k\),
extend \(g\mapsto e(-k/L)\) from its subgroup to a character
\(\eta\) of \(G=(\mathcal O_E/Q)^\times\), possible for any
subgroup of a finite abelian group. On ideals prime to two
use
\[
 \chi_k((\alpha))=\eta(\alpha)
 e\left(\frac{k}{L}\frac{\log(\alpha/\sqrt{{\rm N}\alpha})}
                            {\log g}\right),\qquad \alpha\gg0.
\]
The unit factors cancel. This is a unitary Hecke character
of finite conductor dividing \(Q\mathcal O_E\), allowing
both real places in the modulus. On the orbit
\(\xi\langle g\rangle\), \(e(kx/L)=\chi_k/\eta(\xi)\).
Select that orbit by the characters of \(G/\langle g\rangle\)
applied to totally positive generators. Select the one
signed \(F\)-class by its finite quotient characters.
In each projection the absolute coefficients sum to one.

Pull these products up to \(B\) by relative ideal norms.
Their finite conductors divide \(6D\mathcal O_B\), since
the norm of a local unit congruent to one modulo the
extended ideal is one modulo the base ideal. Their two
complex gamma shifts are \(i\tau,-i\tau\) in some order,
\(\tau=\pi k/(L\log g)\), as the relative real norm at
each complex place is squared absolute value. Thus none
is a norm twist of the trivial character. In particular
there is no pole or extra main term concealed in the
projection. For fixed moduli, the Hecke prime ideal
theorem and the Fourier criterion already give asymptotic
equidistribution in this circle without GRH.

## Explicit error for the physical band

Here are details for an effective version of the
[weighted explicit formula](cubic_moment.md) with the
infinite shifts. Use \(\epsilon=2^{-60}\). For \(Z=X,Y\)
choose a weight equal to one through \(a\), linear to
zero at \(c\), then zero, with
\[
 (a,c)=((1-\epsilon)Z,Z)\quad\text{or}\quad
 (Z,(1+\epsilon)Z).
\]
Its Mellin transform is
\[
      R(s)=\frac{c^{s+1}-a^{s+1}}{(c-a)s(s+1)}.
\]
On \(1/4\le\Re s\le2\) it has modulus at most
\(32Z^{\Re s}/(\epsilon |s(s+1)|)\).

For a primitive character \(\psi\) just obtained write
\(A=|\operatorname{disc}B|{\rm N}\mathfrak f_\psi
\le576(6D)^4\), using the three quadratic discriminants
\(8,-3,-24\). Set \(W_k=2^{34}+\log(3+|k|)\) and
\(W_k(v)=W_k+\log(3+|v|)\). Complete the \(L\)-function by
\[
      A^{s/2}(2\pi)^{-2s}\Gamma(s+i\tau)\Gamma(s-i\tau)
\]
up to a constant. The following loose constants suffice.
For zeros \(\nu=1/2+i\gamma\) of the completion, under GRH,
\[
 \sum_\nu\frac{3/2}{9/4+(v-\gamma)^2}
          \le 2^{10}W_k(v).
\]
Indeed the left side equals the real completed logarithmic
derivative at \(2+iv\) by Hadamard factorization. The real
constant cancels by the functional equation, or by evaluating
the real part away from zeros on the critical line. The
Euler derivative at two is bounded by
\(4(-\zeta'/\zeta)(2)<4\). Here \(\log A<2^{29}\),
\(|\tau|\le2|k|\), and on \(1/4\le\Re z\le2\) the
logarithmic derivative of \(\Gamma\) has absolute value
at most \(16+4\log(4+|\Im z|)\). This last bound follows
by splitting the series
\(-\gamma_{\rm Euler}+\sum_{j\ge0}(1/(j+1)-1/(j+z))\)
at \(\lceil |z|+1\rceil\) and bounding the tail by
\(|z-1|\sum_{j>\lceil|z|+1\rceil}j^{-2}\).

Subtract the completed logarithmic derivatives at
\(s=1/4+iv\) and \(2+iv\). Each zero costs at most
\(11/(9/4+(v-\gamma)^2)\) in absolute value, by the
ratio of its two distances to these points. Removing
the gamma factors gives
\[
               |L'/L(1/4+iv,\psi)|\le 2^{15}W_k(v).
\]
Move the integral of \(-(L'/L)R\) from real part two
to \(1/4\). The zero bound counts \(O(W_k(v))\) zeros
within two of height \(v\), so in each unit interval
one can avoid their heights by \(\gg1/W_k(v)\).
On these horizontals the same subtraction gives
\(O(W_k(v)^2)\), enough for the horizontal integrals
to vanish. This shift avoids the kernel poles and
even the trivial zeros with very small nonzero shifts.

The zero residues use
\(|\nu(\nu+1)|^{-1}\le3/(9/4+\gamma^2)\). The new
integral uses \(|s(s+1)|^{-1}\le4/(1+v^2)\) and
\(\int_{\mathbb R}W_k(v)/(1+v^2)\,dv<8W_k\).
Together they cost less than \(2^{26}\sqrt Z W_k/\epsilon\).
Deleting higher powers and higher residue degrees costs
at most \(4\sqrt{2Z}\log(2Z)\), by summing over rational
primes through \(\sqrt{2Z}\) and at most four ideals
per prime. Also omit ideals above two and three, covering
all possible imprimitive factors. The resulting
degree-one prime sum, weighted by \(\log p\) and the
ramp, has modulus below
\[
                  2^{27}\sqrt Z W_k/\epsilon.                 \tag{2}
\]
This holds for each character and hence for the projected
nonconstant angular sum.

On the circle of circumference \(L\), majorize and
minorize the desired arc by widening or narrowing it
to length \(b(1\pm\epsilon)\) and convolving with a
uniform probability box of length \(b\epsilon\).
Their means are \(b(1\pm\epsilon)/L\), and their
nonzero Fourier coefficients satisfy
\[
        |c_k|\le\min(1/|k|,J/k^2),\qquad J=L/(b\epsilon).
\]
Separating at \(J\) gives \(\sum_{k\ne0}|c_k|W_k<2^{65}\):
\(\log J<2^{27}\), the initial harmonic sum is at most
\(1+\log J\), and the tail with logarithm is bounded
by integration of \(J\log(3+x)/x^2\) from \(J\) onward
plus the constant part. These bounds allow all frequencies
at once.

For the radial upper use the wider ramp at \(X\) minus
the narrower at \(Y\), and reverse those choices for
the lower. Both differences are nonnegative. Multiply
by the corresponding angular bounds. By (2), all
nonzero modes together cost below \(2^{154}\sqrt X\).
For the zero mode use the rational paired-slope count,
since the projection counts one copy per such prime.
On any interval between \((1-\epsilon)Y\) and
\((1+\epsilon)X\) the [explicit Chebotarev bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpivot.md)
and partial summation give log-weighted mass equal to
\(2/(DP)\) times the length, with absolute error below
\(32\sqrt X(\log X)^2\). Indeed the pointwise count
error is below \(4\sqrt X\log X\) throughout, and the
endpoint and integral errors use at most three more
factors of \(\log X\) in sum. Bracket each radial
difference by its support and its plateau.

The two relative width changes together cost below
\(4\epsilon\). The absolute arithmetic errors together
are below \(2^{160}\sqrt X\), against main term
\(4b(X-Y)/(DPQ)\). By (1), \(DPQ\le 2^{K-500}\).
Thus for every allowed residue, sign choice and paired
slope the number \(N_{\xi,\rho,b}\) of primes satisfies
\[
 \frac{(1-2^{-55})4b(X-Y)}{DPQ\log X}
 \le N_{\xi,\rho,b}\le
 \frac{(1+2^{-55})4b(X-Y)}{DPQ\log Y}.                         \tag{3}
\]
In particular the joint classes all occur in the actual
band before the certificate-distance condition. Counting
that condition can only lower the upper bound.

## What a row-dependent mask can save

For each width the [uniform start population](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
is \(H=\delta T'^2 C/(9Dn)\). Exactly \(bH/L\) starts
have a specified residue and the indicated sign restriction.
To see this, the height lengths contain whole periods of
\(2Q\) together with the odd CRT data, using
\(K-\ell-\lceil\log_2(3n)\rceil-17>160000000\) at \(w=23\).
For each admissible \(h\bmod Q\), the two lifts modulo
\(2Q\) interchange the two possible \(t\bmod Q\) differing
by \(Q/2\). In fact the change of \(h^2\) is \(2Q\bmod4Q\),
as is that of \(2t^2\) under this change of \(t\).
The oriented root is unique modulo \(Q\) at fixed
\(h\bmod2Q\), by the odd square roots modulo \(2Q\)
with \(t=1\bmod4\). All slots share the residue and sign.
The equal sign branches in the sampler prove the claim.

Every prime in (3) maps to exactly one start and slot.
Divide its upper bound by \(bH/L\). Conditional on the
observed residue and sign, the mean prime count per
paired slope is at most
\[
       \frac4P U_n,\qquad
 U_n=\frac{9n}{4C\delta(2K-453)\cdot .693147180}.
\]
The slack from \(\log Y>(2K-133)\log2\) absorbs the
relative error. Therefore a row mask retaining fraction
\(f_i\) of the slopes has conditional hit probability
at most \(f_iU_{n_i}\). This holds simultaneously for
arbitrary choices from those observations. It also
permits stopping at a variable dyadic prefix if each
leaf and its chosen period satisfy (1) and the stated
GRH assumptions. Selecting a different mask for each
slot requires charging their union here.

For the 172 widths, \(\sum U_{n_i}<1.04\) and
\(\max U_{n_i}<1/140\). Reveal each current residue
and sign before its hit indicator. Conditional on the
history through that reveal, divide the no-hit indicator
by the running product of \(1-f_iU_{n_i}\) as in the
[preassigned bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpivot.md).
The resulting process is a submartingale. If every path
has \(\sum_i n_i f_i\le f\sum_i n_i\), the no-hit
probability is at least
\[
                  \exp(-f\cdot1.04\cdot140/139).
\]
Thus \(f=.66\) still misses half odds. Taking one
child of each parent gives \(f=.5\) and success below
**.41**, even with a fresh child rule for each current
residue and sign. Both children have prime pivots in
every allowed row class. In particular there can be no
exact child choice on primes from just these observations.

## Revealing the odd wheel as well

The predictor may additionally see the entire current
pair modulo \(3M\) with a smaller guaranteed range. Put
\[
 U=\ker\big({\rm N}:\mathbb F_9^\times\longrightarrow
                        \mathbb F_3^\times\big)
                \times(\mathcal O_E/M)^\times,\qquad
 R=|U|=4\delta M^2.
\]
Three is inert in \(E\), and the four norm-one pairs are
exactly those sampled at three. The two split lines and
the inert zero at each wheel prime give the stated unit
count at \(M\). All primes in the band exceed the wheel,
and the sampler is uniform on \(U\) independently of
the dyadic residue and real sign. The step of a row
vanishes modulo \(3M\).

Prescribe a residue \(a_o\in U\) in addition to \(\xi\).
Let \(g_o\) be the odd reduction of \(g\),
\(V=\langle g_o^L\rangle\le U\), \(r_o=|V|\).
The order of \(g\) on the joint residues is \(L'=Lr_o\).
Use that circumference and the joint residue group
\((\mathcal O_E/(3MQ))^\times\) in the nonzero angular
calculation. The conductors now divide \(6DM\mathcal O_B\)
and \(\log A<2^{29}\) still holds. After deletion of
powers and higher degrees, deleting primes above \(6M\)
costs at most \(4\log(6M)\), within (2). Assume GRH
for the resulting primitive characters, including the
nontrivial finite characters below.

For the zero mode, first choose a totally positive
generator in \(\xi\) as before. Its odd reduction \(u\)
is well-defined modulo \(V\). It admits the desired joint
residue precisely when \(u\in a_oV\). Expand this
indicator on \(U/V\). Its constant coefficient is
\(r_o/R\). Each other character \(\theta\) extends
from \(U\) to \((\mathcal O_E/(3M))^\times\). Since
\(\theta(g_o)^L=1\), choose a dyadic character \(\eta\)
with \(\eta(g)=\theta(g_o)^{-1}\). The product on
totally positive generators is independent of units,
and on the selected dyadic orbit, evaluating at a
generator in \(\xi\) gives \(\eta(\xi)\theta(u)\).
Thus the same dyadic and signed-slope projections apply.

No nonconstant \(\theta\) can turn trivial upon these
projections and transfer to \(B\). At every prime of
\(E\) over \(M\), \(B/E\) is split or unramified, and
the relative norm on local units surjects on residue
units. At three the extension is ramified quadratic
and the norm modulo the prime is squaring on
\(\mathbb F_9^\times\), with image exactly its subgroup
of order four. Hence the odd residue image of these
local units is all of \(U\). The dyadic characters are
unramified at these primes. So are the \(F\) characters,
including at three. Indeed a unit modulo three in
\(\mathcal O_F\) has rational norm one modulo three,
and a lift equal to one modulo \(2D\) meets both the
scalar and norm conditions of the finite ray subgroup.
The restriction of the transferred product to local
units therefore detects any nontrivial \(\theta\).
This also explains why replacing the four allowed
residues at three by eight would give a wrong factor.

Apply (2) with \(k=0,\tau=0\) to these nonprincipal
terms. Their absolute projection coefficients sum to
at most one. Their additional error fits within the
\(2^{160}\sqrt X\) allowance. The principal contribution
has angular factor \(b/L'\) times \(r_o/R\), giving
\(b/(LR)\) before smoothing. Consequently (3) holds
with \(DPQ\) replaced by \(DPQR\) provided
\[
                  \log_2(PQR)\le54999500 .                    \tag{4}
\]
This also keeps the new Fourier cutoff logarithm below
\(2^{27}\) since \(L'\le LR\). At \(w=23\) the wheel
bit length is at most \(6169758\), so \(R<2^{12339518}\).
It suffices to use \(\log_2(PQ)\le42659982\).

The number of starts in each specified cell is now
\(bH/(LR)\). The factor \(R\) cancels on division,
so the same .66 and one-child rejection bounds allow
all the current odd CRT data within (4). The dyadic
range (1) requires no additional odd characters.

This paper bound leaves open higher position bits,
periods outside the stated ranges, and a cheap aggregate
using the parent itself. It bounds selection on fresh
draws, with no training or inference charge and perfect
credit for any retained prime. No target labels, timed
arithmetic, production speedup or independent numerical
validation are claimed. A sharper test would let the
mask depend on the high geometric slice and slot,
controlling the corresponding radial and angular cuts.
