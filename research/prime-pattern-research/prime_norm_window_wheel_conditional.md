# Fixed small-wheel residue and one wrapped rank

## Protocol · 2026-12-20

Use the [two-character occupancy argument](prime_norm_window_wheel_density.md)
for the modified single-rank draw. Fix any passing residue modulo the
wheel through \(2^{25}\). Take the full wheel through 105,250,000
times a power of 524,287 as the period, stopping at the first value
at least \(2^{221461819}\). Use every lift in that period, with
only the remaining wheel primes screened. Assume Dirichlet GRH.

Predict that conditioning on any such residue preserves the open
occupancy interval \((.00042652324029,.00042652328181)\), the
previous prime-rate enclosure with its \(10^{-6}\) relative margin,
and the false-mark and guard debits. Try the line
\(\sigma=1/2+1/2048\), charging even all finite factors on the
vertical integral. Reject if a cut changes, the contour error exceeds
\(2^{-1000}\), any enclosure fails, or the finite checks disagree.
For the proof cost, compare a split digit bound with one from Cauchy
on overlapping low and high words. Charge every additional small
product at the existing primary and replay prices.

Check tiny complete passing classes against direct enumeration,
including the repeated prime in the lift length, both digit marginals,
proof guards, and the exact pair law for a uniform wrapped affine
draw. Test erroneous extra screening at the repeated prime and a
nonunit rank difference as negative controls. A pair law requires
its own sampling assumptions. Give no multi-start credit from the
one-rank estimate alone. Use 180-bit ball arithmetic and one
low-priority local thread, with no production draws, training,
predictive holdouts, GPU or cloud.

Before the first replay also drop the entire upper-wheel filter.
Use the smaller wheel product and \(J_{\rm inert}(1)\le\exp(2^{-25})\)
in the same cut. Predict occupancy below .000414, and the same
relative false-mark and guard costs, with the smaller prime rate.

## Result for every fixed passing class

For one uniform lift, under Dirichlet GRH, the probabilities of
at least one signed site are bounded as follows. The last column
counts at most two returns per lift, charging zero on empty lifts.

| Screening | Occupancy lower | Occupancy upper | Mean returns upper |
|---|---:|---:|---:|
| Small wheel only | .00041311427816 | .00041311432215 | .000826094603635 |
| Both wheels | .00042652324029 | .00042652328181 | .000852903681333 |

The bounds are uniform in the fixed residue. Pairwise independence
of raw ranks also holds with two independent uniform affine seeds
and unit rank differences. The time to locate the occupied ranks
and certify the complete list remains unmeasured.

### Population

Write \(r=166096404,\ H=2r+1,\ X=2^{2r},\ a=110730965,\ D=2^a\).
Let \(P,W\) be the products of primes from 5 through \(2^{25}\)
and 105,250,000, respectively. Use \(R=W/P,\ B_1=P/\varphi(P)\),
\(B_2=W/\varphi(W)\) and \(B_\Delta=B_2/B_1<1.067\) by the
[reciprocal census](prime_norm_window_free_period.md). The prime
\(h=524287=2^{19}-1\) divides \(P\). Put \(M=Wh^k\) for the least
nonnegative integer \(k\) making \(M\ge2^{221461819}\),
and \(J=M/P=Rh^k\). The [lower log bin](prime_norm_window_masktrace.py)
and [wheel sizes](prime_norm_window_free_period.md) give
\[
 2^{48397931}<P<2^{49000000},\quad W<2^{151846106},\qquad
 M<2^{221461838},\qquad 2^{172461819}<J<2^{173063907}.
\]
Define
\[
 Q=18DP,\quad b_c=X+1+D(3+18c),\qquad
 N(v)=b_c+Qv,\qquad 0\le v<J .
\]
Fix any \(0\le c<P\) for which \(b_c\) is prime to \(P\).
The progression is reduced at \(Q\), and \(N(v)=17\bmod72\).
Writing \(\alpha=b_c/X,\ \beta=(b_c+QJ)/X\), we have
\(1<\alpha<\beta<1.57\) and
\(\ell=\beta-\alpha=18DM/X\in[18/2^{24},18/2^5)\).
All labels are in the required digit range and both signed
coordinates retain the earlier clips.

Use \(U=P\) for raw lifts or \(U=W\) for additional screening.
Write \(B_U=U/\varphi(U)\), \(E=B_U/B_1\) and \(Y\) for the
corresponding prime cutoff. Exactly \(J/E\) lifts pass. For
the extra screen each prime of \(R\) forbids one class of \(v\).
Use mixed radices \(p-1\) at those primes and a free lift of
size \(h^k\). The factor \(h\) already passes via \(c\), so
using \(\varphi(J)\) would remove valid inputs. A single
\(\operatorname{bits}(J)+86\) bit word, aborting on its final
incomplete block of size \(J/E\), samples a uniform passing lift
with failure probability below \(2^{-86}\).

### Occupancy proof

Use the [signed norm count](prime_norm_window_thinning.md)
\((1*\chi)(N)/2\) for \(\chi=\chi_{-8}\). These labels are
nonsquares modulo three. Occupancy is equivalent to every inert
prime occurring to even exponent. Write \(g(n)\) for this last
indicator on all integers. For a character \(\xi\bmod Q\) let
\(F_\xi(s)=\sum_{(n,U)=1}g(n)\xi(n)n^{-s}\). At \(\Re s>1\),
putting \(z_p=\xi(p)p^{-s}\), we obtain
\[
 F_\xi(s)^2=L_Q(s,\xi)L_Q(s,\xi\chi)
    \prod_{p\mid U/P}(1-z_p)(1-\chi(p)z_p)
    \prod_{p>Y,\ \chi(p)=-1}(1-z_p^2)^{-1}.
\]
The \(L_Q\)'s already omit every prime of \(P\). In
\(\Re s>1/2\) the tail converges absolutely and the finite
factors stay nonzero. Under Dirichlet GRH only the principal
character and the lift of \(\chi\) require cuts at 1. Their
series coincide because \(\chi(n)=1\) on odd occupied integers.
Both character weights at \(b_c\) equal one.

The regularized principal function
\(A(s)=\sqrt{s-1}F_1(s)\) therefore agrees exactly with the
[two-cut calculation](prime_norm_window_wheel_density.md)
for the chosen \(U\). In particular
\[
 A(1)^2=\frac{m_U}{3B_U}\,J_{\rm inert}(1),\qquad
 m_U=\frac{\pi}{\sqrt{18}}\prod_{p\mid U}(1-\chi(p)/p),
 \quad 1\le J_{\rm inert}(1)\le e^{1/Y}.
\]
The [small-wheel coefficient](prime_norm_window_annuli.md) lies in
\((.9999847023904,.9999847024338)\) expanded by \(10^{-29}\).
The [full-wheel coefficient](prime_norm_window_wheel_sitecost.md)
lies in \((.9999920221175,.9999920221636)\) expanded by \(2^{-410}\).
The errors cover the earlier annulus estimates. Only the Euler
products enter the contour.

For the contour move use \(\sigma_0=1/2+1/2048\) and
\(\epsilon=2^{-110}\). Smooth the inner and outer intervals
\([\alpha\pm\epsilon,\beta\mp\epsilon]\) by two uniform densities
on \([-\epsilon/2,\epsilon/2]\). The resulting weights bracket
the half-open interval and have mass \(\ell\mp2\epsilon\).
Their Mellin transforms on \(\sigma_0\le\Re s\le2\) are bounded
by \(2^{232}(1+|\Im s|)^{-3}\), since the third derivative
measure has variation at most \(8/\epsilon^2\) and the support
lies in \([1-2\epsilon,2]\).

The [period-subtraction Parseval argument](prime_norm_window_wheel_density.md)
with modulus \(Q\) bounds the nonprincipal contribution to the
mean square by
\[
   2\zeta(2\sigma)+18|s|^2 Q^{1-2\sigma}
      \le 2050+18|s|^2 .
\]
On the new vertical line or on the horizontal sides
\(|\Im s|\ge1\), the fractional-part formula gives
\(|\zeta(s)|\le5|s|\). Charge all 2,063,689 omitted factors
of the principal \(L_Q\) at two each. By Cauchy, averaging
\(\sqrt{|L_Q(s,\xi)L_Q(s,\xi\chi)|}\) costs less than
\(200(1+|\Im s|)2^{2063689}\). The extra finite product
after taking square roots costs at most \(2^{3982565}\)
and the inert tail at most \(\sqrt{1025}<33\).
Horizontal integrals vanish with height. After normalization by
\(J/E\) the vertical error is less than
\[
  2^{6046254+260-172461819}X^{\sigma_0}
    = 2^{-40114555/256}<2^{-156000}.
\]
The crudeness of the finite charges is harmless here.

The cut jump integrates \(A(1-u)\widehat w(1-u)
e^{-u\log X}/\sqrt u\) with multiplier
\(2EX/(\pi J\varphi(Q))\). On \(0\le u\le.01\) the previous
lower factor \(e^{-34u}\) and upper factor 1, relative to
\(A(1)(\ell\mp2\epsilon)\), still apply. For \(U=P\) the finite
logarithmic derivative bound only decreases. The inert tail
derivative is below .001 even using
\(4(\log Y+2)/(.98Y^{.98})\) at \(Y=2^{25}\).
On the remaining cut \(A(1-u)\le\sqrt{2\cdot1025}<46\)
from the partial sums of \(\chi\), the regularized zeta bound,
and the inert tail. Also \(\widehat w(1-u)<4\ell\).
The factor \(X^{-.01}\) makes this integral and the omitted
Gaussian tails smaller than \(2^{-1000}\) after normalization.
Use \(2\epsilon/\ell<2^{-89}\) and \(EQ/\varphi(Q)=3B_U\).
The resulting enclosure is
\[
 2\sqrt{\frac{3B_U m_U}{\pi(\log X+34)}}-2^{-90}
 \ \le p_{\rm occ}\le
 2\sqrt{\frac{3B_U m_U e^{1/Y}}{\pi\log X}}+2^{-90}.
\]
For the return bound subtract the prime lower rate from twice
the occupancy upper rate, since every prime has exactly one site.

### Prime, false-mark and proof costs

Put \(p_U=3B_U/(H\log2)\). The prior rate bounds in units of
\(10^{-17}\) are \([13404079617,13404080092]\) for \(P\)
and \([14288242377,14288242912]\) for \(W\).
Every prime in the progression passes either screen. At
\(Q<2^{159730970}<2^{r-60}\) the [GRH endpoint bound](quadratic_line_radius_strip_grh.md)
at \(b_c-1,b_c+QJ-1\) costs at most \(2^{r+32}\) in total.
After division by \(J/E\) this puts the prime rate between
\((1\pm10^{-6})p_U\), using logarithms in
\([2r\log2,H\log2]\). Every class has more than
\(2^{172461819-24}\) prime labels under this hypothesis.

By the [parity criterion](prime_norm_window_strips.md) a composite
singleton requires \(N=p'f^2\) with \(p'\) prime and
\(f>2^{25}\) prime to \(6U\). For \(f\le2^{60}\) the prime
lies in the shortened band in class \(b_cf^{-2}\bmod Q\).
The endpoint cost is at most \(2^{r+32}/f\), with harmonic sum
below 43. Above \(2^{60}\) count one class modulo \(f^2\) up to
\(\sqrt{2X}\). The combined absolute debit is at most
\[
 \frac{p_U H}{(2r-120)2^{25}}+
 \frac{43 E 2^{r+32}}{J}+E(2^{-60}+2^{r+1}/J)
 < 2^{-23}p_{U,+}.
\]
The two numerical upper bounds are \(3.996\cdot10^{-15}\)
and \(4.260\cdot10^{-15}\), respectively.

Skip labels with \(((N-1)/D)\bmod D\le2^{H-2a}\).
The step \(18P\) visits each odd residue once per
\(2^{a-1}\) lifts. Hence the skip probability is at most
\(E2^{-86}(1+2^{a-1}/J)\). Together with the seed allowance
this costs less than \(2^{-60}\) on \(2^{24}\) positions.
The [Euler proof and independent replay](prime_norm_window_translates.md)
apply at bases 3 and 6. A pass forces every prime divisor
to be one modulo \(D\). In a composite
\((1+Dx)(1+Dy)\) we would have \(x+y\le xy+1\le2^{H-2a}\)
and the guard would already have skipped it.

### Proof digits with a deterministic residue

Write \(s=\lfloor\log_2 J\rfloor,\ d=\operatorname{bits}(P)\)
and \(Z=1+9(c+Pv)\). The Euler exponent equals
\(D(2^{2r-a-1}+Z)+D/2\). We have
\(Z<9M<2^{2r-a-1}\) and \(Z<18\cdot2^{s+d}\).
Allow five extra high bits of \(Z\) and one isolated bit,
with the leading bit used to initialize the power. The low
\(s\) bits have raw mass at most \(2/2^s\) per word by odd
slope. The next \(d\) bits have mass at most
\(19(2^s/(9P)+1)/J<5/2^d\) by intersecting at most 19 intervals.
Two separate Hoeffding bounds with excesses
\(\lceil\sqrt{100s}\rceil,\lceil\sqrt{100d}\rceil\)
give a total margin at most 201,555.

For a sharper bound also use the \(s\)-bit window starting at bit
\(d\). Each word has mass at most
\(19(2^d/(9P)+1)/J<24/2^s\). Divide the low \(s+d\) bits into
pieces of lengths \(d,s-d,d\), with respective Hamming weights
\(L,C,T\). Twice the total weight is
\((2L+C)+(C+2T)\). Each bracket on uniform bits has mean
\((s+d)/2\) and sum of squared coefficients \(s+3d\).
Apply Cauchy to the two exponentials at half parameter and
Hoeffding's lemma to the two window laws against uniform bits.
After optimization,
\[
 \Pr(L+C+T\ge(s+d)/2+t)
 \le E\sqrt{48}\,\exp(-2t^2/(s+3d)).
\]
Here \(s+d\le221461839,\ s+3d\le319461839\).
Taking \(t=178735\) costs less than \(2^{-259}\) over
\(2^{24}\) positions. The new cap is **110,909,660 small
products** plus 332,192,807 squares. The previous T4 prices
give 4,999,238.50134 seconds for the two powers with handoffs,
143.64 seconds above the earlier cap. The separate-window
bound would add 257.74 seconds. This prices the proof and
replay only.

### What needs randomization

For independent uniform \(A_0,A_1\bmod J\), let
\(v_i=A_0+iA_1\bmod J\). Two distinct ranks have exactly
independent uniform lifts if \(\gcd(j-i,J)=1\) since that
difference is the determinant. This holds for every positive
gap below 524,287. With \(c\) fixed, any local flags on the
two ranks are independent, including passing, being prime,
or passing and occupied. In particular the last event has
raw probability \(p_{\rm occ,W}/B_\Delta\), whereas raw
occupancy without the extra screen uses \(p_{\rm occ,P}\).
Conditioning both ranks on their own passing also preserves
independence. Conditioning an entire line on passing can
destroy it. A nonunit difference can restrict the pair support.
Higher joint moments require additional arguments.

The one-rank bounds, the new digit cap and the conditional
pair law need no random \(c\). If \(c\) is randomized once
and shared, use the pair law conditionally, then average its
bounds. The product of unconditional marginals need not equal
that mixture. Uniform passing \(c\) also makes \(c+Pv\)
uniform on the corresponding full passing population. This
can recover a cheaper whole-word digit bound when desired.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B prime_norm_window_wheel_conditional.py
~~~

The [replay](prime_norm_window_wheel_conditional.py) checked
136 classes and 153,112 labels including 23,928 guard hits.
The extra divisibility filter at the repeated prime would
drop 14,160 passing inputs. Ten unit-gap pairs covered all
1,225 ordered outcomes once each. Gap five covered only 245.
The final run took .17 CPU and .19 wall seconds, with peak
RSS 30,097,408 bytes. A first run unnecessarily constructed
two large powers to check a bit-length inequality, taking
1.58 CPU and 1.99 wall seconds with peak RSS 170,901,504 bytes.
The reduced exponent check gave the same results. The proof
uses the earlier wheel censuses and awaits independent review.
