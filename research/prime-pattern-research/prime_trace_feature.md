# Reading the first reduction of the trace-four proof

## A necessary condition and an information test · 2026-12-19

On the [dyadic grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
freeze all offsets and sample only the common anchor. Consider
using the first *reduced* pair on the [proof ladder](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
to reject early trace collisions or to rank candidates by the
values left after reduction. A concrete target is a chance of
at least one prime among six selected slots of at least .5.
The calculations below give upper bounds over the uniform
anchor even if the observations and all training are free.

Write \(H=332192808,\ X=2^H,\ d=166094357,\ D=2^d\),
\(n=166096853,\ K=2^n\). The anchor \(0\le a<K\) gives
\[
       3X/4<N_e=A_e+ma=Dc_e-1<7X/8,
       \qquad m=2DW,\quad W=\prod_{3\le p\le1129}p
\]
over odd primes. For \(\alpha=2+\sqrt3\) use
\(U_i=(\alpha^i+\alpha^{-i})/2\), an integer by the
recurrence starting at \(1,2\) with characteristic
polynomial \(t^2-4t+1\). All indices here are nonnegative.

### Which pair first sees a reduction?

The leading \(l\) bits of \(c_e\) give the index
\(j_l=\lfloor 2^l(N_e+1)/X\rfloor\). The pair is
\(U_{j_l},U_{j_l+1}\) modulo \(N_e\). The inequalities
\[
       2^{7/4}<\alpha<2^{19/10}
\]
follow by taking fourth and tenth powers, using
\(\alpha^4=97+56\sqrt3>128\) and
\(\alpha^{10}=262087+151316\sqrt3<2^{19}\).
Through \(l=27\) the index including the neighbor is
at most \(117440513\), hence both unreduced entries
are below \(2^{223136975}\). At \(l=28\) even the
smaller index is at least \(201326592\), giving
\(U_{j_l}>2^{352321535}\). Thus both positive entries
first require reduction at exactly this step. The
signed replay can be recovered by the corresponding
sign changes and reduction.

Let \(B=234881025=(7/8)2^{28}+1\), covering the larger
neighbor. Include a sentinel \(U_*=0\) and form **all**
nonzero integers
\[
      T=\pm(U_i\pm U_j),\qquad i,j\in\{*,0,\ldots,B\}.
\]
There are fewer than \(2^{58}\) such integers. This
includes single entries, both signs of the full traces
and all pair sums and differences. For every slot use
Euclidean reduction
\[
    T=Q_{e,T}N_e+R_{e,T},\qquad 0\le R_{e,T}<N_e .
\]
Since \(|T|\le 2\alpha^B<2^{446273948.5}\) and
\(N_e>2^{H-1}\), even the signed quotients have
\(|Q_{e,T}|<2^{114081142}\). Hence
\[
             R_{e,T}=T+Q_{e,T}\pmod D .                    \tag{1}
\]
The low **166,094,357 bits** determine the *whole*
quotient uniquely and conversely. Equation (1) requires
the Euclidean remainder of the actual giant-modulus
calculation.

### A rigorous rejection with negligible reach

For a prime label the [trace-four argument](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
gives \(\alpha^{(N_e+1)/2}=-1\) in the quadratic
extension, so the order has exact two-part \(D\).
No \(U_i\) here vanishes since that would force
\(\alpha^{4i}=1\) for \(i>0\), and \(U_0=1\).
Equality \(U_i=\pm U_j\) implies
\(\alpha^i=\pm\alpha^{\pm j}\) by the two roots of
the quadratic with the indicated trace and norm one.
For distinct indices this would make the order divide
a nonzero \(2(i\pm j)\) of magnitude below \(D\).
The case \(U_i=-U_i\) is already covered. A zero
of any listed \(T\) modulo a slot thus certifies
compositeness.

For each fixed \(e,T\), a zero would determine \(Q_{e,T}\)
from (1), and then \(N_e=T/Q_{e,T}\) and the anchor
uniquely. Consequently the chance of even **one**
such rejection anywhere in the entire grid is below
\(2^{82}/K\). This counts the full menu before seeing a
label and uses no independence between slots.

## A joint ranking bound

Give the ranker every \(j_{28}\) and every \(Q_{e,T}\).
Also give the leading \(h\) binary places of *both*
\(R_{e,T}/X\) and \(R_{e,T}/N_e\), taking the floor
after multiplication by \(2^h\). Allow adaptive anchor
remainders with lcm at most \(2^r\) on each path.
For instance a query modulo \(2^r\) gives the low
\(d+r\) bits of **all** the reduced values by (1)
and \(D\mid m\). In the more general case the same
budget can pay for other moduli instead.

After these answers, allow one simultaneous menu of
polynomial sign comparisons of the true \(N_e,R_{e,T}\)
with total degree at most \(2^{1000}\), summed over the
menu. The polynomials can depend on the earlier answers.
This includes every pairwise ordering and tie across
slots for the remainders and their ratios to the labels,
by cross multiplication. The degree budget counts the
chosen menu before seeing its signs. Allow any processing
of all returned answers and independent training data.

* For a fixed \(e,T\), the quotient is monotone in \(a\)
  and has at most \(2^{114081143}\) values. While it is
  fixed, \(R=T-QN\) is affine and \(R/N=T/N-Q\) is
  monotone. Each leading word is monotone with at most
  \(2^h\) values, so their common refinement has at most
  \(2^{h+1}\) intervals. The cuts from different entries
  **add** on the same line. Including the at most \(2^{52}\)
  prefix intervals summed over slots gives at most
  \(2^{114081227+h}\) simultaneous anchor intervals.
  This also gives a compression rule. Keep only the top
  \(114081355+h\) anchor bits and fill the rest with zeros.
  At either \(h\) below, every prefix, quotient and leading
  word is then correct jointly except with probability at
  most \(2^{-128}\), by charging the dyadic cells containing
  interior cuts.
* On each interval, the adaptive remainder tree has at
  most \(2^r\) nonempty leaves. Simulate the queries on
  a uniform integer modulo the lcm of all queried moduli
  in the finite tree. A consistent path with lcm \(q\)
  then has mass \(1/q\) by CRT. Each actual leaf cuts
  out a progression of step \(q\) in the interval.
* On such a progression the sign polynomials are univariate
  in \(a\), with the same upper bound on total degree.
  Identical zeros give constant answers. The rest have
  at most \(2^{1000}\) distinct real roots altogether.
  Counting isolated ties separately leaves fewer than
  \(2^{1002}\) progression pieces.

There are thus at most \(J=2^{114082229+h+r}\) components.
On each, follow the path where every proof fails. The first
prime selected must be in its list, even if a correct proof
sometimes fails to complete. Freeze any independent random
coins. For each of six list positions the selected label on
a component runs in a progression of step \(mq\). The
[interval Brun–Titchmarsh and concavity calculation](prime_shared_distance.md)
applies with \(mq/\varphi(mq)<C\), taking \(C=12.59690\)
for \(r=0\) and \(C=34\) for \(r\le24000000\). The
step is smaller than every label. An imprimitive progression
therefore contributes zero. Otherwise \(s\) terms contribute
at most \(\min(s,2Cs/\log s)\), using one at \(s=1\).
Jensen and a union over six choices give
\[
       \Pr(\text{at least one prime selected})
         \le \frac{12C}{(52014624-h-r)\log 2}.
\]

| Leading places \(h\) | Remainder budget \(r\) | Six-choice ceiling |
| ---: | ---: | ---: |
| 0 | 0 | \(<4.20\cdot10^{-6}\) |
| 24,000,000 | 0 | \(<7.80\cdot10^{-6}\) |
| 24,000,000 | 24,000,000 | \(<.000147\) |

The same remainder budget can also cover **unreduced**
terminal-ladder simulations. For an odd prime \(\ell>3\),
the period of \(U_i\bmod\ell\) divides
\(\ell-(3/\ell)\) by Frobenius on the norm-one unit.
An anchor remainder modulo that period bound gives
every \(U_{c_e2^s}\bmod\ell\) simultaneously for every
slot and every doubling since \(c_e\) is affine in \(a\).
Reducing modulo the actual \(N_e\) first changes this
calculation. The table does not grant those later states.

## Price and open test

The ordinary path to the first reduced pair takes
27 updates. Counting all 54 squares and 108 linear
operations at the [full-width model rates](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
gives .3613–.4693 T4 seconds per slot for this arithmetic
alone. Earlier entries are shorter and reusable. This
proxy omits traffic, grid generation and ranking. The
proof and replay still take 77.165–96.389 modeled T4-days
for one successful attempt. Even granting the much
larger feature menus at zero cost fails the six-choice
target. These are analytic bounds with no fitted model,
fresh labels, timing run or independent replay.

At prefix length 29 the smaller index is at least
\(402653184\), so \(U_i>2^{704643071}\) and its quotient
exceeds \(2^{372450263}\). Equation (1) now provides a
residue of a much longer quotient. The interval count
above loses its force. A next test is whether the low
bits of that **second** true reduction can be shared or
bounded across the rounded offsets. Arbitrary middle
bits of the first reduced pair and proof feedback beyond
success or failure also require separate arguments.
