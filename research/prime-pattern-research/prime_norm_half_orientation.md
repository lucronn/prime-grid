# Choosing the side of a divisor pair by its residue

## Protocol · 2026-12-19

Test a linear replacement for the [two half sums](prime_norm_half.md)
on the fixed TF25 wheel, including its residue three at seven.
Permit a separate choice at each smaller-divisor residue
modulo any \(P\mid m,\ P\le2^{32}\). For each complementary
pair read the Liouville sign on just the selected side,
then apply an arbitrary trit lookup for that residue and
sign. Add an independent offset for the unit pair, even
granting its dependence on the Liouville sign of the label.
Require agreement with the prime bit modulo three on
squarefree prime, semiprime and three-prime labels.

Test whether nine profiles force a contradiction. Use
unbalanced triples with small factors of residue classes
\((1,u)\) for \(u=1,c,c^2\) and \((c,c)\), and a
balanced triple of classes \((1,1,c)\), with
\(c=N\bmod P\). To put the profiles on the physical
progression, count weighted products in disjoint prime
windows and one narrow common product window. Assume
Dirichlet GRH. Require a positive lower bound at every
fixed slot and slope, with the common-divisor test and
the public sieve at the slot included. Check the
nonprincipal character estimate directly and keep all
normalizations, including the width of the product window.

For a miniature control use modulus \(64\cdot3\cdot5\cdot7\)
with residues \(31,1,2,3\), respectively. Use primes
through 200,000, with the first one or two through 2,048
for the composite profiles. Enumerate lower and upper
divisors at the resulting labels. Test all side choices,
trit lookups and offsets modulo seven for the nine
profiles, including the possibility of dropping a
profile. Check character orthogonality and the
induced-character main term by direct finite sums.
Check the numerical margins by rational inequalities.
No physical integer construction.

## Linear obstruction

Fix a slot and slope. Write \(b\) for the fixed reduced label
class modulo \(m\) and \(c=b\bmod P\). At each lower proper
divisor \(1<d<\sqrt N\) the two residues are \(u=d\bmod P\)
and \(c/u\). The rule can use both residues to select the side
and to choose its two trits. It uses the same selection and
lookup for every anchor at this slot and slope. Only the
offset \(h_{\lambda(N)}\) can depend separately on the sign
of \(N\). An exact nonzero test on individual squarefree
labels can be normalized to the prime bit by rescaling the
prime offset and all entries by the same nonzero trit.

On labels with \(\lambda(N)=-1\), define \(f(u),g(u)\) as the
contributions for lower sign minus and plus, respectively.
The upper sign is opposite, so these two entries cover all
possible lookup arguments. On a semiprime the two signs
are both minus. Its only proper pair contributes \(f(u)\)
if the lower side was chosen, \(g(u)\) if the upper was chosen.

* A prime requires \(h_-=1\). A triple of distinct primes
  of classes \((1,1,c)\), each below the square root, gives
  \(1+2f(1)+f(c)=0\). Thus \(f(c)=f(1)-1\).
* If the largest prime exceeds the product of the first
  two, the proper lower divisors are those two and their
  product. With first classes \(1,u\) and last class \(c/u\),
  we obtain \(g(u)=-1-f(1)-f(u)\). Apply this at
  \(u=1,c,c^2\). First classes \(c,c\) and last class
  \(c^{-1}\) also give \(g(c^2)=-1-2f(c)\).
* Set \(z=f(1)\). The forced values in \(\mathbb F_3\) are
  \[
      \begin{array}{c|ccc}
       u&1&c&c^2\\\hline
       f(u)&z&z-1&z+1\\
       g(u)&z-1&z&z+1 .
      \end{array}
  \]
  Coincident classes already contradict the first row.
  A semiprime with smaller class \(c^2\) forces
  \(-h_+=z+1\), impossible for a semiprime with smaller
  class \(1\) or \(c\).

Seven profiles suffice. Keep the prime, the balanced triple,
the unbalanced triples beginning with \((1,c^2),(c,c)\),
and the semiprime with smaller class \(c^2\). Add either
of the matching pairs of profiles beginning with \((1,u)\)
and with smaller semiprime class \(u\), for \(u=1,c\).

This excludes exact additive trit totals on all individual
labels, hence also on all intervals including singletons.
It leaves open approximate answers, special interval
families, other decoders, use of both signs and the nonlinear
[two-sum construction](prime_norm_half.md).

The qualification on the label sign matters. For instance,
suppose it were free to suppress all even-\(\Omega\) labels
before accumulating the proper pairs. At odd \(\Omega\)
use the lower-side contribution \(\lambda(d)(1+\ell(d))\)
including \(d=1\), with \(\ell\) the additive table at
seven reduced modulo three. Complementing a divisor
negates both factors modulo three because \(\ell(N)=1\).
The full sum is twice the lower sum. At a squarefree
composite it vanishes by expanding over subsets of the
prime divisors. Each term linear in a single prime's
\(\ell\) cancels on toggling another prime. At a prime
the lower sum equals one. This is the linear factor
\(A-2B\bmod3\) of the nonlinear construction. Pricing
the extra sign in advance is a different problem.

## Witnesses at full size under Dirichlet GRH

Use the [TF25 progression](prime_norm_prefix.md) with
\(H=332192840=2k,\ X=2^H,\ K=2^{k+400}\),
\(2^{k-458}<m<2^{k-456}\) and \(s=m\Delta\) with
\(\Delta<2^{k+458}\). Seven already divides the wheel.
Changing the label class at seven to three keeps the
modulus and leaves the class reduced. For any fixed slot
and slope the labels run through
\[
 A_0+is+ma,\qquad 0\le a<K,\qquad b=A_0\bmod m.
\]
Let \(M=A_0+is+mK/2\). Thus \(X/2^{27}<M<X\).
Use natural logarithms and \(\delta=2^{-61}\).
Any \(N=b\bmod m\) with \(|\log(N/M)|<\delta\) is on
the progression since \(|N-M|<2\delta X<mK/2\).

For \(r\) primes use \(x_j=M^{\alpha_j}\) and the following
lists of \(\alpha_j\), in increasing order.
\[
 (1),\quad (1/3,2/3),\quad
 (1/4,1/3,5/12),\quad (1/8,1/4,5/8).
\]
The windows \(|\log(p_j/x_j)|<h=1/8\) are disjoint
within each list and give, respectively, a prime, a
semiprime, a balanced triple and an unbalanced triple.
Every prime exceeds \(2^{41524100}\), so at most four
primes in the windows can divide \(\Delta\). Exclude them.
The label survives the public sieve through \(2^{32}\)
and satisfies \(\gcd(A_0+ma,s)=\gcd(N,s)=1\).

Prescribe any unit classes \(v_j\bmod P\) with product
\(c\), where \(P\mid m,\ P\le 2^{32}\). Put
\(w_l(y)=\max(0,1-|y|/l)\). Count the tuples with
\(p_j=v_j\bmod P,\ N=\prod p_j=b\bmod m\) with weight
\[
 w_\delta(\log(N/M))
 \prod_{j=1}^r(\log p_j)\,w_h(\log(p_j/x_j)).
 \tag{1}
\]
We show that this gives over \(2^{k+198}\) distinct
anchors per profile even after the proof-distance cut.

### Uniform cancellation with a common frequency

For each nonprincipal Dirichlet character \(\chi\bmod m\),
each window center \(x=x_j\) and each real \(t\), we use
\[
 \left|\sum_{p\nmid\Delta}(\log p)\chi(p)p^{it}
                w_h(\log(p/x))\right|
 \le 2^{92}\sqrt x\left(1+2^{-26}\log(4+|t|)\right).
 \tag{2}
\]
To derive it put \(\epsilon=2^{-28}\) and
\(\sigma_0=1/2+\epsilon\). The character sums are bounded
by \(m\) by periodicity, hence partial summation gives
\(|L(s,\chi)|\le m|s|/\Re s\) for \(\Re s>0\).
Dirichlet GRH makes \(L\) zero free for \(\Re s>1/2\),
including imprimitive characters since the omitted Euler
factors have zeros only on \(\Re s=0\).

For the disk centered at \(2+iT\) with radius
\(R=3/2-\epsilon/2\), take the analytic logarithm with
Euler-series value at the center, of modulus at most
\(\log\zeta(2)<1\). Its real part is at most
\(B=\log(2m(4+|T|))\). At positive degree \(n\)
its Taylor coefficient in modulus is at most
\(2(B+1)R^{-n}\). Indeed, take Fourier coefficients of
the nonnegative function \(B-\Re\log L\) on the circle,
each bounded by its mean. At radius
\(r_0\le3/2-\epsilon\) the derivative is bounded by
\(2R(B+1)/(R-r_0)^2\). Therefore on the horizontal
segment from \(\sigma_0+iT\) to \(2+iT\),
\[
 |L'/L|\le12\cdot2^{56}
 \left(\log(2m)+1+\log(4+|T|)\right).
\]

The bilateral Laplace transform of the tent is
\(F_l(s)=l^{-1}(2\sinh(ls/2)/s)^2\), with its continuous
value at zero. For \(\sigma_0\le\sigma\le2\),
\[
 |F_h(\sigma+iu)|\le 2\min(h,4/(hu^2)).
\]
The integral of this majorant against \(du/(2\pi)\)
is below four, and with an extra \(\log(4+|u|)\)
below 32, by splitting at \(|u|=16\).
Use Mellin inversion for the analogous von Mangoldt sum,
integrating \(-L'/L(s-it,\chi)x^sF_h(s)\) on the line
\(\Re s=2\). Shift to \(\sigma_0\). The horizontal
integrals vanish by the displayed estimates.
Since \(\log(4+|u-t|)\le\log(4+|u|)+\log(4+|t|)\),
\(x^{\sigma_0}<3\sqrt x\) and \(\log(2m)+1<2^{27}\),
the sum in modulus is bounded by
\[
 36\cdot2^{56}\sqrt x\,
       \left(4\cdot2^{27}+32+4\log(4+|t|)\right).
\]
For higher powers there are at most \(\sqrt{2x}\)
possible bases, each contributing at most \(\log(2x)\)
over all powers. Removing those terms and the at most
four excluded primes proves (2).

### Orthogonality and the width of the product window

Enforce the product class by orthogonality modulo \(m\).
Exactly \(\varphi(P)\) characters come from modulo \(P\)
since the reduction map of unit groups is onto. In each
such term \(\overline{\chi(b)}\chi(N)=1\) on the chosen
classes. Their sum after normalization is
\(\varphi(P)/\varphi(m)\) times the unrestricted weighted
sum (1) with the individual classes still imposed.

For every other character, expand the individual class
conditions modulo \(P\). Every twist is still nonprincipal
and the sum of the absolute expansion coefficients per
axis is one. Fourier inversion of the common tent gives
the same \(t\) for every axis, along with \(M^{-it}\).
The nonnegative \(F_\delta(it)\) integrates to one against
\(dt/(2\pi)\). With the extra factor
\((1+2^{-26}\log(4+|t|))^3\) its integral is below four.
Indeed the factor is below two on \(|t|\le2/\delta=2^{62}\).
For the tail use \(F_\delta(it)\le4/(\delta t^2)\) and
\(|t|=2^{62}e^w\), giving at most
\[
 \frac2\pi\int_0^\infty e^{-w}
           (1+2^{-26}(64+w))^3\,dw<2.
\]
Thus (2) bounds the entire normalized nonprincipal
remainder by \(2^{278}\sqrt M\). Here the remainder
excludes all characters induced from \(P\).

### Lower bound and the accepted anchors

For \(2^{40000000}<y<2X,\ 2^{-62}\le\beta\le1/64\)
and one reduced class \(v\bmod P\), we have
\[
 \sum_{\substack{|\log(p/y)|<\beta\\p=v\bmod P\\p\nmid\Delta}}
      \log p\ \ge\ y\beta/(2\varphi(P)).
\]
Indeed use the [cyclotomic prime estimate, equation (39)](quadratic_line_radius_strip_grh.md)
at both endpoints. The length is at least \(2y\beta\)
and the smaller endpoint logarithm exceeds three quarters
of the larger. The two endpoint errors after weighting
by the smaller logarithm, plus endpoints and at most
four exclusions in the windows used here, total below
\(2^{60}\sqrt y\), less than \(y\beta/\varphi(P)\).
For general \(y\) in this displayed range at most four
primes dividing \(\Delta\) can lie inside the interval
by the same size bound.

For the first \(r-1\) axes restrict to \(\beta=1/64\)
at \(x_j\). Including the individual tent, each contributes
at least \(x_j/(256\varphi(P))\). For the last use
\(y=M/\prod_{j<r}p_j\) within log distance \(1/32\)
of \(x_r\), with \(\beta=\delta/2\). Both remaining tents
are at least \(1/2\), giving \(x_r2^{-66}/\varphi(P)\)
or more. Including the induced-character fraction, the
main term is at least
\[
 \frac{M2^{-82}}{\varphi(m)\varphi(P)^{r-1}}
   >2^{k+283}.
\]
The error is below \(2^{k+278}\), each tuple weighs less
than \(2^{84}\), and unique prime decomposition with
ordered disjoint windows makes the map to anchors injective.
The [proof-distance exception](prime_norm_prefix.md)
has cardinality at most \(K2^{H-3d+1}<2^k\) on each
fixed slot and slope, using \(d\ge117521799\).
After discarding those anchors the count still exceeds
\(2^{k+198}\) per profile.

### Requiring the row to fit in the survivor list

This extra check arose after the protocol. To include the
public capacity condition, use the sets just counted at
the first slope \(\Delta_0\) and any one fixed slot \(i\).
For each fixed label vary \(\Delta\) over all \(J=K/2^{32}\)
values, replacing \(a\) by \(a-i(\Delta-\Delta_0)\).
The initial displacement from the middle was below
\(2\delta X/m<K/4\), and \(iJ<K/1024\), so every anchor
remains legal. The slot label and its proof distance are
fixed. A newly shared prime with the slope costs probability
at most \(3(2^{-41524100}+1/J)\).

For each public sieve prime \(q\), the fixed label \(N_i\)
is a unit. For \(h_0=8192\) distinct companions the strike
conditions \(\Delta=-N_i/(m(j-i))\bmod q\) have \(h_0\)
distinct values. Thus the [public overflow argument](prime_norm_public_sieve.md)
applies directly on the full slope interval of length \(J\).
For a row of width \(n\) and capacity \(C\), if overflow
occurs at least \(C\) companions survive. The probability
is at most
\[
 \frac{\binom{n-1}{h_0}}{\binom C{h_0}}
 \left(\sigma^{h_0}+2^{-65536}+2^{1474576}/J\right),
 \qquad \sigma<.782087
\]
using the [refined public product](prime_norm_split.md).
The binomial ratio is below \(2^{h_0}\). The logarithm
of the main contribution is bounded above by
\[
 h_0(.782087n/C-1)+
 \frac{(1/C-1/n)h_0(h_0-1)}{2(1-h_0/C)}.
\]
This is below \(-13.27\) for \(n=2676000,\ C=2^{21}\)
and below \(-9.77\) for \(n=1338000,\ C=2^{20}\).
Including the gcd exception, the per-label loss is
less than \(2^{-14}+2^{-99}\). Apply Markov to the
fraction of each profile lost at a slope, with threshold
one half, and take a union bound over nine profiles.
For each fixed slot, **over 99.89% of slopes** retain
over \(2^{k+197}\) anchors per profile passing all these
conditions. The anchor sets can differ between profiles.
This makes no claim about which intervals a particular
adaptive search visits.

## Replay and limits

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_half_orientation.py`
for unfiltered timing and the [toy checks](prime_norm_half_orientation.py).
The toy class is 5407 modulo 6720. Its residue 31 modulo
64 was fixed for the control. The full wheel instead gives
63 modulo 64. Every argument above allows either reduced
class. The examples in order are
\(5407,381727,72607,79327,9735967,16361887,9541087,
15192607,14124127\). The script forms each label from
known primes and enumerates its divisor pairs by subsets.

All 52,488 tables failed, 60 on exactly one profile.
Dropping one profile in order gave solution counts
\(24,0,0,12,6,0,0,6,12\).
Post hoc enumeration of the 512 subsets gave two minimal
obstructions of seven profiles each, as proved above.
A separate trit enumeration using the symbolic equations
agreed on the entire miss histogram and both minimal sets.
The finite character tests covered 144 unit pairs, 36
nonprincipal twists and 516 weighted product counts over
one to three axes. Two local M4 runs including subset
minimization used .28 CPU seconds, .31 summed wall seconds
and 18,661,376 bytes peak RSS. No cloud or GPU work.

The table contradiction is exact. The physical counts
depend on Dirichlet GRH and the cited progression bounds.
The constructed sets can occupy an extremely small
fraction of anchors. Their cardinality gives no practical
estimate of average error. No training, inference,
full-size tests or proofs were run. No speedup is credited
against the [direct calendar](prime_near_fraction.md).
A remaining question is whether a restricted set of
intervals can be evaluated with a *bounded* error debit
without reading the individual divisor lists.

