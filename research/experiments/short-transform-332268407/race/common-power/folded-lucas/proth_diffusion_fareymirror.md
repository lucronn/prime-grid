# Reflecting a primitive vector in all four strict divisor sums

For the [coordinate below \(28N\)](proth_diffusion_unfold.md)
of \(N=1+29\cdot2^{332192807}\), put \(h=83048201\),
\(P=2^{h+1}\) and \(X=\sqrt P=2^{41524101}\). Group the positive
solutions of
\[
 i^2+mv=p4^h,\qquad v>4m,\qquad v-4m\equiv\pm1\bmod32,
 \qquad p\in\{1,3,5,7\}
\]
by the even folded slope \(a\equiv\pm2i/v\bmod P\),
\(0\le a\le P/2\). Write \(J(a)\) for the combined parity at
all four heights. The coordinate is \(1+\sum_a J(a)\bmod2\).

There is a disjoint matching with a local test for the XOR of
each pair. Among **all** \(P/4+1\) classes, more than **21%**
belong to matching pairs with equal bits and more than **18.5%**
belong to pairs with unequal bits. The first set cancels across
all four heights. The second gives a lower bound of \(2^{83048196}\)
surviving pairs for any procedure listing all unequal pairs in
this matching. Their aggregate parity is open. These percentages
count classes inside a single coordinate. [Replay](proth_diffusion_fareymirror.py)

The [earlier doubling rule](proth_diffusion_fareyshort.md) fails
for \(J\). Even at the target, the power slopes \(2^3,2^4\)
meet that rule but only \(2^3\) has odd four-height parity.
At \(h=19\), 6,425 of its 13,121 pairs disagree.

## A local test plus one square symbol

For odd positive coprime \(u,w\) and \(g=2^j,\ j\ge1\), write
\[
 r=gw,\quad D=u^2+r^2<P,\quad d=D\bmod32,\quad
 a=\pm r/u\bmod P,\quad L=D/P,\quad T=PY/D\bmod16 ,
\]
where \(Y\equiv r/u\bmod D\). Take \(h\ge7\). The norm bound
ensures \(16g\mid P\). Set \(\chi(w)=[w\equiv\pm3\bmod8]\),
\(e_d=\min(\pm d^{-1}\bmod32)\) using positive representatives,
and define
\[
 c(d,w)=[d\in\{9,13,21\}]\oplus
           \chi(w)[d\bmod16\in\{1,5\}].
\]
Define \(B_d(T,L)\) by XOR of the following conditions.

* Take \([2\operatorname{dist}(T,16\mathbb Z)>e_d]\).
* For \(p=3,5,7,\ C=1,2\), include one per integer \(s\) with
  \(A=(s^2-p)/C\) integral, \(Ad\equiv\pm1\bmod32\), and
  \((s+CT)^2+(C/L)^2<p\).

Let \(\psi(w,t)\) be bit zero of the [square orientation
mask](proth_diffusion_fareysymbol.md) \(\Phi_1(w,16t)\).
It depends only on \(t\bmod w\) up to sign. Then
\[
 J(a)=\psi(w,(P/(16g))u^{-1}\bmod w)
             \oplus c(d,w)\oplus B_d(T,L).                       \tag{1}
\]
For \(w=1\) use argument zero. To derive (1), complete
\((u,r)\) by \(P(b,e)\) with \(ue-rb=1\). The inner product is
\(PY=P(ub+re)\). Use the [initial sign and positive-\(C\)
correction](proth_diffusion_fareyouter.md) with the first
coefficient positive. For \(C<0\) before the trace correction
the combined odd-divisor terms are the three labels \(3,5,7\).
After multiplication by \(D\), the first bit is selected for
\(d=9,13,21\), using \(d\equiv1\bmod4\). The positive-\(C\)
correction has precisely the inequalities in \(B\). The case
\(p=1\) admits no such correction for \(D<P\). Its \(C=0\)
interval has odd labels below \(2PY/D\). Reducing modulo 32
and pairing opposite residues gives the distance test. There
is no equality at a threshold since \(2PY\) is even and \(D\)
odd. The other tests are periodic in \(T\) modulo 16 by
replacing \(s\) by \(s-16C\).

The [three nonsquare masks](proth_diffusion_fareyshort.md)
contribute \(\chi(w)\mathtt{ff}\) in total. The square mask is
\(\chi(w)\mathtt{3c}\oplus\psi(w,(P/(16g))e)\mathtt{ff}\).
The selected normalized label \(e_d\) belongs to the 3c mask
exactly when \(d\bmod16\) is 9 or 13. Since \(e\equiv u^{-1}\bmod w\),
this proves (1).

## Reflection cancels the unknown symbol

Choose \(m\ge1\), \(0<t<w\) even, \(w\) odd and \(\gcd(t,w)=1\).
Use the two first coordinates
\[
             u_\pm=(2m-1)w\pm t,\qquad D_+<P.
\]
The two arguments of \(\psi\) are opposite, so one can evaluate
the XOR with only \(c\) and \(B\). In fact, \(rY=De-u\), giving
both phases with one modular inverse. Write
\[
 \theta=\big((P/(16g))t^{-1}\bmod w\big)/w,\qquad
 T_\pm=\pm16\theta-\frac{P u_\pm}{g w D_\pm}\pmod {16}.             \tag{2}
\]
No two occurrences represent the same folded slope. A collision
would force \(ur'\pm u'r\) to be a multiple of \(P\), of
absolute value less than \(P\) by Cauchy–Schwarz. Positivity and
primitivity force identical vectors. The open intervals between
\((2m-2)w,(2m-1)w,2mw\) identify each member uniquely, and
the factorization of \(r\) gives \(g,w\).

## Averaging over residues and phases

Use \(x=w/X,\ y=t/X,\ s_0=y/x\). With these real variables
and \(\theta\) fixed, (2) and \(L_\pm\) are independent of the
two residue labels in the continuous integral. The finite
discrepancy proof below justifies this averaging. Enumerate
the 64 choices of \(w\) odd and \(t\) even modulo 16. For each
\(g,m\) there are four possible values of each \(d_\pm\).
Each ordered pair of residues occurs four times with one sign
\[
             H_{d_-,d_+}=(-1)^{c(d_-,w)+c(d_+,w)} .
\]
Negating \(t\bmod16\) gives symmetry. The replay checks
\(HH^\mathsf{T}=4I\) and the multiplicities by enumeration. It suffices to take
\(g=2,4,8\) and \(m\bmod8\), since only \(g^2\bmod32\)
matters and odd squares modulo 32 depend on residues modulo 16.
For instance \(g=2,m=1\) gives \(2I-\mathbf1\mathbf1^\mathsf{T}\).

For sign vectors \(v_\pm(d)=(-1)^{B_d(T_\pm,L_\pm)}\) the
mean sign of the pair XOR is \(v_-^\mathsf{T}Hv_+/16\).
Its absolute value is at most \(1/2\) by Cauchy–Schwarz.
Both agreement and disagreement therefore have weight at
least \(1/4\) for any geometry. Two refinements use the fact
that, at fixed \(s_0\),
\[
 dx\,dy=\frac{dL_+\,ds_0}{2\big(g^2+(2m-1+s_0)^2\big)} .
\]
Thus \(L_+\) is uniform on \((0,1)\) in the integral. At fixed
\(L_+\) the phase \(T_+\) is uniform modulo 16 and \(T_-\) is
a reflected translate of it.

1. For \(L_+<1/\sqrt7\) both vectors have only the distance
   test. They are constant between half-integers. The integral
   of the mean sign against phase is piecewise linear in the
   relative translation, with knots at integers because only
   coincident endpoints change the ordering. It suffices to
   test the 16 integer translations using the 16 unit-cell
   centers. The minima and maxima of the sum of the 16 bilinear
   forms are \(0,112\) at \(g=2\) and \(0,16\) at \(g\ge4\).
   Divide by 256 for the mean sign. Agreement has weight at
   least \(1/2\), disagreement at least \(9/32\) or \(15/32\)
   respectively.
2. On the rest of \(0<L_+<1\), whenever \(v_+\) equals a
   signed row of \(H\), one entry of \(Hv_+\) is \(\pm4\) and
   the others vanish. Both weights are then at least \(3/8\).
   The eight signed rows are exactly the sign vectors whose
   product is negative at \(g=2\), positive at \(g\ge4\).
   Their phase membership uses only \(L_+,T_+\) and the list
   of four \(d\)'s. The lists coincide at \(g=4\) and \(g\ge8\).
   Each of the two cases has certified area at least 0.2254102
   in the full unit square of \(L_+,T_+/16\), counting only
   this outer region.

For the last numerical bound the replay partitions \(L_+\) into
2,048 equal bins and keeps those strictly above \(1/\sqrt7\).
A positive-\(C\) inequality gives arcs centered at \(-s/C\bmod16\)
for allowed \(s\bmod16C\), with radius
\(\sqrt{\max(0,p/C^2-1/L_+^2)}\). Sort the endpoints of all
these arcs and the distance tests to measure the parity lengths.
Use lower radii at the left bin endpoint rounded down in units
\(2^{-20}\). Subtract twice the sum of the differences to the
right-end radii rounded up. Monotonicity makes this an upper
bound on the length where any membership can change in the bin.

## Finite bound at the target

Use only \(1\le j\le12,\ 1\le m\le4096\). For a rectangular
box in \((x,y,\theta)\) within the working region \(0<y<x\),
the main count at each of the 64 residue choices is
\(8X^2/(256\pi^2)\) times its volume. Indeed at fixed odd \(w\)
the inverse multiplier \(P/(16g)\) is a unit. Use the
[incomplete inverse-sum estimate (4)](proth_diffusion_fareyouter.md)
for the progression of \(t\) of step 16. This gives the
\(\theta\) interval length times the progression length times
\(\varphi(w)/w\), up to \(2^{4200}X^{3/4}\) per \(w\). For odd
\(b\), summing over the \(x\) interval \(I\) uses
\[
 \sum_{\substack{w/X\in I\\w\equiv b\bmod16}}\frac{\varphi(w)}w
 =\frac{X|I|}{16}\frac8{\pi^2}+O(1+\log X).
\]
Expand by odd divisors \(d\) with coefficient \(\mu(d)/d\).
Each progression count has error at most two. The tail of the
odd inverse-square series beyond \(X\) costs at most two. This
also proves uniformity in \(w\bmod16\), with total box error
below \(2^{4210}X^{7/4}\). For boundary boxes one may use
the same full-box estimate before clipping to \(y<x\), since
the short \(t\) progression used below has length less than \(w\).

Here are explicit bounds for replacing the curved tests by boxes.

* Discard \(x<2^{-40}\). Since \(0<t<w\), the removed count
  and the corresponding volume times \(P\) are each below
  \(2^{-79}P\) per \(j,m\).
* Use cubes of side \(2^{-1200}\) in the unit cube. The two
  boundary lines and the ellipse \(L_+=1\) meet cubes of
  total volume below \(2^{-1170}\), by monotonicity in \(x,y\)
  on the positive quadrant. Include the cutoff \(x=2^{-40}\)
  as a grid face. For \(U_\pm=(2m-1)x\pm y\), the phase shift
  is \(U_\pm/(gxL_\pm)\) and \(L_\pm=U_\pm^2+g^2x^2\).
  In this range \(L_\pm\ge2^{-80}\), and absolute first
  derivatives of \(L_\pm\) and the shifts are below \(2^{400}\)
  by the quotient rule. Their variation per cube is below
  \(2^{-797}\).
* The positive part under the arc square root is Lipschitz
  with constant 40, as it vanishes below \(1/\sqrt7\).
  Hence the phase thresholds, including any collapsed arcs,
  vary by less than \(2^{-390}\) on a base square. The distance
  tests have fixed endpoints. For each base square there are
  fewer than \(2^{14}\) endpoint graphs in \(\theta\) across
  both signs and every \(d,p,C,s\bmod16C\). Include the
  thickness of the \(\theta\) bins meeting the graphs. Their
  total exceptional volume is below \(2^{-370}\). It suffices
  to approximate the actual XOR test in this way, since the
  refinements above were made inside its continuous integral.
* Even summing the box error over \(2^{3600}\) cubes, 64
  residues, all \(j,m\) and both endpoints costs less than
  \(2^{7840}X^{7/4}\), below \(2^{-100}P\). Including the
  discarded and boundary volumes and the denominator change
  from \(P/4\) to \(P/4+1\) costs less than \(10^{-6}\)
  in either final fraction.

Counting both members per pair, the main proportion for \(g,m\)
is therefore
\[
 \frac8{\pi^2}\int_{2m-1}^{2m}\frac{ds}{g^2+s^2}
 =\frac8{\pi^2g}\arctan\frac{g}{g^2+2m(2m-1)} .
\]
Bound the arctangent below by \(z-z^3/3\), round each term
after division by \(g\) down in units \(2^{-48}\), and use
\(\pi<3.14160\). The proportions exceed 0.2644374 for \(g=2\)
and 0.3005483 for \(4\le g\le4096\). Multiply each by
\[
 \tfrac14+\frac{b}{\sqrt7}+\tfrac18(0.2254102)
\]
where \(b=1/4\) for agreement, and \(b=1/32,7/32\) respectively
for disagreement. With \(\sqrt7<2.64576\), the replay gives
more than 0.21055 and 0.18513 before the discrepancy allowance.

## Controls and cost

Direct enumeration of positive \(i\) and odd divisors \(v\)
checked 1,262 individual four-height bits and 363 pairs at
\(7\le h\le11\). Independent evaluation of the two individual
orientations checked another 9,547 pairs at \(h=13,16\).
At \(h=16\) the counts were 2,263 both zero, 2,104 both one,
and 4,212 unequal. The [midpoint shear](proth_diffusion_fareyshear.md)
uses a different matching for the square symbol and its coverage
overlaps this calculation.

The low-priority M4 replay used 1.2421 internal CPU seconds,
1.78 seconds elapsed and 45,596,672 bytes peak resident memory.
Pilots were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareymirror.py
~~~
