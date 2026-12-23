# Signed progressions of squared radii

## Protocol · 2026-12-20

Use the [complete-denominator reader](prime_norm_window_denominators.md)
on the [wide draw](prime_norm_window_wide.md). Keep the
one-based masks, three adaptive rows and primary and
independent proof ladders. The aim is to combine distinct
squared radii before any individual visits. Include every
power of three, the entire coprime factor and all nonunit
directions. Require agreement with complete small conic
transforms and spatial counts.

* Split at the square root of the full power of three.
  Project the signed sum onto one residue of the squared
  radius. Price the resulting linear combinations both
  individually and after summing whole valuation classes.
  Test whether any exact algebraic linear dependencies
  survive for the previous cardinal interpolation, including
  its infinite copies. Compare to a second projection with
  individual Fourier characters. Include the zero direction.
* Replace the spatial profile by a compact twice continuously
  differentiable partition of unity times a cosine. Test
  joint omission of highly divisible radii and a band of
  other progressions by a second moment over the actual
  random start and slope. Keep all inputs in the selected
  residue at the wheel primes. Include diagonal moments,
  off-diagonal congruence counts, endpoint clipping,
  nonprimitive differences and the probability cost of
  requesting any of the 67 masks. Target joint error
  below one quarter except on probability below \(2^{-64}\).
* On miniature data compare both weights, individual
  progression values, omitted and reversed phases, all
  unit masks, the compact mean, valuation totals, modular
  rank and both proof ladders. Check the second-moment
  identities against independent integer counts, with
  cases that fail when the common divisor is dropped.
  Check the analytic constants separately. The small
  experiments test identities and scale trends. Require
  a priced evaluation of the remaining signed groups to
  credit a discovery improvement. Use one offline M4
  thread, no physical labels or predictive holdouts.

### Refinement before the resonance test

After the compact tests, try replacing any preselected list
of \(2^{67}\) whole residue groups by one shared calibration
per row. Compare \(r_2(n)\) to its first \(2^{1200}\)
Ramanujan terms in the signed mesh statistic. Require all
weights to be fixed before the draw. Charge the mixed
moment and the diagonal, then retain only a reduced angle
within \(2^{2100}/R\) of each requested frequency on its
mesh \(R\). Check uniqueness, clipping of the product
over spacing primes, the coprime restriction, twist and
the cost of calibration. Compare the resulting finite
identity, including near-zero arguments, to explicit
Ramanujan sums on reduced examples. Aim for error below
\(2^{-200}\) for the entire list. This requires an
independent way to obtain the shared value before it
can receive any full-search speed credit.

## Findings

One signed sum over all radii of a specified residue
reduces to at most **two** Fourier samples of a coarser
progression, including when the residue is a nonunit.
No enumeration of the coprime component enters the
identity. For the old cardinal profile every nonempty
group is indispensable in an exact algebraic linear
combination of the group totals on a prime-bearing row.

The compact profile below keeps the exact undamped
candidate counts. In this representation one can discard
all squared radii divisible by \(3^{240}\) and a separate
set of over \(2^{999}\) entire residue classes jointly
across the draw, with probability of a quarter-unit
error below \(2^{-64}\). The number omitted is large,
but their fraction of all classes is tiny.

More generally, outside a small exceptional set of draws,
any **preselected** list of up to \(2^{67}\) groups
on unit rows has a prediction to absolute error below
\(2^{-200}\) in their sum, using just one common local
density per row, small rational frequencies and the known
input parameters. This includes groups close to a
rational resonance. The local density still needs a
calibration or the prime support of the spacing. Summing
these predictions over the full set has no such guarantee.

## Exact signed projection

Use \(H=332192840,\ X=2^H,\ Y=8\cdot3^{209590327}\),
\(D=3^{69863450},\ s=34931725\). Use the scale-one
[wide wheel](prime_norm_window_wide.md) \(m\) with
\(3^{2s}\Vert m\), containing all primes through \(2^{25}\)
and no larger primes. Write the [row parameters](prime_norm_window_turns.md)
as
\[
 \begin{split}
  N&=2^a,\quad a=22,21,21,\quad Z=(2^{22}-1)(2^{21}-1),\\
  A&=o+mx,\qquad S=m\Delta,\qquad
      \Delta=1+Z(c+y),\\
  K&=2^{166100000},\quad 0\le x<K,\quad 0\le y<K/2^{66}.
 \end{split}
\]
Here \(o,c\) are the prescribed placement constants for
this wheel and row, and \(x,y\) are independent uniform
integers. In particular \(D\mid S,\ 3\nmid S/D\),
\(A=1\bmod D\), \(A=5\bmod8\), and
\((A,m)=1\). The labels \(M_i=A+iS,\ 0\le i<N-1\)
lie in \([Y,2Y)\). As before \(U\) is the full row or
the set where one specified bit of \(i+1\) is one.

Put \(R=3^j,\ 1\le j\le s,\ T=S/R\), so \(S\mid T^2\).
For a real spatial weight \(F\) let
\[
 b_k=r_2(A+kT)F(A+kT),\qquad
 X_{R,h}=\frac1R\sum_{k\in\mathbb Z}b_k e(hk/R),
 \qquad e(t)=\exp(2\pi i t),                                 \tag{1}
\]
with negative arguments assigned zero. In the
[radial sum](prime_norm_window_denominators.md) the entire
contribution for squared radius \(v=t\bmod R\) equals
\[
               G_t=\sum_{\substack{h\bmod R\\ 4Ah^2=t\bmod R}}
                                             X_{R,h}.       \tag{2}
\]
One can define these groups directly by finite Fourier
projection on the coordinate torus modulo \(S\). For
the smooth profiles here the definition agrees with
continuous Poisson summation. The compact radial function
below is \(C^2\), with integrable third weak derivatives
in the plane, giving an absolutely convergent Fourier
sum in two dimensions.

To prove (2), apply the multiplier \([|\xi|^2=t\bmod R]\)
to the indicator of \(|z|^2=A\bmod S\). At a physical
integer site \(z\) this is convolution with shifts \(Tu\)
for \(u\in(\mathbb Z/R)^2\). The shifted indicator vanishes
unless \(|z|^2=A+kT\). Then the remaining condition is
\(2z\cdot u=k\bmod R\). One coordinate of \(z\) is a
unit at three. The exponential sum on this line vanishes
unless its frequency is \(2hz\bmod R\), in which case
the normalized result is \(e(hk/R)/R\). The norm of that
frequency is \(4Ah^2\bmod R\). Summing the spatial weights
proves (2) without any assumption on the other factors
of \(S\).

For \(t=3^{2d}u\ne0\bmod R\) with \(3\nmid u\) there
are solutions exactly when \(u/A=1\bmod3\). Choose one
of the roots \(4Ah_0^2=u\bmod 3^{j-2d}\). The two
families of lifts in (2) impose \(3^d\mid k\) by
orthogonality. Hence
\[
 G_t=2\Re X_{R/3^d,3^d h_0},\qquad
 G_0=X_{3^{\lceil j/2\rceil},0}.                             \tag{3}
\]
Here \(k=3^d k'\) and the surviving phase is
\(e(h_0 k'/3^{j-2d})\). Thus the frequency on the
reduced mesh retains a factor \(3^d\). All nonzero
residues of odd valuation give zero.
For \(j=s\) there are \(1+(3^{s+1}-1)/8\) structurally
active groups. In particular the smallest mesh in (3)
has \(\log_2 R'\ge27682737\). In (3) each mesh uses
its own \(T'=S/R'\).

Write \(H_j=X_{3^j,0}\), and let \(H_0\) be the desired
sum over \(n=A\bmod S\). All frequencies with \(3^j\)
dividing both coordinates together give \(H_j\).
Indeed the circle modulo \(S/3^j\) has \(3^j\) lifts
per point. In the projected spatial indicator this gives
\(3^{-j}[n=A\bmod S/3^j]\). Since three is inert,
\(3^j\) divides both coordinates exactly when \(3^{2j}\)
divides their squared norm. Thus the valuation classes
give \(H_j-H_{j+1}\) for \(0\le j<s\), with tail \(H_s\).
In particular the unit stratum alone still involves \(H_0\).

### Why exact linear dependence fails for the old profile

For this paragraph take the exponential cardinal profile
(1) of the [previous calculation](prime_norm_window_denominators.md)
with \(P=4NS,\ b=192\log2,\ q_0=2^{-192/P}\).
On a row with \((A,S)=1\), the full family of
\(X_{R,h}\) for \(0\le h<R\) and all its \(a+1\) masks
is linearly independent over the algebraic numbers.
This concerns the values with **all** later copies included.

Freeze \(q_0^{-M_i}\) in the coefficients, replacing only
\(q_0^n\) by \(q^n\). A proposed relation now gives a
series with coefficients \(r_2(n)\) times an algebraic
periodic sequence of period \(P\). The sequence includes
the progression indicator, the squared cardinal factors
and phases \(e(h(n-A)/S)\). Its finite Fourier expansion
makes the series a linear combination of translates
\(\Theta(\tau+l/P)\), where \(q=e(\tau)\) and
\(\Theta(\tau)=\sum_{n\ge0}r_2(n)q^n\).
This is a holomorphic weight-one form on \(\Gamma(4P^2)\).
Indeed the ordinary theta square has level four and
character \(\chi_{-4}\), and conjugating this subgroup
by translation by \(l/P\) lands in the kernel of the
character. Cusp expansions are algebraic in fractional
powers of \(q\). For example factor the rational change
of argument of \(\theta_3(2\tau)^2\) at a cusp into
an integral unimodular map followed in matrix order by
an upper triangular rational map. The theta transformations
permute the three squared theta constants up to roots
of unity, leaving rational scaling and translation.

If the form is nonzero, multiply its weight-one translates
over cosets in the full modular group. The product \(V\)
is nonzero and has level one and weight the index \(I\).
Then \(V^{12}/\Delta_{\rm mod}^{I}\), using the modular
discriminant, has poles only at the cusp, hence is a
nonzero polynomial in the modular invariant \(j_{\rm mod}\)
with algebraic coefficients by its expansion. By the
Barré-Sirieix–Diaz–Gramain–Philibert theorem on Mahler's
conjecture, \(j_{\rm mod}\) is transcendental at a
nonzero algebraic nome of modulus below one. Thus a
zero at \(q_0\) forces the original form to vanish identically.

Every residue \(A+dT+vS\bmod P\) is represented by
two squares modulo \(P\). It is a unit at all odd primes
of \(P\) and is five modulo eight. Lift the local
representations and combine the coordinates by CRT.
The resulting integer norm gives an actual nonzero
\(r_2\) coefficient in that residue. Hold \(d\bmod R\)
fixed and vary \(v\bmod L,\ L=4N\). The periodic sequence
therefore vanishes at all \(L\) inputs. The shifted
cardinal matrix has eigenvalues, up to the Fourier sign,
\[
 e(kd/(LR))\left[(1-k/L)+(k/L)e(-d/R)\right],
                  \qquad 0\le k<L .
\]
These are nonzero because \(R\) is odd. Invert the
matrix. The flag and bit vectors are independent by
testing one-based addresses \(2^\ell\) and then 3.
Removing the nonzero factors \(q_0^{-M_i}\) and inverting
the Fourier transform in \(d\) proves independence.
Disjoint nonempty groups in (2) inherit it. This argument
leaves approximation and nonlinear operations open.

## Compact interpolation and a joint cancellation estimate

Let \(B(x)=1-10z^3+15z^4-6z^5\) for \(z=|x|\le1\)
and zero outside. It is decreasing for \(0<x<1\),
with \(B(x)+B(1-x)=1\) on \([0,1]\). Use
\[
 W_U(x)=\cos(2\pi x)\sum_{i\in U}B(x-i),\qquad
 F(t)=W_U((t-A)/S).                                         \tag{4}
\]
At the original progression this gives precisely the
desired masking, including zero before and after the row.
It costs no error from later copies. On every \(R>1\)
mesh the sum of \(w_k=W_U(k/R)\) is zero: summing over
the translates leaves \(|U|\) at every fractional part
before the cosine. Also \(|w_k|\le1\), fewer than \(NR\)
indices occur, and the total variation is at most \(8N\).
For one bump the variation of the bump is two and the
other product-rule term integrates to four by the
partition identity.

The estimates below are over the original independent
start and slope in each row. They require no assumptions
about prime frequency. For every \(1\le j\le s\),
\[
                 \mathbb E|H_j|^2
             \le 2^{112}/3^j+2^{-3000}.                     \tag{5}
\]
Consequently with probability of loss below \(2^{-65}\)
one has \(|H_j|<1/8\) simultaneously for every one of
the 67 masks and every \(120\le j\le s\). Sum (5)
geometrically and multiply by \(67\cdot64\).
In particular all levels from 120 onwards telescope to
a quantity that can be dropped on that event.

### A short-divisor bound for the diagonal

Put \(n_k=A+kT\) on the open support
\(-R<k<(N-1)R\). Then \(Y-S<n_k<3Y<2X\).
These are units modulo \(m\) and five modulo eight.
Indeed \(m/R\) still contains every prime in the
wheel and is divisible by eight. Let \(U_0=2^{166096424}\),
so \(\sqrt{n_k}<U_0\). For the part \(M\) of \(n_k\)
supported on split primes the two-square formula gives
\(r_2(n_k)\le4\tau(M)\). The elementary inequality
\[
          \tau(M)^2\le16\sum_{d\mid M,\ d\le\sqrt M}
                                    5^{\Omega(d)}            \tag{6}
\]
uses prime factors with multiplicity. There are at
least \(\tau(M)/2\) short divisors. Apply Hölder
with exponents 4 and \(4/3\) to \(5^{\Omega(d)/4}\)
times its reciprocal on those divisors. The cube of
\(\sum_{d\mid M}5^{-\Omega(d)/3}\) is at most
\(\tau(M)^2\). Check exponents one and two directly,
then use \((1-5^{-1/3})^{-3}<16\) for exponents
at least three.

At fixed slope the probability of \(d\mid n_k\) is
at most \(1/d+1/K\) for \(d\) coprime to \(m\).
All primes of \(M\) exceed \(2^{25}\). At
\(\sigma=1+1/(32\log U_0)\) the expected short sum
in (6) is at most
\[
 (1+U_0/K)e^{1/32+2^{-19}}
       [\zeta(\sigma)L(\sigma,\chi_{-4})]^{5/2}.
\]
For each split prime above the cutoff compare
\((1-5p^{-\sigma})^{-1}\) to
\((1-p^{-\sigma})^{-5}\). The total logarithmic excess
is at most \(25\sum_{n>2^{25}}n^{-2}<2^{-19}\).
Other factors on the right are at least one.
Since \(L(\sigma,\chi_{-4})\le1\) by alternation and
\(\zeta(\sigma)\le1+32\log U_0<2^{32}\), this yields
\[
                  \mathbb E r_2(n_k)^2<2^{89}.              \tag{7}
\]

### The off-diagonal mean and its error

For distinct \(k,l\), define
\(c_m=2\pi\prod_{p\mid m,\ p\ {\rm odd}}(1-\chi_{-4}(p)/p)\).
One has \(c_m<2^{11}\) by summing \(1/(4i-1)\) for
at most \(2^{25}\) inert primes. Write \(h=|k-l|\).
Then
\[
 \mathbb E[r_2(n_k)r_2(n_l)]
   = c_m^2\sum_{\substack{r\mid h\\ (r,m)=1}}
                        \frac{\varphi(r)}{r^2}
        + O_*(2^{-3300}\tau(h)),                            \tag{8}
\]
where \(O_*(u)\) denotes a quantity of magnitude at most
\(u\). The common divisors in this formula matter.

For a nonsquare five modulo eight we have exactly
\(r_2(n)=8\sum_{d\mid n,\ d<\sqrt n}\chi_{-4}(d)\),
by pairing divisors. For each \(d,e\le U_0\) coprime
to \(m\), the two congruences \(d\mid n_k,\ e\mid n_l\)
on the draw have lattice index \(de/\gcd(d,e,k-l)\).
To see compatibility, change variables modulo
\(\operatorname{lcm}(d,e)\) to the uniform intercept
and spacing, since \(m,(m/R)Z\) are units there.
The spacing must satisfy \((k-l)T=0\bmod(d,e)\).
The bounds \(d^2<n_k,\ e^2<n_l\) clip the draw
rectangle by two half-planes.

Replace the lattice count by the number of integer
points in that clip times \(\gcd(d,e,k-l)/(de)\).
With \(\lambda\) the shortest nonzero homogeneous
vector in sup norm the error is at most
\(32(1+K/\lambda)\). Indeed slice the convex polygon
parallel to a shortest vector, whose Euclidean length
is between \(\lambda\) and \(\sqrt2\lambda\). Parallel
lines have spacing the determinant divided by that length,
and this spacing is at least \(\lambda/2\) by reducing a
second basis vector along the first. Equivalently one
may use a Euclidean shortest vector throughout, with
spacing at least \(\sqrt3/2\) times its length.
Count the points on each line to within one. The
lengths of parallel sections are unimodal with total
variation at most \(4K\), so summation versus area
costs at most \(4K/\lambda\). Applying the same comparison
to the integer lattice divided by the index fits the
displayed bound.

For completeness the summed reciprocal shortest length
is bounded by
\[
             \sum_{d,e\le U_0}\frac1{\lambda}
                          \le2^{180}U_0\tau(h),              \tag{9}
\]
with the same coprime restriction. Put
\(L_k(v,w)=Rv+kZw\). Pigeonholing the square of side
\(U_0+1\) gives \(\lambda\le U_0\). At dyadic scale
\(V/2<\lambda\le V\), charge \(2/V\) times
\[
 \sum_{0<\|(v,w)\|_\infty\le V}
             \tau_{U_0}(L_k(v,w))\,\tau_{U_0}(L_l(v,w)),
\]
where \(\tau_{U_0}\) counts positive divisors through
\(U_0\), taking value \(U_0\) at zero.

* When both forms are nonzero and \(V<2^{55366000}\),
  each magnitude is below \(2^{110732100}\).
  Use \(\tau(n)\le2^{1024}n^{1/8}\) from the
  [shell estimate](prime_norm_window_shell.md). Even
  \(2^{2055}V2^{110732100/4}<U_0\).
* For larger \(V\) divide each form by \(g=\gcd(R,kZ)\),
  a power of three with \(\tau(g)<2^{26}\). The remaining
  primitive form has largest coefficient \(b'\le V\).
  Each nonzero value through \(2b'V\) in absolute value
  has at most \(3V/b'\) preimages. Thus its original
  divisor-square sum is below
  \(12V^2\,2^{52}(1+\log(2b'V))^3<2^{142}V^2\)
  by \(\tau(n)^2\le d_4(n)\) and the elementary
  summatory bound for the ordered four-divisor function.
  Apply Cauchy to the two forms.
* On \(L_k=0\) write \((v,w)=i(kZ/g,-R/g)\).
  The other form has divisor count at most
  \(2^{26}2^{43}\tau(h)\tau(|i|)\), since \(Z<2^{43}\).
  Sum over \(0<|i|\le V\) and include the other zero line.
  Both forms cannot vanish away from the origin.

There are fewer than \(2^{28}\) scales. These estimates
give (9). After normalization by \(K^2/2^{66}\) and
the two factors of eight, the lattice error is at most
\(2^{180+166096424+66+12-166100000}\tau(h)\).

It remains to evaluate the index main term at each
point of the draw, retaining its actual two cutoffs.
Use \(\gcd(d,e,h)=\sum_{r\mid d,e,h}\varphi(r)\).
The two remaining harmonic sums are cut at
\(\sqrt{n_k}/r,\sqrt{n_l}/r\) respectively, on integers
coprime to \(m\). Each differs from \(c_m/8\) by at
most \(2\tau(\operatorname{rad}m)r/\sqrt{n_k}\) or
the corresponding \(l\) expression, by exclusion of
the wheel primes and the alternating tail. These
errors are below \(2^{-90000000}\), since
\(r<NR,\ \sqrt{n_k}>2^{166096402}\) and there are
at most \(2^{24}\) wheel primes. This proves (8).

### Cancellation in whole classes

For a zero-sum weight sequence of modulus at most one
and total variation \(V_w\) on this support,
\(\left|\sum_{k=c\bmod r}w_k\right|\le V_w\) by
summation by parts against \([k=c\bmod r]-1/r\).
In (8) for \(r\le R\) retain the nonnegative diagonal
when bounding the resulting sum of squared residue sums.
Each \(r\) costs at most \(V_w^2\) before normalization
and \(c_m^2\). For \(r>R\), count at most
\(2(NR)^2/r\) ordered distinct pairs of difference
divisible by \(r\), each weighted at most \(1/r\).
After division by \(R^2\), the two main terms cost at
most \(c_m^2(V_w^2+2N^2)/R\). The average divisor count
on differences is bounded by \(2(1+\log(NR))\).
Thus the summed error in (8) costs below \(2^{-3000}\).
With \(V_w\le8N\) and (7) the diagonal costs at most
\(N2^{89}/R\), proving (5).

For \(R=3^s\), simultaneously consider
\(2\le t\le2^{1000},\ 3\nmid t\). The residue \(4At^2\bmod R\)
corresponds to \(2\Re X_{R,t}\) and is distinct for every
such \(t\), since \(4\cdot2^{2000}<R\). In (1) the modulated
weights have zero sum by the partition identity and
\(t\ne\pm1\bmod R\), and variation below \(2^{1030}\).
The same bound gives \(\mathbb E|X_{R,t}|^2<2^{-2999}\).
Cauchy and Markov bound the probability of an absolute sum
at least \(1/8\) over these groups in any mask by
\(67\cdot64\cdot2^{2000}\cdot4\cdot2^{-2999}<2^{-980}\).
These are unit classes disjoint from the dropped tail.
This proves the joint cancellation claim, allowing even
an adaptive subset of this specified band.

## A single rational angle for each preselected group

Use a mesh in (3) with original \(j=s\), so
\(\log_2 R\ge27682737\) after any reduction. Put
\(D_0=2^{1200}\), \(\eta=2^{2100}\). For frequency
\(h\bmod R\) find a reduced rational \(a/r\), modulo
one, satisfying
\[
              r\le D_0,\qquad
              \|h/R-a/r\|\le\eta/R.                         \tag{10}
\]
There is at most one since \(2\eta D_0^2<R\). All such
fractions are continued-fraction convergents, using the
closest lift. Define
\[
 \Phi_U(u)=\int_{\mathbb R}W_U(x)e(ux)\,dx,\qquad
 c_S=2\pi\prod_{\substack{p\mid S\\p\ {\rm odd}}}
                                     (1-\chi_{-4}(p)/p).
\]
On unit rows \((A,S)=1\), the prediction is zero if
there is no such angle or \((r,S)>1\). Otherwise it is
\[
 \boxed{c_S\,\frac{\chi_{-4}(r)}r\,
      e(-a A T^{-1}/r)\,\Phi_U(h-aR/r)} .                    \tag{11}
\]
Here the inverse is modulo \(r\), and the phase at \(r=1\)
is one. Use the closest lift also in the argument of
\(\Phi_U\). The following error bounds apply to any
set of at most \(2^{200}\) fixed mesh, frequency and mask
requests across the draw. This covers the frequencies
of any \(2^{67}\) preselected groups and their calibrations
since \(A=1\bmod 3^s\). The specified exceptional
probabilities are unconditional over the random inputs.
No conditioning on a rare successful prime is used.

### Replacing the coefficients in mean square

Write \(c_d(n)=\sum_{a\bmod d}^* e(an/d)\) only in
the following Ramanujan expansion, with the argument
distinguishing these sums from the density constants.
\[
 P_0(n)=c_m\sum_{\substack{d\le D_0\\ (d,m)=1}}
                         \frac{\chi_{-4}(d)}d c_d(n).
\]
Let \(X^0_{R,h}\) denote (1) with \(P_0\) replacing \(r_2\).
Then
\[
                 \mathbb E|X_{R,h}-X^0_{R,h}|^2
                               <2^{-1100}.                  \tag{12}
\]
Indeed \(c_d(n)=\sum_{l\mid d,n}l\mu(d/l)\), so \(P_0\)
is a sum of divisibility indicators through \(D_0\)
with coefficients bounded by \(c_m(1+\log D_0)<2^{22}\).
The lattice proof of (8) applies to both mixed products
and the product of the two truncations. Leave the
half-planes out for the corresponding uncut divisors.
Even two new coefficients cost at most \(2^{44}\) times
the previous error.

In the index main term for \(k\ne l\) the uniform
intercept and slope rules give
\[
 \begin{split}
  \mathbb E_* [d\mid n_k]\,c_r(n_l)
    &=\frac{\varphi(r)}d[r\mid d,\ r\mid k-l],\\
  \mathbb E_* c_b(n_k)c_r(n_l)
    &=\varphi(r)[b=r,\ r\mid k-l].
 \end{split}
\]
The first identity fixes \(n_k=0\bmod d\) then averages
the additive phase over all lifts and slopes. The second
first sums the intercept, forcing opposite reduced
frequencies. Thus the three main terms involving \(P_0\)
all use the sum in (8) limited to \(r\le D_0\), up to
the same negligible harmonic tail. Only \(r>D_0\)
survives in the difference. Its total cost is bounded
by \(2c_m^2 N^2/D_0\) by counting differences. On the
diagonal use (7) and \(|P_0|\le c_mD_0\), costing at
most \(2N(2^{89}+c_m^2D_0^2)/R\). Together with the
lattice error this gives (12). In particular all
\(2^{200}\) requests have error below \(2^{-300}\)
except on probability at most \(2^{-300}\).

### Collapsing the truncated expansion

At a unit row, for \(p\mid T\) all \(n_k\) are units
at \(p\), so \(p^2\mid d\) gives zero in the Ramanujan
sum. Write every remaining \(d=gr\) with \(g\mid T\)
squarefree and \((r,T)=1\). Then
\(c_d(n_k)=\mu(g)c_r(n_k)\). A primitive numerator
\(z\bmod r\) at \(n_k\) has frequency \(zT/r\) in \(k\).
Only \(-zT/r=a/r\bmod1\) can meet (10), giving the
phase in (11). Every other frequency contributes a
normalized mesh sum bounded by \(2^{27}/\eta\) by
partial summation with the variation of \(W_U\).
The total error from them is at most
\(c_mD_0\,2^{27}/\eta<2^{-850}\).

For the retained angle there is a factor
\[
 c_m\sum_{\substack{g\mid T,\ g\le D_0/r\\ (g,m)=1}}
                              \frac{\mu(g)\chi_{-4}(g)}g .
\]
On extending this sum to all such divisors one obtains
exactly \(c_S\), since \(T\) contains all primes of
\(S\). After including the \(1/r\) the absolute change
is at most
\[
 c_m D_0^{-1/2}\sum_{\substack{g\mid T\\ (g,m)=1}}g^{-1/2}.
\]
Every such \(g\) divides \(\Delta\) and is coprime to
\(Z\). Its probability is at most \(1/g+2^{66}/K\)
by counting slopes. Since \(\Delta<X\), the expectation
of this last divisor sum is below
\(\zeta(3/2)+2^{67}\sqrt X/K<4\). It is below \(2^{160}\)
on all three rows except on probability below \(2^{-156}\).
Even after multiplying by \(N\), the change is below
\(2^{-400}\). The same event gives \(|c_S|<2^{171}\).
For \(|u|=|h-aR/r|\le\eta\), replacing the normalized
mesh sum by \(\Phi_U(u)\) costs at most
\(N(8+2\pi\eta)/R\) before this density factor, by
total variation. This proves (11) to within \(2^{-299}\)
for the entire fixed set outside probability below \(2^{-155}\).

### The one shared value and its cost

At \(h=1\), (10) picks zero. By periodizing \(B\),
\(\Phi_U(1)=|U|/2\). Thus a single flag value
\(2X_{3^s,1}/(N-1)\) can replace \(c_S\) in all the
predictions on its row, adding error at most
\(2N\,2^{-299}/(N-1)\) per frequency. Combining the
two conjugates and summing \(2^{67}\) group errors
still costs less than \(2^{-200}\). This is conditional
on obtaining the calibration to sufficient precision.
It does not require evaluating the whole Ramanujan sum.

The other factors have a short expression. With
\(\widehat B_+(u)=\int B(x)e(ux)dx\),
\[
 \Phi_U(u)=
 \tfrac12[\widehat B_+(u-1)+\widehat B_+(u+1)]
                         \sum_{i\in U} e(ui).
\]
The last factor uses the [binary products](prime_norm_window_comb.py).
For the two integrals use evenness and moments of
degrees zero through five on \([0,1]\). At \(z=2\pi i u\)
they obey \(I_0=(e^z-1)/z,\ I_j=(e^z-jI_{j-1})/z\),
with \(I_j=1/(j+1)\) at zero. The rational arguments
have denominator at most \(D_0\), so a nonzero one
has magnitude at least \(2^{-1200}\). Bound cancellation
by six inverse powers, use reduced phases and enclose
the result when implementing this recurrence. The
near-zero controls use 8,200 bits. The prediction also
needs the mesh index, a continued-fraction calculation
on the given frequency, and remainders of the wide
row inputs. A full-width cost model must include this
work even when the small-modulus outputs are shared.

An independently known prime support would allow the
local product instead of the flag calibration. The
draw supplies neither the full list for \(\Delta\) nor
a fast algorithm for \(X_{3^s,1}\). Furthermore the
prediction precision is certified only on a preselected
set of bounded size. Summing over all residue classes,
or amplifying a difference by an unbounded scale,
requires a new error analysis.

### Two tests without the calibration

The resonance proof uses only a fixed, bounded, compact
weight of small enough variation in (12) and the
one-angle approximation. Try averaging the first
\(2^{19}\) cosine harmonics in place of the single
cosine. Compute a rigorous enclosure of \(c_m\) using
the wheel primes. Test whether any 128 selected classes
from the predicted list can be omitted before rounding
and parity, including the nonzero integer offsets in
the raw answers. Target less than .01 additional
probability loss on all rows. Separately try a positive
squared sine quotient of width \(3^{160}\). Bound
simultaneously every adaptive short list and test
subsampling with and without amplitude correction.
Charge any increased bandwidth. These tests change
the interpolation only between the same target labels.

#### Rounding away a nonzero group

Let \(J=2^{19}\) and replace the cosine in (4) by
\(J^{-1}\sum_{l=1}^J\cos(2\pi l x)\). This keeps the
original samples, has modulus at most one and variation
below \(2^{45}\) after the bump sum. Thus (12) still
holds. The far-angle estimate uses \(2^{45}\) in place
of \(2^{27}\), which still gives less than \(2^{-840}\).
The same bounds on the finite list hold with this new
\(\Phi_U\). To keep the role of the density explicit,
apply the proof before making the single-flag substitution.

The [wheel check](prime_norm_window_triad_round.py) gives
\(7.9999334<c_m<7.9999336\). It includes all 2,063,688
odd primes through \(2^{25}\), using interval arithmetic
through \(2^{14}\). Above this, evaluate the linear and
quadratic log terms by integer floors at scale \(2^{56}\).
The two floor errors per prime plus
\(\sum_{n>2^{14}}1/n^3<2^{-28}\) cover the remaining error.
Set
\[
 Z_\Delta=\sum_{p\mid\Delta,\ p>2^{25}}1/p .
\]
Counting slopes gives expectation at most
\(\sum_{n>2^{25}}n^{-2}+2^{66}(1+\log X)/K<2^{-25}\).
For the strict inequality use the gap between the integral
and sum already on the first unit interval.
Thus \(Z_\Delta\le2^{-16}\) outside probability \(2^{-9}\)
per row. Also \(\Pr((A,S)>1)\le\mathbb E Z_\Delta+H/K
<2^{-24}\) by counting starts. On the good event,
\[
             c_m(1-2^{-16})\le c_S\le c_m\exp(2^{-16}).
\]

If \(r=1\) in (11), the integer transform is \(|U|/(2J)\)
for \(1\le|u|\le J\) and zero otherwise, by periodizing
the bumps. Both conjugates form the nonzero group.
Its prediction \(c_S|U|/J\) differs from **a multiple
of 16** by at most .001525. For a flag use \(8N/J\),
for a bit use \(4N/J\). The flag bound includes the
missing word as \(8/J\). The zero group has prediction
zero. For any other surviving denominator, \(r>2^{25}\).
By the geometric series the mean absolute cosine sum
divided by \(J\) is at most \((1+\log J)/J\), integrating
\(\min(1,1/(2J\|x\|))\). Thus the magnitude of the
two predicted conjugates is below
\(2c_S N(1+\log J)/(J2^{25})<.000055\).

Together with (12), each of the preselected groups
therefore lies within \(1/640\) of a multiple of 16.
This holds jointly outside probability
\(3(2^{-9}+2^{-24})+2^{-155}<.006\).
Any 128 such groups can be dropped per mask, even
adaptively within the list. The lost fraction is below
.2 and the lost integer part is divisible by 16,
so the rounded count divided by eight has identical
parity. This is a guarantee on the **final bit** with
a remaining numerical error allowance of .3. Keeping
only those 128 groups instead would return zero bits.

#### A fully adaptive list and an amplitude correction

Alternatively put \(J=3^{160}\) and multiply the bump
sum by the nonnegative squared quotient
\[
                \left(\frac{\sin(\pi J x)}
                             {J\sin(\pi x)}\right)^2 .
\]
It is one at all integers. Every reduced mesh in (3)
is a multiple of \(J\). By partition and Fourier
orthogonality the mesh weights sum to \(R|U|/J\)
on a mesh of size \(R\). Thus \(|X_{R,h}|\le X_{R,0}\)
for every frequency, even after seeing the entire draw.
The first-moment bound
\(\mathbb E r_2(n_k)\le8(1+\log U_0+U_0/K)<2^{30}\)
gives \(\mathbb E X_{R,0}\le2^{52}/J\).
The probability of any required mesh mean above
\(2^{-100}\) is at most \(67s\,2^{152}/J<2^{-69}\).
On the complementary event **any** \(2^{67}\) groups
in (2) together have absolute sum at most \(2^{-32}\).
This includes lists chosen from the true signed values.
Such a list can be erased at that cost and cannot recover
a positive integer count by unscaled summation.

An important exception is amplification. Summing just
the frequencies \(J\mid h\) in (1), then multiplying
by \(J\), gives the full answer exactly. Orthogonality
leaves only the mesh with step \(S/J\). The quotient
kills every off-center mesh sample there. This also
equals multiplying the sum over \(J^2\mid t\) in (2)
by \(J\), since \(J^2\mid3^s\). The smaller spacing
leaves an interpolation with frequencies through \(J-1\)
in the slot variable. At the spatial samples it still
asks for exactly the unknown original counts. There
are \(1+(3^{s-319}-1)/8\) active residue classes on
the retained side from the root formula, and the needed
absolute integration tolerance tightens by the same
factor \(J\). Taking \(J=3^s\) directly in (1) leaves
a single mode with all off-center inputs identically
zero. Its evaluation by the spatial formula is the
original problem with a known scalar divisor.

## Replays and cost

Run on one low-priority M4 thread in the project directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_triad.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_triad_check.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_triad_resonance.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_triad_round.py
~~~

The [projection replay](prime_norm_window_triad.py)
used \((R,S)=(3,72),(9,162),(9,648),(27,729)\).
It periodized the true two-dimensional input on the
full coordinate grid modulo \(S\), separately transformed
the circle indicator and grouped the products by
squared radius. With three positions and all three masks,
the old profile used \(b=32\log2\) through \(4P-1\).
The compact version fit in one period. The first omitted
turn of the old profile and the rest together cost less
than \(9P\cdot6\cdot2^{-128}\exp(\beta M_{\max})<10^{-20}\)
in any tested group by (2) and the disk bound.
All 288 projected totals agreed with both the mesh DFT
and the lifted-root formula within \(9\cdot10^{-13}\).
The 42 valuation totals and 48 shifted interpolation
matrices passed. Reversing the squared-radius classes
or omitting the nonunits affected all eight input-profile
pairs. Dropping the origin affected five at threshold .01.
A separately developed check of 825 projection coefficients
included 33 off-grid zeros and had error below
\(1.17\cdot10^{-13}\).

At unit 4,536, starting at 21,709, use 21 miniature labels
with widths 7, 3, 1 and strides 1, 2, 4. The 153 mask
totals matched direct positive counts in all 53 rows.
Omitting all nonunit groups changed a count by at least
a quarter in every row at this small mesh. The 5,355
panels gave 1,492 passes, 3,213 rejects and 650 empty
addresses. Both ladders and trial primality agreed on
15 distinct selected numbers. Repeated selections test
the decoder only.

The [moment controls](prime_norm_window_triad_check.py)
checked (6) at 50,000 integers, 6,250 signed short sums,
216 complete and 216 clipped pairs with 173 active clips.
Ignoring the common divisor failed six complete pairs.
All 16 separated main terms agreed within
\(4.55\cdot10^{-13}\). On 768 placements per spacing
mesh, the raw compact average behaved as follows.

| Mesh | Root mean square | Magnitude at least .25 |
| ---: | ---: | ---: |
| 3 | 7.0483 | 743 |
| 9 | 3.8997 | 713 |
| 27 | 2.1998 | 686 |
| 81 | 1.1261 | 638 |

These small meshes are far below the analytical threshold.
The first arithmetic check caught a too-small exponent
in the coarse upper bound on the product of two small
scale limits. Increasing 110,731,600 to 110,732,100
retained the required slack in (9). The rerun passed.

The [resonance controls](prime_norm_window_triad_resonance.py)
checked 125 pairs of mixed means, 236,193 Ramanujan
inputs and 481 combined rational coefficients. Reversing
the phase affected 450 coefficients at tolerance .01.
On mesh 19,683 with cutoff 35, 962 neighboring
frequencies matched the single-angle prediction within
\(1.10\cdot10^{-7}\). The maximum numerical difference
between the selected finite mesh integral and its
continuous value was \(2.69\cdot10^{-15}\).
These tests compare the truncated series, with (12)
covering the physical replacement.

The [rounding controls](prime_norm_window_triad_round.py)
checked 1,641 cosine frequencies, 90 preserved masks,
45 amplitude corrections and 39 corrected squared-radius
projections. All ten tests omitting the nontrivial
amplitude correction missed the count. Independent
analytical reviews covered (2), the cardinal
independence proof, lattice constants, diagonal bound,
mixed means, coprime restriction and calibration.
Numerical transforms used floating point. Physical
probability bounds use the estimates above.

Six timed invocations including a failed bound check,
the density probe and repeats used 5.17 CPU seconds,
5.78 summed wall seconds and 199,999,488 bytes peak
resident memory. The independent projection check used
in-memory scalar work. No GPU, Colab, production labels
or predictive holdouts.

## Decision

The large unpriced step is still the signed sum across
the remaining classes. A single mesh value in (3) can
span more than \(2^{27682737}\) positions. A fixed list
of up to \(2^{67}\) groups is predictable given one
density, but all classes together may encode a different
integer parity. The positive profile rules out a raw
adaptive short-list reconstruction. The exact amplified
version needs the sharp interpolation at the new spacing.

Use the [wide probability and proof budget](prime_norm_window_wide.md)
with zero prior exclusions and over \(2^{166099973}\)
prime starts per slot and spacing under Dirichlet GRH.
For the signed cosine cancellation in (5) charge less
than \(2^{-64}\) probability loss against the conditional
.5137469193955497 floor. The alternative averaging
profile loses less than .006, leaving above .50774.
These are separate versions, both conditional on
acquisition within 16,226,733 seconds. The budget
includes 124,574,976 bytes of input, 120 input seconds,
three setup hours, .001 seconds per slot, 75 reserve days
and 652,514,127 plus 664,385,680 T4 square equivalents at
.0066899224 seconds each for the two proof ladders.
At 320 decimal GB/s fewer than \(2^{67}\) bit visits fit.
No full reader was timed at physical size. The
[direct independent model](prime_norm_window_reciprocal.md)
continues to project about 138,222 years for 50% on one
T4 with one concurrent M4 thread. No qualifying discovery.

The next calculation should sum **all nearby frequencies**
of a reduced rational angle before pricing the residual.
Poisson summation of \(\Phi_U(h-aR/r)\) over the integers
samples just the selected positions. Test whether summing
the resulting local terms over a broad denominator range
leaves a small signed remainder at the actual center.
Charge the calibration, shared shifts and any fine-scale
variance amplified in recovering an integer. A per-mode
error multiplied by all \(3^s\) frequencies is inadequate.
