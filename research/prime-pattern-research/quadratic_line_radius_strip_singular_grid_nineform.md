# A projective bound for the mod-nine transient

## Protocol · 2026-12-19

Use the signed paths in the [tree](quadratic_line_radius_strip_singular_grid_tree.md).
With \(R=2^{s-3}\), put the dyadic label in the coordinate
\(L=\log_9(w^2)\bmod R\). Weight every path by \(\xi^{(w^2-1)/3}\)
over \(\mathbb F_4\) for \(\xi^2+\xi+1=0\). Retain both odd-sign
parities \(J\). The prediction is a rank-one ordinary part with
remaining order at least \(2m\) after \(m\) pairs, or \(2m-2\)
when tracking the sign. In particular for \(R\ge4\) moving \(R\)
steps in \(k\) multiplies the entire Fourier row by
\(\xi^{-R/2}\) once \(k\ge R+2\) unsigned or \(k\ge R+4\) signed.

* Check the projective contraction and the linear functional
  giving the scale factor, the two terminal identities, and the
  Fourier split at \(L\bmod2\). Compare all paths through \(k=10\)
  and fresh \(11,\ldots,14\) with direct signed integer triples.
  Compare full row parities against a direct residue recurrence
  retaining separate counts for the three ternary classes.
* Verify the memory-free order-one cancellation on every basis
  vector of the zero-sum space in the ternary coordinate. Include
  the omitted constant coordinate as an adverse control. Check
  the period prediction through \(k=2R+12\) at \(R=4,8,16\)
  and fresh \(32,64\), by comparing with the rows at \(k+R\).
  Record earlier failures without assuming a sharp transient.
  Reject on one discrepancy on the stated domain.
* The comparison uses the entire identical candidate pool, without
  an extra factor screen or statistical model. This tests parity
  identities. It cannot measure prime enrichment. Use only a single
  local low-priority thread and small residues.

## Coordinates at the ternary place

In a pair of internal signs \(\epsilon,\eta\), write the input as
\((a,b,c)=(A,3B,C)\), and set
\[
 r=C/A,\qquad v=B/A,\qquad a_0=(A^2-1)/3\pmod3.
\]
Initially \((r,v,a_0)=(-1,-1,1)\). The next coordinates in
\(\mathbb F_3\) are
\[
 r'=1-\epsilon r,\quad v'=r'+\epsilon\eta v,\quad a_0'=a_0+r'.
\]
Indeed \(A'=2\epsilon A+6C\bmod9\),
\(C'=C-\epsilon A\bmod3\), and \(B'=C'-\eta B\bmod3\).
Write \(\phi=(w^2-1)/3\bmod3\).
For one remaining sign \(\delta\), \(w=3B+\delta A\) and
\(\phi=a_0-\delta v\). With two remaining signs
\(w=3C+\epsilon A+6\eta B\), hence
\(\phi=a_0+v'-1\). In the latter case the pair contributes
**no** extra \(r'\) phase. Both terminals have zero sum over
\(v\) in their Fourier coordinate, since
\(\sum_{v\in\mathbb F_3}\xi^{\pm v}=0\). Every internal
branch preserves this subspace.

For a first-bit check, put \(\ell=\lfloor k/2\rfloor\),
\(t=(w^2-1)/8\bmod2\). At fixed \(J,t\) the Fourier sums are
\[
 \begin{array}{ll}
 k=2\ell\ge2:& \xi^{J-\ell+(-1)^t},\\
 k=2\ell+1\ge3:&J\,\xi^{1-\ell-(-1)^t}.
 \end{array}
\]
To see this take \(\tau_i=\prod_{j=i+1}^{\ell}\epsilon_j\eta_j\)
and multiply each by the terminal \(\delta\) at odd \(k\).
Then \(\tau_0=(-1)^{t+1}\) by the [tree identity](quadratic_line_radius_strip_singular_grid_tree.md).
Given the odd signs, \(\tau_1,\ldots,\tau_{\ell-1}\) are
independent. Expanding \(v_\ell\) from \(v_0=r_0=-1\),
each such sign contributes
\(\sum_{\tau_i=\pm1}\xi^{\pm r_i\tau_i}=[r_i\ne0]\).
This forces \(\epsilon_1=\cdots=\epsilon_{\ell-1}=1\).
At even \(k\) the remaining \(\epsilon_\ell=(-1)^J\).
At odd \(k\) sum the two choices of \(\epsilon_\ell\) with
\(\delta=\epsilon_\ell(-1)^J\). These give the displayed sums.

## Dyadic scale with one bit of contraction per step

In this section write \(U=a/2,\ X=U/c,\ S=b/c\) over the
2-adics. The tree starts at \(X=1,S=3\). The next state is
\[
 D=1-2\delta X,\qquad (X',S')=(S/D,4/D-1).
\]
This preserves \(X=1\bmod4,\ S=3\bmod8\). Agreement through
\(j\) bits of the coordinates \(((X-1)/4,(S-3)/8)\) implies
agreement through \(j+1\) bits after the step, by subtraction
of the two fractions. The modulus for odd \(w\) is \(4R\)
and that for \(w^2\) is \(8R\). Since
\(v_2(9^{2^i}-1)=i+3\), the exponent \(\log_9\) on
\(1+8\mathbb Z_2\) is a compatible coordinate modulo every \(R\).

Let \(\rho\) be the odd root of \(x^2-3x+4=0\) in
\(\mathbb Z_2\), unique by the odd derivative. Put
\[
 \beta=(\rho-1)/3,\qquad \alpha=\rho\beta,\qquad H=c+\alpha U+\beta b.
\]
Here \(\rho=7\bmod8\) and both coefficients have valuation one.
For \(u=[\delta=-1]\), substitution gives
\[
 H'=\rho(H-2u\alpha U),\qquad
 \log_9(H'^2/H^2)=\lambda+u\,d(X,S),
\]
where \(\lambda=\log_9(\rho^2)\) is even and
\[
 d(X,S)=\log_9\left[\left(1-\frac{2\alpha X}{1+\alpha X+\beta S}\right)^2\right]
\]
is odd.
Agreement through \(j\) bits gives agreement of \(d\) modulo
\(2^{j+2}\). The unsquared arguments agree modulo \(2^{j+4}\),
the square gains a bit and the logarithm costs three. This choice
puts all dependence of the phase on the input state at degree
at least four in \(z\) for \(Y=1+z\).

## The paired operator

Work over \(\mathbb F_4[[z]]\) and include the dual variable
\(t_0^2=0\) for the sign, with multiplier
\((1+t_0)^{[\epsilon=-1]}\) per pair and the analogous multiplier
for a remaining odd sign. The coefficient of \(t_0\) counts
\(J=1\), and evaluation at zero counts the unsigned sum.
The pair operator \(M\) sums the four future values, multiplying
by these sign weights, the two successive scale weights
\(Y^{\lambda+u d}\), and \(\xi^{r'+1}\).
The extra \(\xi\) per pair is a fixed normalization.

Give functions of the first \(j\) projective bits a basis by
successively extending the constant basis. At each level pick
one child of each previous class as the representative and use
indicators of the other children for the new differences. Scale
the new basis vectors by \(z^{w_j}\) where \(w_0=0\) and
\(w_j=j+1\) for \(j\ge1\). Use the completed module in this
basis, with the zero-sum restriction in \(v\) on all coefficients.

* A pair pulls level \(j\) back to at most \(\max(j-2,0)\),
  gaining at least two powers of \(z\) whenever \(j\ge1\).
* The level-\(i\) difference of a scale weight starts at
  \(z^{2^{i+1}}\) for \(i\ge1\), by Frobenius and the congruence
  for \(d\) with \(j=i-1\). This leaves at least two powers
  after paying \(w_i\). Products of functions use at most the
  higher of their two levels.
* The one-sign terminal has dyadic exponent
  \(\log_9(((S+2\delta X)/(1+\alpha X+\beta S))^2)\).
  Its level-\(i\) difference starts at \(z^{2^i}\), enough to
  pay \(w_i\). The two-sign terminal uses the numerator
  \(3+2\epsilon X+2\eta S\). In its quotient the first changes
  from \(2\epsilon X\) and \(\alpha X\) cancel modulo one
  additional bit since \(2\epsilon=\alpha\bmod4\). Thus its
  level-\(i\) difference starts at \(z^{2^{i+1}}\).

Modulo \(z^2\) at \(t_0=0\), only the memory-free block
\(P+zD_1\) survives. For a function \(f(r,v)\) of zero sum in
\(v\) set \(E=[r\ne0],\ p=[v\ne0]\), and
\(\mathcal L(f)=\xi f(0,0)+f(-1,-1)\). Direct summation gives
\[
 Pf=Ep\,\mathcal L(f),\qquad
 D_1 f=E\{\xi f(0,-v)+f(-1,-1-v)\}.
\]
In particular \(P^2=P,\ PD_1P=0\), and
\((1-P)D_1(1-P)=0\). For the last identity the expression in
braces at \(v=0\) is precisely \(\mathcal L(f)\). If it vanishes,
the zero-sum condition makes that expression a multiple of \(p\).
This proves that the unsigned operator is idempotent modulo \(z^2\).

Successive squaring converges to a commuting projector \(\Pi\).
Indeed \(M^2+M\) has entries in \((z^2,t_0)\), and the
successive differences are its \(2^j\)-th powers. The limit
reduces to \(P\) modulo \((z,t_0)\). Its image is a free line,
since lifting a generator of the reduced line determines all
coefficients successively in the complete module. On that line
\(M\) acts by a scalar \(1+O(z^2)+t_0\,g(z)\). For the other
summand \(C=M(1-\Pi)\), the unsigned part is divisible by
\(z^2\), and consequently
\[
 C^m\in z^{2m}\operatorname{End}
       +t_0 z^{2m-2}\operatorname{End}\qquad(m\ge1).
\]
All these estimates apply on the weighted basis. Evaluation at the
initial state and restoring the factor \(Y^{\log_9 H_{\rm initial}^2}\)
preserve the estimates.

### Terminal improvement

For \(k=2\ell+1\) there are \(m=\ell\) pairs before the terminal,
and for \(k=2\ell\) there are \(m=\ell-1\). In the latter case
the unsigned terminal \(F\) has constant \(Ep\). Its linear term
is \(E\xi^{-v}\) plus a multiple of \(Ep\), since the two
terminal bits both change the low exponent bit. The difference
\(E\xi^{-v}-D_1(Ep)=\xi Ep\). Thus \((1-\Pi)F\) is divisible by
\(z^2\) unsigned, including its projective dependence. It follows
that the unsigned transient vanishes modulo \(z^R\) at all
\(k\ge R\), and the signed one at least at all \(k\ge R+3\).
For \(R\ge4\) the \(R/2\)-th power of the ordinary scalar is
one modulo \(z^R\) even with the sign. This proves the stated
period bound after removal of the fixed normalization.

## Boundary protocol after the first replay

The first run found last unsigned period failures at
\(3,6,15,30,63\), respectively, and signed ones exactly at
\(R\). Before running a second experiment, predict for every
\(R=2^h,\ h\ge2\) that these last failures are \(R-1\) at
even \(h\), \(R-2\) at odd \(h\), and \(R\) signed.
Compute the leading two powers of the transient using a finite
weighted transfer and certify a repeated state. Require
agreement with the independent row recurrence on every tested
boundary, including the previously unused depths \(R=128,256\)
if the finite orbit is inconclusive. Reject a universal claim
without closure of the orbit.

### Finite certificate for the sharp boundary

The prediction holds. The last failure for the full signed
Fourier row is exactly \(k=R\), so the normalized row is
periodic from **\(k=R+1\)**. For the unsigned row the last
failure is \(R-1-(h\bmod2)\). This statement concerns the
specified shift by \(R\), without claiming it is the least period.

Work through two powers at the front of each transient.
Modulo the ideal \((z^4,t_0z^2)\), \(\Pi=M^2\) since
\((M^2+M)^2=0\) there. Write
\[
 C=M+M^3=z^2G+t_0B,\qquad G,B\bmod z^2.
\]
Higher projective levels can be dropped in this calculation.
From levels zero or one into level \(j\ge2\) the cost in \(M\)
is at least \(2^{j+1}-w_j\ge5\). The even terminal has the
same bound, and its projection and division by \(z^2\) below
leave at least three powers. The odd terminal has cost at
least \(2^j-w_j\), which is at least four for \(j\ge3\).
Its level-two coefficient costs one. Every column of \(M\)
from level two costs at least three since the untwisted pair
pulls it back to constants. Thus \(G\) gains another power
from that column and \(B\) vanishes there modulo \(z^2\).

At levels zero and one take \(X\bmod8,\ S\bmod16\). Only
the root \((1,3)\) and \((1,11),(5,11)\) reached by a pair
are needed. The [replay](quadratic_line_radius_strip_singular_grid_nineform.py)
stores the root value and two differences divided by \(z^2\).
For each representative and \(r,v\), sum the four branches,
using \(H\) before and after the pair modulo 32. Here
\((\rho,\alpha,\beta)=(7,14,2)\bmod32\), so this determines
exponents modulo eight and therefore every raw coefficient
through \(z^5\), enough for division by \(z^2\).

For odd \(k=2m+1\) start \((V_0,W_0)=(F|_{t_0=0},0)\)
with the one-sign terminal. For even \(k=2m+2\) take the
two-sign terminal and put
\[
 V_0=\frac{[(1+M^2)F]_{t_0=0}}{z^2},\qquad
 W_0=[t_0](1+M^2)F.
\]
All vectors here are reduced modulo \(z^2\). Iterate
\((V,W)\mapsto(GV,GW+BV)\). At odd \(k\), \(m\ge1\),
these give the first two possible coefficients of the
unsigned and sign parts of the transient at orders \(2m\)
and \(2m-2\). At even \(k\) the orders are \(2m+2\) and
\(2m\) because of the initial projection. The \(t_0\) part
of the odd terminal itself starts two powers too late to
enter this calculation.

Encode \(a+bz\) by \(a+4b\), using integers \(0,1,2,3\)
for \(0,1,\xi,\xi^2\). At the root \(r=v=-1\) the successive
pairs are

| Terminal | Initial segment | Repeating segment |
| --- | --- | --- |
| Odd | \((13,0)\) | \((8,0),(8,0),(0,0)\) |
| Even | Empty | \((7,0),(0,12),(7,12),(11,12),(0,12),(11,0)\) |

The repeated states are equal as **whole vectors**. Restoring
the root scale and phases multiplies these values by units.
Since the ordinary part agrees under the shift and the shifted
transient is already zero, these values decide equality:

* At \(k=R+1\) the odd signed coefficient is zero. At \(k=R\)
  the even index \(m=R/2-1\) is 1 or 3 modulo six, with signed
  coefficient 12. At \(k\ge R+2\) the earlier divisibility bound
  suffices, using the terminal improvement at even \(k\).
* At \(k=R-1\), \(m=R/2-1\) is 1 modulo three for even \(h\)
  and 0 for odd \(h\). The unsigned odd coefficient is respectively
  8 or 0. At \(k=R-2\), \(m=R/2-2\) is 0 or 2 modulo six and
  the unsigned even coefficient is 7.

For \(k\ge R+1\) the [two unweighted sign rows](quadratic_line_radius_strip_singular_grid_fiber.md)
are zero. Thus the Fourier coordinate determines all three
ternary parities in each signed dyadic cell. A shift by \(R\)
changes \(\lfloor k/2\rfloor\) by \(R/2\) and preserves the
translation from \(J\) to the physical sign. The normalized
coordinate is \(\phi+\lfloor k/2\rfloor\bmod3\). The theorem
applies at \(R=2^{28}\) to all six full rows of the \(59q,61q\)
pairs. Computing a chosen high-precision cell still requires the
ordinary amplitude and the appropriate power of its scalar.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_nineform.py
~~~

The local M4 runs checked 32,766 paths, 40,960 directed
bit-flip contractions at \(R=64\), six zero-sum basis
vectors, two failures on the three omitted constant directions,
616 period comparisons and 20 complete boundary differences
in the final run. The latter include the normalization and the
root scale. Timings were .35, .35, .37 and .37 CPU seconds,
.37, .37, .38 and .39 wall seconds, peak 28,164,096 bytes.
The exact finite
orbits settle the boundary over every dyadic depth in the claim.
The independently programmed direct rows stop at \(R=64\).
No target powers, training, inference, GPU or cloud expenditure.
This gives no measured probability gain over the
[direct comparison](quadratic_line_deep.md) of 252,934–253,125
T4-years at half odds. The [pair proof and replay](quadratic_line_radius_strip_singular_grid_tree.md)
still cost a projected 171.47–227.65 T4-days if a suitable prime
can be located. Computing the ordinary component at full depth,
locating an individual position and excluding square cofactors
remain open.
