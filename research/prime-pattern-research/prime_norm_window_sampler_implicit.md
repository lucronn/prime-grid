# Implicit signed sums for the prime sampler

## Protocol · 2026-12-20

Continue the [disjoint block sampler](prime_norm_window_sampler_bulk.md).
Test whether one signed reply can be computed without an explicit
coefficient table. Use the same straight lines, one-year proof
budgets, wheel through \(2^{20}\), and levels \(2^{109499900}\)
and \(2^{57000000}\). Zero prior exclusions.

1. Use parity-first subdivision with quadratic chirps in
   the integer position. Prove or disprove both tilted moments
   and compare small complete ensembles. Check clipping,
   aliasing on lower precision grids, changing the order
   of splits and taking one geometric phase. Seek integer
   two-component masks with the same guarantees. Check
   every phase update along a clipped progression.
2. Replace the Liouville weights with harmonic Möbius
   weights. Round the magnitude first. Remove the signs
   by formal Dirichlet inversion and bound the necessary
   convolution depth modulo the returned power of two.
   Compare exact interval sums, masked positions, all
   residue bits, multiple powers, empty and repeated sites,
   root and child reports with direct implementations.
   Price both arithmetic circuits and the data they carry.
3. Attempt to compress the resulting sequence in the start
   index. Check a rational generating function, dyadic
   sections and an exact rank obstruction on the finite
   population. Independently measure the loss from allowing
   only a short list of harmonic periods in mean square.
   Distinguish sufficient query accuracy from restrictions
   on specific representations. Use inexpensive offline
   M4 controls, no physical candidate, GPU, cloud or
   predictive holdout.

## Findings

Two quadratic phase parameters suffice for the ideal
complex-valued sampling tree when the first split is by
parity. With a small random offset on each address bit,
each phase can also be represented by an exact quarter
turn. Reusing the phase along the path and subtracting the
left child gives the right one. The full schedules need
37 to 39 bits per component.

The arithmetic weights admit a short formal inverse. Five
squarings and five more multiplications of Dirichlet series
suffice outside a set of draws of probability below \(2^{-35}\).
A longer power is exact on every draw. The size of the series
matters. An exact linear representation of all starts read
bit by bit needs width at least \(2^{200}\) at the long
level and \(2^{105000000}\) at the short one. Even approximate
separation of the two halves of the start fails in a broad
mean-square model below. This retires those table and linear
recurrence implementations. Calculating an individual
clipped reply within budget remains open.

## Positions and phases

Use \(H=332192840,\ D=3^{69863450},\ w=2^{20}\),
\(m=8D\prod_{5\le p\le w}p\) over primes and
\[
 K=2^{219000000},\quad z=2^\ell,\quad
 \ell=109499900\ \text{or}\ 57000000,\qquad
 n_i=o+m(x+iy).
\]
The origin \(o\) is the first number at least
\(8\cdot3^{209590327}\) that is five modulo eight, two
modulo seven and one modulo \(m/56\). The start \(x\)
and slope \(y\) are independent uniform integers in
\([0,K)\). There are at most \(2^{26}\) positions per draw.

On a block of \(2^P\) positions write \(i\) for the local
index, \(a_i\) for the real normalized scores, and \(s_i\)
for the phase. Split by the lowest remaining bit. A node
therefore selects an arithmetic progression of step \(2^d\)
at depth \(d\). Let \(B_v=|\sum_{i\in v}s_i a_i|^2\).
Choose the block in proportion to its root mass and each
subsequent child in proportion to its own mass, using
fresh random choices. A zero total fails. Write \(h_v\)
for the path probability of a fixed leaf within node \(v\).
We need the [tilted moments](prime_norm_window_sampler_bulk.md)
for every fixed score array, including signed terms and ties.

### Continuous values on a finite phase grid

Put \(e(t)=\exp(2\pi\mathrm i t)\). Choose independent
uniform \(u,v\) in the grid of multiples of \(2^{-2P}\)
modulo one. Take \(s_i=e(ui+vi^2)\). For a chosen parity
\(b\), the child in its local coordinate has parameters
\[
       r=2u+4bv,\qquad t=4v .
\]
The other child has \(r+(1-2b)t,t\). At depth \(d\) the
linear and quadratic parameters are independently uniform
on grids with \(2P-d\) and \(2P-2d\) bits. Indeed doubling
and quadrupling give uniform grids and the displacement of
the linear parameter is on the finer grid. The child
energies can still be dependent.

Write \(X,Y\) for target and sibling child masses and \(h\)
for the path probability within the target child. The shift
\(v\mapsto v+1/4\) rotates the odd child by \(\mathrm i\)
and fixes the even child. Averaging its four lifts gives
\[
 \begin{split}
   \mathbb E_{\rm lifts} B_{\rm parent} h_{\rm parent}&=Xh,\\
   \mathbb E_{\rm lifts} B_{\rm parent}^2 h_{\rm parent}
      &=Xh\left(X+Y+2XY/(X+Y)\right).
 \end{split}
\]
When \(X+Y=0\) both quantities vanish. The first line
telescopes to \(a_i^2\). The remaining identity needed
for the second is
\[
      \mathbb E[XhY]=a_i^2\sum_{k\ {\rm in\ sibling}}a_k^2 .
      \tag{1}
\]
A direct independence argument here would be incorrect.

### Quarter turns and the sibling identity

Let \(\Phi(t)=\mathrm i^{\lfloor4\{t\}\rfloor}\) and take
\[
 s_i=\Phi\left(\gamma+ui+vi^2+\sum_j w_j i_j\right)
\]
where \(i_j\) is bit \(j\). Use a uniform independent
\(\gamma\) on the same grid as \(u,v\). One option is
independent offsets on the whole grid. A shorter law uses
independent
\[
 w_j=k_j/2^{q+1},\qquad
 q=P-j,\qquad 0\le k_j<2^{q-1}
\]
uniformly. The quarter-turn equivariance of \(\Phi\)
preserves the lift identities. At a chosen child the new
constant is \(\gamma'=\gamma+b(u+v+w_j)\), still uniform
independently of the new parameters, the split offset
and the remaining offsets. For the ideal chirp the same
proof uses \(\Phi=e\) and all offsets zero, since the
constant phase then cancels.

To prove (1), work at a node of \(2^q\) sites. Fix the
remaining offsets below this split. A Fourier mode of
\(\Phi\) on the finite grid has index \(L=1\bmod4\)
by quarter-turn equivariance. In the sibling's squared
sum, take a pair of distinct local indices \(j,k\).
Their coordinates relative to the chosen child are
\(J=j+(1-2b)/2,\ K'=k+(1-2b)/2\). The two phase arguments
have the same extra offset \((1-2b)w\) from the split,
besides the lower digital terms. For modes \(L,L'\) in
the product with the conjugate put
\[
 C=L-L',\qquad A=LJ-L'K',\qquad B=LJ^2-L'(K')^2 .
\]
Averaging \(w\) forces \(2^{q+1}\mid C\), since \(4\mid C\)
already. Full offsets also suffice. In the ideal case
\(L=L'=1\). Thus \(A,B\) are integers and after averaging
the lifts the remaining character is
\(e(C\gamma'+Ar+Bt)\) times a fixed lower-bit phase.

For \(j-k\) odd, \(A\) is odd and \(B\) even. For
\(a=\nu_2(j-k)\ge1\), \(a\le q-2\) and both \(A,B\)
have valuation \(a\). To see this, the main parts are
\(L(j-k)\) and \(L(j-k)(j+k+1-2b)\). The corrections from
\(C\) have valuations at least \(q\) and \(q-1\) respectively.

Test this character against the target function \(Xh\).
The conditional path \(h\) is invariant under \(r+1/2\)
and \(t+1/4\). These shifts only rotate a parity child.
In the expansion of \(X\) the only possible frequency
classes modulo \(2,4\) are even with quadratic residue
zero, and odd with quadratic residue one or three. This
kills the odd/even pair immediately. For \(A\) even and
\(4\mid B\), averaging the shifts replaces \(Xh\) by its
selected child's tilted function. With the next chosen
bit \(b'\), the new frequency indices are
\[
 C'=C,\qquad A'=(A-b'C)/2,\qquad
 B'=(B-2b'A+b'C)/4 .
\]
An extra constant from the next fixed offset is immaterial.
After \(j'\) such reductions the valuations are \(a-j'\)
and \(a-2j'\), since \(2b'A\) and \(b'C\) have higher
valuation than \(B\) before each reduction. At
\(j'=\lfloor a/2\rfloor\) the linear index is even and
the quadratic index is odd or twice an odd number.
This is impossible by the shift test. There are enough
remaining bits in both phase grids for every shift. Only
the diagonal sibling pairs survive, proving (1). For a
singleton sibling there were no off-diagonal terms.

This gives the exact first moment and the same concave
second-moment bound as for the binary quadratic masks.
In particular the conditional update for a sibling with
energy bound \(d\) is \(c\mapsto c+d+2cd/(c+d)\).

### Checks that failed with simpler masks

* With one geometric frequency, exact first moments for
  all arrays would imply
  \(\mathbb E\cos(k\theta)=0,\ 1\le k<n\) by using pairs
  of spikes and summing the leaf identities. For four
  consecutive ones padded with zeros to \(n\ge8\),
  \(\mathbb E B^2=4^2+2(1^2+2^2+3^2)=44\), larger
  than the allowed \(3\cdot4^2-2\cdot4=40\).
* Even the ideal chirp fails with too few bits. At
  \(P=3\), grids of three and six bits alias the pairs
  at \((1,5)\) and \((3,7)\) in the odd parent.
  With six and four bits the even parent has an analogous
  alias. In each case the mixed mean is three instead of
  two. A high-bit-first split also failed the first moment.
* Without the extra offsets, the rounded chirp on four
  ones at seven-bit precision gives \(8497/4096\) instead
  of two in (1). The offsets remove correlations between
  distinct Fourier harmonics of the quadrant function.

### Traversal

On a clipped progression \(i=i_0+hk\) update the
quadratic argument by its first difference
\(h(u+v(2i+h))\), which increases by \(2vh^2\).
For the rounded version also add or subtract the offset
at every bit changed in the index. This requires one
phase seed and a small number of registers. To intersect
a progression with a node, solve the two residue conditions
after checking compatibility modulo the gcd. Begin with
the first solution at or above the lower endpoint and
stop below the upper endpoint. Both children use the
same parent seed, so signed subtraction is exact.
The recurrence avoids storing each phase but still visits
the contributing positions.

## The harmonic response without an input list of signs

Let \(H_t=\sum_{j\le t}1/j\) for \(t\ge1\), and
\(V=\varphi(m)/m\in(.04,.041)\). Take the score
\[
       a(n)=\sum_{d\mid n,\ d\le z}\mu(d)H_{z/d}/H_z .
\]
As before it is one on a prime. To obtain integer weights
put \(R=2^{24}\), stochastically round the positive magnitudes
\(R H_{z/d}/H_z\) by the [same two affine seeds](prime_norm_window_sampler_bulk.md),
then multiply by \(\mu(d)\). Keep \(d=1\) exact. Write
\(u_d\) for these signed integers and \(a_i\) for the
sum of \(u_d/R\) over the allowed divisors of \(n_i\).

### Conditional norm

Condition on a prime at \(i\) by freezing \(x+iy\).
At slot \(j\ne i\), only divisors prime to \(M=m|i-j|\)
occur. Put \(V'=\varphi(M)/M\). For a reduced frequency
with denominator \(b\le z,\ (b,M)=1\), the ideal coefficient
before substitution of the progression is
\[
 t_b=\frac{\mu(b)}{bH_z}C_{Mb}(z/b),\qquad
 C_L(U)=\sum_{\substack{t\le U\\ p\mid t\Rightarrow p\mid L}}1/t .
\]
Indeed write \(d=br\) in the divisor expansion. The sum
over \(r\mid t\) coprime to \(Mb\) is one exactly for
\(t\) supported on \(Mb\). As \(C_{Mb}\le b/(V'\varphi(b))\)
and
\[
 \sum_{\substack{b\le z\\ (b,M)=1}}
       \frac{\mu(b)^2}b C_{Mb}(z/b)=H_z ,
\]
we have \(\sum_b\varphi(b)|t_b|^2\le1/(V'H_z)\).
For the identity each integer up to \(z\) occurs once
with \(b\) the product of its distinct primes outside \(M\).
This removes the previous reciprocal-square factor.
Use the earlier looser norm bound for the calendar.
The bias and variance charges for rounding still hold
since the sign is deterministic and \(|\mu|\le1\).

### Dirichlet powers

Work on positive integer indices at most \(z\), coprime
to \(m\), with ordinary Dirichlet convolution truncated
by index. This is a ring because any omitted product
stays above the cutoff. Use coefficients modulo \(2^s\)
for \(s\le39\). Let \(\delta\) be the unit, \(B(d)=1\)
and \(A=B-\delta\). The required signs are \(B^{-1}\).

There is an exact unsigned formula
\[
               B^{-1}=B^{* (2^{61}-1)} .
\]
The coefficient of \(B^{*k}\) at \(p^e\) is
\(\binom{k+e-1}e\) by distributing the exponent among
\(k\) positions. Every exponent is below \(2^{23}\)
since primes exceed \(2^{20}\). For \(k=2^{61}\)
and \(e>0\) write this binomial as
\((k/e)\prod_{j=1}^{e-1}(1+k/j)\). Every product factor
is a two-adic unit. Thus the valuation is
\(61-\nu_2(e)\ge39\). Multiplicativity yields
\(B^{*2^{61}}=\delta\) on the whole domain. This gives
a circuit by repeated squaring with no exceptional labels.

For a shorter construction use
\[
 (\delta-A)*\prod_{j=1}^5(\delta+A^{*2^j})
      =\sum_{r=0}^{63}(-A)^{*r}.                           \tag{2}
\]
All products in (2) are Dirichlet products. There are
five squarings and five further multiplications.
Consider an index \(d\) with excess
\(\Omega(d)-\omega(d)\le2\), the number of repeated
prime occurrences. In \(A^{*r}(d)\), permute the \(r\)
ordered factors, each greater than one. An orbit with
multiplicities \(m_t\) of the distinct factors has size
\(r!/\prod_t m_t!\). The valuation of its denominator
is at most \(\sum_t(m_t-1)\le2\), since each extra
copy supplies at least one repeated prime. For \(r\ge44\),
\(\nu_2(r!)\ge41\). Thus every such coefficient vanishes
modulo \(2^{39}\). The finite geometric inverse agrees
with (2) on the stated indices. One can even stop the
sum at 43 there.

If a contributing \(d\) fails this condition, some witness
\(p^4,p^3q^2\) or \(p^2q^2r^2\) with distinct indicated
primes above \(w\) divides the label and is at most \(z\).
For \(h>1\),
\[
 \sum_{p>w}p^{-h}\le
     \frac{48/210}{(h-1)(w-210)^{h-1}},
\]
by summing over units modulo 210 and integrating over the
preceding interval of length 210 for each term. At fixed
slope the start probability of divisibility by \(d\)
is at most \(1/d+1/K\). There are at most \(z\)
distinct integer witnesses. With \(c=48/210\), a union
bound over all slots of all draws costs at most
\[
 2^{28}\left[\frac{c/3+c^2/2+c^3/6}{(w-210)^3}
                 +z/K\right]<2^{-35}.
\]
The formula counts formal multiplication stages. One
operation on the full coefficient vector is still expensive.

### Exact scalar recurrence for a signed block

Fix the slope and the mask before the uniform start.
This includes all fixed low-bit nodes in a root, whether
the search visits them or not. Write \(\mathcal I\) for
the actual set of selected absolute indices, including
the block offset, \(s_i\) for the Gaussian integer phases.
For each component of
\(F(x)=\sum_{i\in\mathcal I}s_i\sum_{d\mid n_i,d\le z}u_d\),
the generating function in the start is
\[
 \sum_{x\ge0}F(x)X^x=\sum_{d}\frac{u_d}{1-X^d}
          \sum_{i\in\mathcal I}s_i X^{[-o\bar m-iy]_d}
            =P(X)/Q(X).                                    \tag{3}
\]
Here \([t]_d\) is the least nonnegative residue and
\(\bar m\) is the inverse modulo \(d\). Use exponent
zero at \(d=1\). The sum uses nonzero \(u_d\) coprime
in index to \(m\). Set \(Q=\prod_d(1-X^d)\).
All periods are odd, so \(Q(X)Q(-X)=Q(X^2)\).
For each low bit \(b\) of \(x\) replace \(P\) by
the polynomial of coefficients at \(2j+b\) of \(P(X)Q(-X)\)
and shift \(x\) right. Only the numerator changes.
Return its constant coefficient when \(x=0\), since
\(Q(0)=1\). This computes both components and every
specified carry bit in the reply ring. The depth is
linear in the bit length of the start.

## Why storing the recurrence is too expensive

### Exact factorization width in the residue ring

Fix \(0<y<K\) and a node with a power-of-two number
of positions and power-of-two stride. Take the sum of
real and imaginary components of (3), reducing every
phase to \(+1\) or \(-1\). The result also applies
directly to real binary phases. For any fixed rounding
seed, more than \(z/2^{35}\) primes satisfy
\[
             z/2^{20}<p\le z/128,\qquad p\nmid y .
\]
Use the central binomial lower count
\(\pi(t)\ge.69t/\log t\) at the upper endpoint
and the dyadic upper count \(\pi(t)\le5t/\log t\)
at the lower one. For the latter telescope
\(\vartheta(2^j)-\vartheta(2^{j-1})\le2^j\log2\)
then split primes at \(\sqrt t\). At most four primes
in the interval divide the nonzero slope. For each such
remaining \(p\), \(1\le|u_p|\le8\) by
\(RH_{128}/(1+\log z)>1\) and \(R(1+20\log2)/\log z<8\).
No other allowed divisor index can be a multiple of
\(p\), since the wheel excludes every prime through \(w\).

Work in an unramified finite extension of
\(\mathbb Z/2^s\) containing all odd roots of unity of
the relevant orders. One can take the extension degree
to be a common multiple of the orders of two modulo the
odd periods. Distinct roots in the resulting odd-order
group have distinct reductions modulo two, so their
differences are units. Fourier-expand the periodic
terms of (3) in this ring. There are at most
\(\sum_{d\le z}\varphi(d)\le z^2\) different frequencies.
At each primitive \(p\)-th root the scalar coefficient
is \(u_p/p\) times a unit. Indeed modulo two the signs
of the mask all become one. This leaves a geometric
sum at a nontrivial \(p\)-th root, with ratio exponent
given by the slope times the node stride. Neither it
nor the length is divisible by \(p\). The geometric
sum is nonzero in the residue field.

Thus at least \(z^2/2^{56}\) distinct frequencies have
nonzero coefficients, including those divisible by two.
For \(M_0\) active frequencies form the \(M_0\)-square
Hankel matrix \(F(a+b)\) of this scalar projection.
It fits inside the actual finite population since
\(2M_0-1\le K\). Factoring out the two invertible
Vandermonde matrices leaves a diagonal with \(M_0\)
nonzero entries. Such a matrix cannot factor through
fewer than \(M_0\) registers over this ring. The image
modulo twice the image has residue-field dimension
\(M_0\), even for even entries. Every submodule of a
free module of width \(r\) over the chain ring has at
most \(r\) generators by diagonal reduction, and the
same holds for its image. Any factorization over the
original ring would also work over the extension.

For \(J=K/z^2\), split the start as \(a+Jb,\ 0\le a<J\).
The high side contains \(z^2\) rows and the \(J\)-th
powers of the odd roots are still distinct modulo two.
Invert that Vandermonde, select any \(\min(J,M_0)\)
active frequencies and use the corresponding square
low-side Vandermonde. This gives the following lower
bounds on the inner dimension of a linear factorization.

| Level bits | Consecutive Hankel | Binary cut |
|---:|---:|---:|
| 57,000,000 | \(2^{113999944}\) | \(2^{105000000}\) |
| 109,499,900 | \(2^{218999744}\) | \(2^{200}\) |

The binary cut has exactly full width \(J\) in both
rows. The lower bound reaches \(J\), and the identity
on the low side supplies the matching upper bound.
The Hankel column gives lower bounds. Both arguments
use one scalar projection and require answers for all
starts. They cover linear recurrences and linear
bit-by-bit state updates.
A nonlinear circuit or an algorithm permitted to give
up on exceptional inputs poses another question.

## Approximation before reducing modulo a power of two

The following estimates concern the full signed response
in units of the prime score, including all energies. Use
any fixed nonzero slope, a full \(n=2^P\) block with
unit phases fixed before the start and rounding seeds,
and the uniform distribution of \(x\). The results also
apply to the earlier Liouville score. The unwrapped
complex response is a different accuracy target from
a modular representation with arbitrary answers above
an energy cap.

### Energy outside a short list of periods

Call a denominator \(b\) good if it is squarefree,
coprime to \(M_*=y\prod_{p\le2^{29}}p\), and
\(2^{100}<b\le z/2^{262144}\). In the two versions of
the ideal score the coefficient at a primitive numerator
has magnitude at least \(.998/(V H_z b)\). Indeed
under the probability law \(V/h\) on positive integers
supported on the wheel, the mean of \(\log h\) is
\(\sum_{p\mid m}(\log p)/(p-1)<207\). Thus the reciprocal
sum up to \(2^{262144}\) on this support exceeds \(.998/V\).
Both versions include these terms. The upper bound
on each coefficient is \(37/(b\log z)\).
To see this, the inverse density of the union of primes
through \(2^c\) and the prime support of extra integers
of combined bit budget \(L\) is bounded by
\[
 P(c,L)=1.782(t+1/(2t))\exp(L/(c2^c)),\qquad t=c\log2,
\]
by the [prime product estimate](quadratic_line_radius_strip_square_budget.md)
and counting the additional primes. Apply \(P(29,\ell)<37\)
to the Möbius expression. For the Liouville version the
telescoping product over integers above the wheel cutoff
gives \((1+2^{-20})/V<37\).

Also \(1/P(29,219000000)>.0274\). Restoring the part
supported on \(M_*\) in a harmonic sum yields
\[
 \sum_{\rm good}\frac{\varphi(b)}{b^2}\ge
 .0274\log(z/2^{262144})(1-2^{-28})-71.
\]
For the squarefree restriction remove the multiples of
\(p^2\) by charging \(1/p^2\) times the reciprocal sum
over coprime integers, for each \(p>2^{29}\). The loss
on replacing \(1/b\) by \(\varphi(b)/b^2\) is at most
the same again. The low cutoff costs at most \(1+100\log2\).

Sum the squared mask response over all primitive numerators
of a good denominator. The result is exactly
\[
          n\varphi(b)+\mu(b)(|\sum_i s_i|^2-n)
\]
because all nonzero gaps times the spacing are units.
The relative correction is at most \(n/2^{50}\) since
\(\varphi(b)\ge\sqrt b\) for odd \(b\). Let \(T_*\) be
the lower bound on the ideal frequency-vector norm from
these estimates. The two principal plans at \((P,\ell)\)
equal to \((20,57000000),(21,109499900)\) have
\(T_*>.65654,.67065\) respectively.

Grant arbitrary linear combinations of periodic functions
of the start with up to \(2^{67}\) periods through \(z\),
plus all periods through \(2^{100}\). Even grant all reduced
frequencies of denominator through \(z\) supported on the
union of those primes. Select the list after the slope,
phase and rounding seeds, before the start. The total
reciprocal mass of those denominators is at most
\(P(100,2^{67}\ell)<124\). Thus the selected part of
the ideal good vector has norm at most
\(\delta=\sqrt{124 n(1+n/2^{50})}\,37/\log z\).

On good modes the centered rounding noise has RMS norm
at most
\(\sigma=\sqrt{n(1+n/2^{50})(1+\log z)/4}/R\).
For each \(d\) the Fourier weight at a divisor of \(d\)
is scaled by \(1/d\). Sum the variances using pairwise
independence and \(\sum_{b\mid d}\varphi(b)=d\).
The bias norm is at most
\(\eta=2^{-114}\sqrt{n(1+n/2^{50})(1+\log z)^3}\)
by the same gcd expansion as the conditional energy proof.

Test the undeleted rounded vector against the full ideal
good vector. In expectation the centered noise cancels
before deletion. The selected inner product costs at most
\(\delta^2+\sigma\delta\) by Cauchy, even for adaptive
lists, with the bias charged on the undeleted coordinates.
The mean undeleted norm is at least
\(T_*-\eta-\delta(\delta+\sigma)/T_*\).
The length-\(K\) Gram error of all reduced frequencies
is at most \(z^2(1+2\log z)/K<2^{-170}\).
The RMS residual therefore exceeds **.65335** and
**.66627** for the two plans. This allows arbitrary
retuning inside the stated frequency span. A nonlinear
function of multiple period residues can use other modes.

### Arbitrary low-rank approximation at the middle bit cut

Now allow any complex rank at most \(2^{1999600}\),
with no Fourier restrictions. Write \(J=\sqrt K\) for
this section and arrange the response on \(x=a+Jb\)
as a square matrix divided by \(J\), so Frobenius norm
is RMS over the starts. Let \(A\) be the rounded-score
matrix and \(B\) the ideal response restricted to good
denominators in
\[
                    2^{1000000}<q\le2^{54749800}.
\]
For the mass estimate replace the upper logarithm by
\(54749800\log2\). Remove the lower band at cost at most
\[
       .041(1+1262144\log2)/.998 .
\]
Indeed multiply the reciprocal sum over indices coprime
to \(m\) through \(2^{1000000}\) by the truncated
wheel-supported reciprocal sum through \(2^{262144}\)
and use the unrestricted harmonic upper bound.

The frequencies in each of the two sides have separation
at least \(2^{-2\cdot54749800}\) since \(Jm\) is invertible
at the given odd denominators. Their normalized Gram
errors are below \(2^{-370}\). Factor \(B\) as two
normalized exponential matrices with a diagonal of
amplitudes between them. Its operator norm is at most
\(2^{-999996}\) by the maximum amplitude bound
\(37 n/(2^{1000000}\log z)\) and the Gram estimates.

Let \(b_0\) be the ideal coefficient-vector norm of this
band. Over all modes the ideal norm is below \(2^{62}\)
by the elementary divisor-count second moment
\(2n^2(1+\log z)^3\). The same bound holds for the finite
matrix \(A\) at each seed, by unit coefficient magnitudes
and the endpoint correction \(z^2/K\). The norm of
the bias in the mean matrix is below \(2^{-52}\).
Using the full-interval Gram bound gives
\[
 \mathbb E\Re\langle A,B\rangle
 \ge b_0^2-2^{-46}-2^{-52}\|B\|_F,\qquad
 \|B\|_F\le1.0000001 b_0 .
\]
For an arbitrary approximating matrix \(R_0\), allowed
to depend on the rounding seed, project onto its column
space with \(P_0\). Then
\[
 \Re\langle A,B\rangle\le
 \|A-R_0\|_F\|B\|_F+\|A\|_F\sqrt{\operatorname{rank}(R_0)}
                                      \|B\|_{\rm op}.
\]
The second term is below \(2^{-134}\). Combining these
estimates bounds the mean over rounding seeds of the
RMS error over starts, and hence the joint RMS.

| Block bits | Level bits | Mean RMS error exceeds |
|---:|---:|---:|
| 20 | 57,000,000 | .63210 |
| 20 | 109,499,900 | .32903 |
| 21 | 109,499,900 | .46533 |

All three bounds are for the complex output or real
unit signs. Neither these nor the short-list estimates
prove a lower bound on the cost of every sampler.
In particular, failure on high-energy arrays and nonlinear
processing of the selected outputs require separate analysis.

## Calendar and decision

For any fixed slot and slope, the [progression estimate](quadratic_line_radius_strip_grh.md)
under Dirichlet GRH gives prime probability at least
\(\rho(V)=1/(VH\log 2)-2^{-180}>2^{-24}\).
This gives over \(2^{218999976}\) prime starts. The
[size and congruence checks](prime_norm_window_sampler_bulk.md)
place every label above \(10^{99999999}\) and below
\(D^3\). The [seventh-root test with centered discriminant](prime_norm_window_turns.md)
and a separate replay give a deterministic proof path.

Use the conservative conditional second-moment bound
\(u_0\) from the disjoint-block calculation. With \(b\)
blocks, \(N=b2^P\), iterate the tilted update from
\(C_0=.041\) with sibling input \(2^j u_0\) at step \(j\).
Put \(L=C_P+(N-2^P)u_0\). The probability floor for a
single draw is \(p_*=N\cdot.041\rho(.041)/L\). Each reply
has two signed components, each centered in a residue ring
large enough for \(2^{24}\sqrt{2^P\cdot 2L/.04}\).
The argument permits arbitrary output when the sum of
squared scores exceeds \(2L/.04\).

For \(d\) independent draws debit
\(.002002+2^{-60}+d(b-1+P)2^{-128}\) from
\(1-(1-p_*)^d\). With (2) also debit \(2^{-35}\)
once. The floors below round down under either inverse.
Charge a primary proof budget of 652,514,127 square
equivalents per draw and one independent replay of
664,385,680 at .0066899224 T4 seconds per square.
Use 365 days with 75 reserved, three setup hours,
120 input seconds and .001 second per slot.

| Draws | Blocks | P | Level bits | Bits per component | Calls | Net floor | Available s/call | Packed reply bytes |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 32 | 21 | 109,499,900 | 39 | 106 | .503333 | 110,713.54 | 1,034 |
| 3 | 6 | 21 | 109,499,900 | 38 | 81 | .508633 | 92,183.16 | 770 |
| 4 | 5 | 20 | 109,499,900 | 37 | 100 | .516073 | 31,183.44 | 925 |
| 4 | 64 | 20 | 57,000,000 | 39 | 336 | .506567 | 8,544.28 | 3,276 |

The short seed costs \(6P+P(P-1)/2\) bits per block.
For comparison the full-offset implementation below
allows three extra precision bits in all \(P+3\) angles.
Uniform lifts on these finer grids satisfy the same
moment argument. Packed input includes both start and
slope, rounding randomness, masks and all choices.

| Draws | Blocks | Short seed bytes, all draws | Full seed bytes, all draws |
|---:|---:|---:|---:|
| 2 | 32 | 164,253,390 | 164,259,342 |
| 3 | 6 | 246,376,809 | 246,378,483 |
| 4 | 5 | 328,502,115 | 328,503,813 |
| 4 | 64 | 276,011,360 | 276,033,088 |

The three-draw schedule has 37,748,736 slots and
7,466,835.99 seconds available after the listed charges.
All additional setup, signed sums, selection, output
and retries must fit this total. The average allowance
is about 25.6 hours per complex call. These conditional
figures require correct replies within budget. They
exclude publication time and competition for priority.

Retire the explicit rational recurrence and the tested
linear compressions. Even one full-width register array
at the favorable cut would be impractical. The remaining
question is whether the child selection can be computed
directly for sampled starts with controlled total error,
using the permission to fail on high-energy panels.
The [direct benchmark](prime_norm_window_reciprocal.md)
remains about 138,222 years for 50% on a T4 plus one
concurrent M4 thread. No target-scale speed credit.

## Reproduction and observations

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_chirps.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_chips.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_implicit.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_tail.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_sections.py
~~~

* The [ideal phase test](prime_norm_window_sampler_chirps.py)
  used 12 arrays, 221,952 phase vectors and 360 node and
  leaf checks. The largest scaled first and sibling
  errors were below \(1.69\cdot10^{-15}\) and
  \(1.34\cdot10^{-15}\) with zero second-moment excess.
  A separate 160-bit interval calculation for all 4,096
  seeds on eight sites handled 4,610 exact zeros in a
  cyclotomic basis.
* The [integer phase test](prime_norm_window_sampler_chips.py)
  grouped 1,048,576 full and 8,192 short seeds on four
  sites for all 81 ternary arrays. It also grouped
  2,097,152 short seeds on eight sites for three arrays.
  All 672 leaf moment checks passed. The traversal
  matched 28,950 phases with 60,856 changed-bit updates,
  1,280 subtractions and 1,977 empty nodes. Dropping
  offsets changed 22,118 phases. Narrowing residues
  aliased 490 components.
* The [implicit replay](prime_norm_window_sampler_implicit.py)
  checked 844 labels, 181 frequencies, 24 norm identities,
  896 two-component replies and 384 child subtractions.
  Narrowing the centered residues to 22 bits changed 848
  replies. The table shows the final run, including
  direct checks in the read times. Setup includes both
  inverse implementations and positive rounding.

| Level | Slots | Nonzero weights | Denominator degree | Setup ms | 224 replies and checks ms |
|---:|---:|---:|---:|---:|---:|
| 8 | 8 | 2 | 6 | .098 | 3.722 |
| 16 | 16 | 4 | 30 | .162 | 6.808 |
| 32 | 32 | 9 | 149 | .328 | 36.879 |
| 64 | 64 | 17 | 545 | .632 | 143.950 |

The integrated replay used all 64 pairs of starts and
slopes through seven, two blocks of eight sites and
fresh randomness for rounding, phases and choices.
All 320 signed calls and 192 child subtractions agreed
with direct integer scores. All 64 selections reached
a nonzero leaf and the proof agreed with trial primality.
There were 22 prime selections among the 64 and 200
prime slots among 1,024. These overlapping toy populations
only check implementation.

* The [adaptive period replay](prime_norm_window_sampler_tail.py)
  checked 524,288 choices over eight settings, with
  different winning lists in every setting. It checked
  34 gap energies and four finite Gram bounds. Maximum
  spectral reconstruction error was below \(7.03\cdot10^{-15}\).
  The initial toy scale of four gave a vacuous inequality.
  The final scale was 32 and the Möbius replay rounds
  magnitudes before applying signs.
* The [matrix replay](prime_norm_window_sampler_sections.py)
  checked 24 modular widths and 12 singular-value bounds.
  The maximum reconstruction error was below \(2.10\cdot10^{-13}\).
  The initial toy bound lost to the constant mode.
  Subtracting it and charging one extra rank gave a
  lower bound .294065 against actual residual .761728
  in the strongest miniature case.

Independent checks covered the moment identities,
304 exponent profiles in the shorter inverse, the
module argument, the approximation bound and the
three-draw calendar. The timed low-priority M4 runs
include diagnostics, corrections and replays.

| Program | Runs | CPU s | Summed wall s | Peak RSS bytes |
|---|---:|---:|---:|---:|
| Ideal phases | 3 | 1.85 | 1.92 | 74,104,832 |
| Integer phases | 1 | .96 | .99 | 100,368,384 |
| Implicit recurrence | 2 | 1.67 | 1.73 | 72,400,896 |
| Adaptive periods | 6 | 3.38 | 3.66 | 140,296,192 |
| Matrix sections | 3 | 1.47 | 1.54 | 79,314,944 |

Total timed use was 9.33 CPU seconds and 9.84 summed
wall seconds, plus small untimed scalar checks. Zero
GPU, Colab, target candidates or predictive holdouts.
