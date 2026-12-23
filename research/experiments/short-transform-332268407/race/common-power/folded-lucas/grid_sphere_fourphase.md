# Coverage of the diagonal and limits of partial-bit prediction

The [diagonal reader](grid_sphere_fourband.md) recovered the planted
representations. Under the original random draw, that direction has
probability below \(2^{-83048185}\) of containing any point over
54 panels. Even choosing the input by sampling a point in a large
legal square gives prime probability below \(6.77\cdot10^{-7}\)
per draw.

There is also a limit on learning which residues to search. Reveal
the low 221,461,959 bits for free. Let each possible starting residue
use its own decision tree with up to 44,500,000 more bit probes.
If the joint list has at most \(2^{100}\) residues on every input,
the chance of including even one actual representation across 54
panels is below \(2^{-73}\). This result concerns finding individual
points. The complexity of computing just the sum modulo two remains
open. [Reduced checks and numerical bounds](grid_sphere_fourbandcheck.py)

## Counting all points in one seed

Use the [original grid](grid_sphere_four.md#encoding-the-grid).
Take \(m=332192813,\ s=110730981,\ D=2^m,\ k=s-3=110730978\)
and \(U=2^k\). The odd part C of the wheel has 3,049,709 bits.
With \(G=8UC,\ L=2^{218412121}\) we have \(D/8<GL<D/4\).
Draw \(B=B_0+Gv\) for a fresh uniform integer \(0\le v<L\).
There are \(n=357998\) live addresses r. Put \(Z=24000000\),
\(i=Z-r,\ N=B+iD,\ R=2^{166096419},\ X=2^{332192840}\).
Each \(N<R^2<X\) is a unit modulo G.

Write \(x=1+4z,\ y=4j>0\) with signed x. A representation of
N then satisfies
\[
 x^2+y^2=1+8F(z,j),\qquad F(z,j)=z+2z^2+2j^2.
\]
For each seed \(t=j\bmod U\), \(F(z_t,t)=0\bmod U\) uniquely
fixes \(z_t\bmod U\), since the difference quotient in z is odd.
At each address the number of allowed pairs of residues modulo C is
\[
 C\rho,\qquad
 \rho=\prod_{p\mid C}(1-\chi_4(p)/p)=1.27347648761147\ldots .
\]
Indeed a prescribed nonzero norm has \(p-\chi_4(p)\) solutions
over the field of odd order p, by the split or inert norm map.
Each lifts p ways per additional power since its gradient is nonzero.
Here \(\chi_4(p)\) is 1 or \(-1\) for \(p=1\) or 3 modulo four.

For one address, over all v, the norm interval is
\([B_0+iD,B_0+iD+GL)\). The region in the z,j plane is a half
annulus of area \(\pi GL/32\). Once a seed and an odd residue pair
are fixed, the remaining grid has spacing CU. Every grid point in
the region determines exactly one legal v.

Use half-open square tiles of side \(J=CUH,\ H=2^{52300000}\).
Each whole tile contains exactly \(H^2\) points from this grid.
The union of boundary tiles has area at most \(256RJ\). Indeed
they lie within \(2J\) of two arcs of radii at most \(R/4\) and
two segments on the horizontal axis. Bounding each arc by a full
circular strip and each segment by a rectangle with round ends
suffices. As \(RJ/(GL)<2^{-15704}\), inner and outer counts differ
from the area estimate by a relative factor below \(2^{-15680}\).
Summing over odd residue pairs gives the count for one seed at one
address across the entire draw space,
\[
 (1\pm2^{-15680})\,\frac{\pi GL}{32(CU)^2} C\rho
  =(1\pm2^{-15680})\,\lambda\frac{L}{U},\qquad
 \lambda=\pi\rho/4=1.00018609449988\ldots .
\]

The [direction condition](grid_sphere_fourband.md#size-of-the-group)
selects fraction \(2^{2-g}\) of the seeds at \(g=83048212\).
The same permutation proof works at the present finer precision k.
The union probability over 54 panels is at most the expected number
of selected points,
\[
 54n\cdot1.001\cdot2^{2-g}<2^{-83048185}.
\]
Also, every prime on the grid has exactly one representation with
these sign conventions. Hence the fraction of primes under uniform
sampling of all points is the fraction under uniform sampling of
all labels divided by \((1\pm2^{-15680})\lambda\).

## Uniform sampling inside a chosen square

Allow any choice of address, seed, odd residue pair and square as
above, subject to every point being legal. Draw a fresh uniform
point on the \(H\times H\) grid with spacing \(T=4CU\) in x,y.
The square can depend on earlier samples.

Apply the [Gaussian ideal sieve](grid_affine_sectors.md#lattice-counts-for-the-sieve)
at \(P=2^{52290000}\). For any prime \(p\nmid G\) the local density
of norms divisible by p is
\[
 h(p)=1-(1-1/p)(1-\chi_4(p)/p).
\]
At a split prime the two lines have one intersection. At an inert
prime the density is \(1/p^2\). For squarefree d coprime to G,
inclusion and exclusion leaves at most \(3^{\omega(d)}\) signed
translated square grids of spacing \(T\sqrt{N\mathfrak a}\), where
the ideal norm is at least d. Counting cells meeting the four sides
of the square of side TH gives error at most
\(256\cdot3^{\omega(d)}(1+H/\sqrt d)\) before normalization.

Use the same Selberg square with weights bounded in magnitude by
one. Each prime norm exceeds P. There are at most \(3^{\omega(d)}\)
index pairs of least common multiple d. Summing the errors through
\(P^2\) with \(9^{\omega(d)}=\tau_9(d)\) on squarefree d gives
\[
 256(1+2\log P)^8(P^2+2PH)/H^2 < 2^{-9700}.
\]
This follows by summing the first eight divisors harmonically.
The reciprocal ideal sum in the sieve denominator is at least
\(\pi\rho(\log P-4)/(4f)\) with \(f=G/\varphi(G)<24.54078\).
Here the factor for restoring ideals at the omitted primes is
\(f/\rho\), including two at the ramified prime. Therefore
\[
 \Pr(N\text{ prime})\le
 u=\frac{4\cdot24.54078}{\pi\rho(\log P-4)}+2^{-9700}
 <6.7696075900\cdot10^{-7},\qquad
 (1-u)^{1023000}>1/2 .
\]
This conditional estimate also holds for adaptive mixtures of
such squares with a fresh uniform point each time. Choosing among
already evaluated points would require a separate analysis.

## Uniqueness after revealing the low bits

The first \(2k+3=221461959\) bits of B specify the phase
\[
 e=\frac{B-1}{8U}\bmod U.
\]
It is uniform since C is odd and U divides L. Each phase has
\(T_0=L/U=2^{107681143}\) equally likely completions. Writing
\(z=z_t+Ua,\ j=t+Ub\) yields
\[
 a=c_t+d_t b\bmod U,\qquad
 c_t=\frac{e-F(z_t,t)/U}{1+4z_t},\quad
 d_t=\frac{-4t}{1+4z_t}\bmod U .
\]
Put \(W=R/(4U)=2^{55365439}\). The spans in a and b are at
most \(2W,W\). Set aside any seed admitting
\[
 1\le q\le W,\qquad |w|\le2W,\qquad qd_t=w\bmod U.
\]
At every other seed two different points are impossible at a fixed
phase. Their difference would give such a q and w unless their b
coordinates agree, in which case the a coordinates agree as well.
The norm intervals are disjoint between addresses. A retained seed
therefore fits at most one address and one completion, over the
entire panel at that phase.

The map \(t\mapsto t/(1+4z_t)\) is a permutation modulo U. Subtracting
the defining F equations shows that \(z_t-z_{t'}\) is divisible by
every power of two dividing \(t-t'\). Thus the difference of the
ratios has the same valuation as \(t-t'\) for distinct residues.
For fixed q let \(d=\gcd(q,U)\). Only multiples of \(4d\) can
occur as w, each for at most \(4d\) seeds. Consequently the number
set aside is bounded by
\[
 \sum_{q=1}^W(4W+4\gcd(q,U))
 =4W^2+4W(1+\tfrac12\log_2 W)<1.001\,U\,2^{-98}.
\]
The equality counts q by its power of two. By the one-seed count,
the probability any set-aside point occurs over 54 panels is below
\(54n\cdot1.001^2\cdot2^{-98}<0.6\cdot2^{-73}\).

## Lists based on individual bit probes

Condition on the low phase, earlier independent panels and all
independent random choices. Give each seed its own decision tree
for membership in the list. The only additional information about
this draw consists of at most \(b=44500000\) adaptive probes of
individual bits among the \(l=m-2k-3=110730854\) high bits of B.
The list may contain up to \(2^{100}\) seeds for each legal input.

Form the binary acceptance matrix with seeds as rows and the
\(T_0\) legal completions as columns. A path multiplies at most b
tests of bits or complements. Summing accepting paths over
\(\mathbb F_2\) and reducing repeated variables gives multilinear
degree at most b. Restricting to legal columns preserves the upper
bound on rank
\[
 \mathcal R\le\sum_{a=0}^b\binom{l}{a}
 \le2^{l H_2(b/l)}<2^{107634491.021}
\]
with \(H_2\) the binary entropy. Basis columns cover every row that
is ever accepted, so at most \(2^{100}\mathcal R\) retained seeds can
ever appear. Each can match at most one completion. Hence the chance
of a retained match on one panel is at most
\(2^{100}\mathcal R/T_0<2^{-46551}\). Summing over 54 panels and
including the set-aside contribution gives the claimed \(2^{-73}\)
upper bound. This model charges every high bit used by a decision,
including any shared preprocessing it depends on.

## Rank when individual seed contributions must be preserved

For all but a fraction \(2^{-84}\) of phases, at every address more
than \(2^{107680783}\) completions have retained points. In particular
a matrix giving each seed's actual contribution separately, with
completions as rows, has rank at least this large over any field.
Distinct nonempty rows have disjoint supports by uniqueness. This
argument also works for the unshifted full panel. Summing the columns
into one parity can destroy the rank.

### Concentration within the phase

In a whole J-side tile at a fixed address and odd residue pair let
\(A(e)\) count retained points of phase e. If S is the retained seed
set, its mean is \(H^2|S|/U\). For each seed the lifts run over H
consecutive steps of size CU in each coordinate. For a nonzero
frequency h modulo U take
\[
 Q=U/\gcd(h,U),\quad h'=h/\gcd(h,U),\qquad
 u=h'C(1+4z_t),\quad v=h'C\,4t\bmod Q .
\]
Expansion of F shows that these are the two phase increments
multiplied by the reduced frequency. With
\(D_H(u)=\sum_{j=0}^{H-1}\exp(2\pi iju/Q)\) the normalized Fourier
coefficient satisfies
\[
 |\widehat A(h)|\le U^{-1}\sum_{t\in S}|D_H(u)D_H(v)|.
\]
The geometric series gives
\(\sum_{u\bmod Q}|D_H(u)|\le H+Q(1+\log Q)\).
When \(Q\le H\), the first increment u is odd and Q divides H,
so every term vanishes. For \(Q>H\) the sum is at most
\(Q(2+\log Q)\). At fixed h each v has at most four preimages
modulo Q. Bounding the other sum by H gives
\(\max|\widehat A(h)|\le4H(2+\log Q)\).

Across h at the same Q each pair \((u,v)\) has at most 16 preimages
\((h',t\bmod Q)\). Indeed \(u^2+v^2=(h'C)^2\bmod Q\) has at most
four odd roots for \(h'C\), then v gives at most four choices of t.
Accounting for \(U/Q\) lifts and the Fourier normalization gives
\[
 \sum_{h\text{ at }Q}|\widehat A(h)|\le16Q(2+\log Q)^2.
\]
Multiply by the maximum at each level and sum over powers of two.
By Parseval,
\[
 \frac{\operatorname{Var} A}{H^4}
 \le128(2+\log U)^3 U/H^3 < 2^{-46168934}.
\]
The denominator uses the ideal mass \(H^2\) squared. The triangle
inequality in normalized \(L^2\) gives the same relative bound on
the sum over whole tiles and odd classes without independence.
Chebyshev at deviation \(2^{-80}\) of the ideal mass, followed by
the union over n addresses, costs less than \(2^{-46168754}\).
The boundary loss and the fraction of seeds set aside leave more
than \(1.00018\,T_0\) retained points per address, each at a
different seed.

### Distinct completions

Let \(R_{r,v}\) count all representations at one address for one
draw. The two-square formula gives
\(R_{r,v}^2\le\tau(N)^2\le4^{\Omega(N)}\), counting prime factors
with multiplicity. Let d be the product of the first
\(\lfloor16\Omega(N)/25\rfloor\) smallest prime factors with repeats.
Then \(d\le X^{16/25}<L\) and
\(4^{\Omega(N)}\le9\cdot9^{\Omega(d)}\) since \(9^{16}>4^{25}\).
All its prime factors exceed \(Y=960001\), and d is coprime to G.
For a fixed such d the divisibility probability is at most \(2/d\).

Apply Rankin's bound with \(\sigma=1+1/\log X\). Since
\(d^{\sigma-1}\le\exp(1)\), the moment is bounded by
\[
 \mathbb E_v R_{r,v}^2
 \le18\exp(1)\prod_{p>Y}(1-9p^{-\sigma})^{-1}
 \le18\exp(1)(1+\log X)^9\exp(81/Y)<2^{256}.
\]
Here \(-\log(1-9x)\le9x+81x^2\) for \(0\le x\le1/Y\),
\(\sum_{p>Y}p^{-2}\le1/Y\) and \(\zeta(\sigma)\le1+\log X\).
Markov's inequality for the phase-conditional moment at \(2^{360}\)
and a union over n addresses cost less than \(2^{-85}\). Combining
both exceptional sets costs less than \(2^{-84}\). Cauchy–Schwarz
now gives more than \((1.00018)^2T_0/2^{360}>2^{107680783}\)
completions with retained points per address.
