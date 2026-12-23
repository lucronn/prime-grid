# How far can precomputed roots carry a generalized Fermat proof?

A known square root supplies a root of order \(4K\) in this family.
The **next root**, of order \(8K\), escapes even a ratio of two
1,048,576-term polynomials with arbitrary signed 69-bit coefficients
in the candidate's own radix. A natural normalization raises the
exclusion to **148 bits**. A separate argument for the entire ladder
forces at least **23,383,242 states** outside the 95-bit format on
any prime in the family.

These are restrictions on representations. They give no lower bound on
the runtime of other algorithms and eliminate no prime candidates.
[Replay](generation_root_ladder.py) · [Known root](gfn_reciprocity.md) · [Previous formal lift](grid_parallel_roottower.md)

## Candidates and the proposed shortcut

Use \(K=2^{20},\ a=223,\ 2^{24}<v<2^{25},\ \gcd(v,6)=1\) and set
\[
 B=2^a v^4,\quad N=B^K+1,\quad t=2^{(a-1)/2}v^2,\quad
 S=B^{K/4}-B^{3K/4},\qquad H=tS.
\]
The two residue classes give **5,592,406** distinct candidates.
Since \(B>2^{319}\) and \(2^{10}>10^3\), each has more than 100 million
digits. The inequality \(v^4<2^a\) makes N a Proth number. Since
\(N\equiv17\bmod24\), the base-three Proth test is exact.
Modulo N, \(S^2=2,\ H^2=B,\ B^K=-1\), hence H has order \(4K\)
at every prime divisor. Can a similar construction supply roots
many more levels up without the long modular squaring sequence?

For the rest of the argument suppose N is prime. Put
\(F=\mathbf Q(\zeta)\), where \(\zeta=e^{\pi i/K}\).
Reduction \(\zeta\mapsto B\bmod N\) is a ring homomorphism on
\(\mathbf Z[\zeta]\), since the minimal polynomial is \(X^K+1\).
In particular any nonzero algebraic integer in that ring reducing
to zero has absolute norm at least N. The conjugates of \(\zeta\)
are its odd powers. Orthogonality gives
\[
 \frac1K\sum_\sigma |P(\sigma\zeta)|^2=\sum_i p_i^2=\|P\|^2
\]
for every \(P(X)=\sum_{i<K}p_iX^i\). Allow independent integer P,Q
with \(|p_i|,|q_i|<2^b\) and \(Q(B)\ne0\bmod N\), chosen after seeing
the candidate and the desired residue.

## Direct jumps from the known root

For \(w=2,4,8,16\), ask for a primitive root of order \(4Kw\) in the form
\[
                  y=D H^r P(B)/Q(B) \pmod N
\]
with arbitrary integer r. Use \(D=1\) or the supplied normalization
\(D=S^{\lfloor a/w\rfloor}v^{\lfloor2/w\rfloor}\).
Since \(y^w\) is an odd power of H, and \(H^2=B\), this implies
\[
       P(B)^w=cS B^e Q(B)^w \pmod N
\]
for some e. Here \(c=t\) in the raw case and
\(c=2^{\lfloor(a\bmod w)/2\rfloor}v^{2\bmod w}\) after normalization.
Indeed \(D^w c=t\bmod N\).

The lifted difference
\(R=P(\zeta)^w-c\sqrt2\,\zeta^e Q(\zeta)^w\) reduces to zero
because \(\sqrt2=\zeta^{K/4}-\zeta^{3K/4}\).
It cannot vanish in F. Otherwise
\((P(\zeta)/Q(\zeta))^{w/2}\zeta_{4K}^{-e}\)
would give a square root of \(c\sqrt2\) inside an abelian extension
of the rationals. This real number has degree four. Every root of
\(X^4-2c^2\) has modulus \((2c^2)^{1/4}\), so the constant term of
a monic integral factor of degree d has fourth power \((2c^2)^d\).
Its valuation at 2 forces \(4\mid d\). The real root generates a
field missing the nonreal conjugates, impossible for a subfield
of an abelian extension.

At each embedding the triangle inequality and \(w\ge2\) give
\[
 |R^\sigma|\le
 (|P^\sigma|^2+(2c^2)^{1/w}|Q^\sigma|^2)^{w/2}.
\]
Taking the geometric mean and bounding it by the corresponding
arithmetic mean yields the necessary inequality
\[
 B^{2/w}<N^{2/(Kw)}
 \le \|P\|^2+(2c^2)^{1/w}\|Q\|^2
 < K2^{2b}\big(1+(2c^2)^{1/w}\big).
\]
The ratio \(B^{2/w}/(1+(2c^2)^{1/w})\) increases with v, since the
numerator grows as \(v^{8/w}\) and the denominator grows at most as
\(v^{4/w}\). At \(v=2^{24}\), use \(B=2^{319}\) and round the root
of \(2c^2\) up to the next binary power. This gives the following
excluded coefficient widths. A dash means the estimate gave no
positive width.

| Order sought | Raw b | Normalized b |
|---|---:|---:|
| \(8K\) | 69 | 148 |
| \(16K\) | 29 | 57 |
| \(32K\) | 9 | 23 |
| \(64K\) | — | 6 |

## Any long chain of repeated roots

For this bound use the unscaled format \(P(B)/Q(B)\).
The Proth chain \(y_j=3^{(N-1)/2^j}\) for \(1\le j\le aK\)
has exact order \(2^j\) at level j, by the quadratic character of 3.
The argument applies to any compatible chain of these orders.
Take the 233,832,427 levels with \(j>21\). Every lifted ratio
\(\alpha=P(\zeta)/Q(\zeta)\) for such a level is nontorsion.
Otherwise its order would contain \(2^{22}\), whereas adjoining
a primitive \(2^{22}\)-nd root requires twice the degree of F.

Write \(h\) for absolute logarithmic Weil height in bits.
For a represented level, put \(U=b+10.5\).
The integral pair P,Q evaluated at \(\zeta\) gives
\[
        h(\alpha)\le \tfrac12\log_2(\|P\|^2+\|Q\|^2)<U
\]
by bounding the archimedean maximum by the Euclidean norm,
applying orthogonality and discarding nonpositive finite contributions.

A uniform lower bound here is \(h(\alpha)\ge\log_2(5/2)/6\).
Indeed \(\tau(\zeta)=\zeta^5\) is Frobenius at every prime over 5.
The difference \(\alpha^5-\tau(\alpha)\) is nonzero since iteration
of equality would make \(\alpha\) torsion. At places over 5 it obeys
\[
 |\alpha^5-\tau(\alpha)|_v\le
 \tfrac15\max(1,|\alpha|_v)^5\max(1,|\tau(\alpha)|_v).
\]
For integral inputs this follows from Frobenius and unramifiedness
with \(|5|_v=1/5\). For a nonintegral input apply the same argument
to its inverse. Elsewhere the factor is one at finite places and
two at infinity. The product formula proves the bound.

Two represented levels d steps apart give the modular identity
\(P^{2^d}Q'-Q^{2^d}P'=0\), evaluated at B with P,Q at the higher
level. At \(\zeta\) the norm of this difference has magnitude at most
\(2^{K(2^d+1)U}\). Indeed Cauchy–Schwarz bounds each absolute value by
\[
   (|P^\sigma|^2+|Q^\sigma|^2)^{2^d/2}
   (|{P'}^\sigma|^2+|{Q'}^\sigma|^2)^{1/2}.
\]
Apply geometric versus arithmetic means to both factors. Thus for
\((2^d+1)U\le319\) the identity must lift exactly, so height multiplies
by \(2^d\).

Choose the largest g satisfying this last inequality and the smallest
L with \(2^L\log_2(5/2)/6>U\). Any \(L+g\) consecutive levels must have
at least g omissions. Otherwise at least \(L+1\) represented levels
span at least L steps with every gap at most g, contradicting the
height bounds. A shorter final block of length r requires at least
\(\max(0,r-L)\) omissions by the same argument.

| b | Window length | Omissions per window | Minimum omitted levels |
|---:|---:|---:|---:|
| 95 or 64 | 10 | 1 | 23,383,242 |
| 52 | 11 | 2 | 42,514,986 |
| 24 | 11 | 3 | 63,772,479 |
| 8 | 11 | 4 | 85,029,972 |
| 1 | 10 | 4 | 93,532,969 |

## Scaled checks

The replay found 11 FLINT-proven primes of 142–631 bits in the
specified scaled catalogue, built all their dyadic chains, and verified
44 normalized jump equations. For \(K=4\) it enumerated coefficients
from −7 to 7, and for \(K=8\) from −1 to 1. Both boxes are closed
under multiplication by B through signed rotation. Two representatives
therefore test all primitive \(8K\)-th roots, both directly and after
normalization. Set membership covered 5,512,881,152 ordered nonzero
numerator and denominator pairs in 641,152 denominator probes. All
22 known-root controls succeeded. The next root had zero hits.

A second check took exact polynomial squarings and added \(B-X\)
to each output numerator. All 69 altered steps still agreed modulo N,
but had nonzero resultant divisible by N and within the norm bound.
The prize-width results use only inequalities and small integer arithmetic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u generation_root_ladder.py
~~~
