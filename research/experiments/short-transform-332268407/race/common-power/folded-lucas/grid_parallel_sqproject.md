# Can a lattice symmetry cancel different square positions?

One integral matrix pairs representations on distinct labels of a small
grid. On 1,365 labels a greedy pairing removed **230 of 1,053** terms
from the pooled corrected parity \(G_8\), including a pairing between
two prime labels. This experiment enumerated the terms first.

For the [new random grid](grid_parallel_squarelift.md), the probability
that **any** rational isometry within the bounds below can move a term
to a different label is below \(2^{-35880}\). This includes choices
made after seeing the draw, all subsets and all layers of the parity
test. For integral matrices the surviving actions only give coordinate
signs and swaps. The proof also covers 93,070,204 ways of distributing
the large power of two between the form and its third coordinate.
[Replay](grid_parallel_sqproject.py)

## The ternary form

Write \(m=186140406,\ Z=2^{140000000},\ c=a+6Sz\) for the uniform
draw \(Z\le z<2Z\) of the linked construction. The primes from 5
through two million have product P. For \(0\le t\le m/2\) set
\[
 \delta_t=2^{m-2t}P,\qquad \Delta_t=\delta_t c,\qquad b=2^t L_0j .
\]
Every b is integral, including the rational Gaussian multipliers.
For every k in the corrected parity test keep just the positive
representations with odd x and \(\gcd(x,y)\) a perfect \(k/2\)-th
power. Thus a parity query asks for the count modulo two on
\[
                    x^2+y^2-\Delta_t b^2=1
\]
with the indicated tags and the queried b values. Signs may be chosen
freely to apply a symmetry.

Consider rational linear isometries M of this form. Write the last row
as \((u,v,w)/h\) with integer entries and positive denominator. The
bounds are
\[
       h\le 2^{16000},\qquad |w|<W_t=2^{328800000-2t}.
\]
At the last normalization the exponent on the right is 142,659,594.
The bounds constrain only this row. At \(t=0\) they also cover
isometries within these bounds in the original j coordinate, since
conjugating by \(\operatorname{diag}(1,1,L_0)\) multiplies u and v
by \(L_0\) and keeps w and h. An invertible affine symmetry of the
whole surface is linear. Comparing the images of a point and its
negative makes the translation orthogonal to a spanning set.

For \(C=\operatorname{diag}(1,1,-\Delta_t)\), the identity
\(M^\mathsf T C M=C\) gives \(M C^{-1}M^\mathsf T=C^{-1}\).
Consequently
\[
                  w^2-h^2=\delta_t c(u^2+v^2).
\]
A row with \(u=v=0\) preserves b up to sign and hence preserves the
label. The problem reduces to showing that it is very unlikely for
even one integer \(h<|w|<W_t\) to have \(w^2-h^2\) divisible by
\(\delta_t c\). This excludes all directions simultaneously. An
[earlier hyperboloid calculation](proth_diffusion_fareyhyperboloid.md)
on a different fixed grid used continued fractions for individual
directions and a component bound for small entries.

## Counting all potentially mixed rows

Suppress t in \(\delta,W\), take w positive and put \(X=2^{139700000}\).
Since P has 2,883,351 bits,
\[
 2^{189023756-2t}<\delta<2^{189023757-2t},\qquad
 \delta X<W,\qquad W^2/\delta<X^4.
\]
Whenever \(l=(w^2-h^2)/\delta\) is a positive integer, at most
\(\tau(l)\) draws are possible, since distinct z give distinct
positive c dividing l. This count allows repeated primes in c as
well as factors shared with \(\delta\).

For every \(1\le l<X^4\) the ordinary divisor count satisfies
\[
          \tau(l)\le 8\sum_{\substack{d\mid l\\d\le X}}\tau(d)^7 .
\]
There are at most three prime factors exceeding X with multiplicity.
Group the remaining prime factors greedily, starting a new group when
the product would exceed X. Two successive groups together exceed X,
so there are at most seven groups. Submultiplicativity bounds the
product of their divisor counts by the seventh power of the largest.
An empty grouping uses \(d=1\).

Fix \(h,d\). The number of solutions to \(w^2=h^2\bmod\delta d\)
in one period is at most
\[
                  4\cdot 2^{148931}\tau(d) h .
\]
Indeed for a prime power \(q^e\) let \(v=v_q(h)\). If \(2v\ge e\)
there are \(q^{\lfloor e/2\rfloor}\le q^v\) possibilities. Otherwise
remove \(q^{2v}\) from the congruence. A unit has at most two square
roots for odd q and four at two, each with \(q^v\) lifts. The
148,931 odd primes of P and at most \(\omega(d)\) additional primes
give the stated bound by CRT. As \(\delta d<W\), each residue occurs
at most \(2W/(\delta d)\) times.

The remaining sum is bounded by
\[
 \sum_{d\le X}\frac{\tau(d)^8}{d}
 \le\left(\sum_{n\le X}\frac1n\right)^{256}
 \le (1+\log X)^{256}<2^{6912}.
\]
An ordered list of eight divisors of d injects into the ordered
factorizations of d into 256 factors. For each prime power in d,
number its copies and give each divisor the initial copies up to its
exponent. Place each copy into the factor indexed by the subset of
divisors that include it. Multiplying the factors indexed by subsets
containing position i recovers divisor i. Dropping the product
restriction on the 256 factors gives the displayed upper bound.

With \(H=2^{16000}\) and \(\sum_{h\le H}h\le H^2\), the union bound
for one normalization is therefore
\[
 \frac{8\cdot 2 W}{Z\delta}\cdot 4\cdot 2^{148931}H^2\cdot 2^{6912}
 < 2^{328800000-189023756-140000000+6+148931+32000+6912}
 =2^{-35907}.
\]
There are fewer than \(2^{27}\) normalizations. A single draw serves
all of them, so the announced bound follows without independence.

## What can remain on one circle

If the last row preserves the third coordinate up to sign, the spatial
block is an orthogonal matrix and the mixed column vanishes. Write the
first spatial row as \((A,B)/d\) in lowest terms. Then
\(A^2+B^2=d^2\) and A is invertible modulo d for \(d>1\), since any
prime shared with d divides B too. To map an integer point to another,
\(Ax+By=0\bmod d\), which gives \(d\mid x^2+y^2=n_j\).

Consequently, on the screened grid, any denominator through four
million reduces to one. On a prime label the same holds for every
denominator below that label. Integer orthogonal matrices give only
signs and swaps, already identified by positivity and the odd-first
rule. Arbitrarily long paths through the allowed isometries preserve
the label whenever the mixed rows have been excluded. Larger entries,
nonlinear pairings and other ways to compute a single parity require
separate analysis.

## Explicit checks

On the reduced form with coefficient 304 the matrix
\[
       \begin{pmatrix}31&16&608\\16&7&304\\2&1&39\end{pmatrix}
       \begin{pmatrix}-121\\16\\7\end{pmatrix}
       =\begin{pmatrix}761\\304\\47\end{pmatrix}
\]
connects prime labels 14,897 and 671,537. The replay checks its Gram
matrix and inverse. For all \(1\le b<4096\) coprime to six, it lists
the positive points on \(x^2+y^2=1+304b^2\) and checks each tagged
parity independently from the prime powers of the label. There were
139 primes. Apply all spatial signs, keep edges within the same layer
with different b, and greedily remove disjoint pairs in sorted order.

| Layer | Terms | Odd labels | Distinct edges | Terms removed |
|---|---:|---:|---:|---:|
| 2 | 1,223 | 175 | 174 | 324 |
| 4 | 1,060 | 140 | 127 | 234 |
| 8 | 1,053 | 139 | 125 | 230 |

For a separate check use \(\delta=5\cdot2^{6-2t}\) for \(0\le t\le3\),
\(c=5+42z\) for \(8\le z<16\), \(h\le8,\ W=128\delta,\ X=64\).
Among 25,171 rows divisible by \(\delta\), the replay counted 954
compatible draws including multiplicities. The short-divisor bound
held on every row. Summing over the rows gave the same weighted
short-divisor count as 2,048 independent modular-root calculations.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqproject.py
~~~
