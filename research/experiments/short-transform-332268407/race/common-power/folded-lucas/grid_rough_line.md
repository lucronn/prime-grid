# Exact pairwise sampling on a power-of-two grid

Eight random lines cover **79,952,000 positions** with pairwise
independent addresses in the [rough progression](grid_rough_draw.md).
Each trial prime needs one modular interval calculation per line.
On a reduced line, given the residues, reporting all 262 strikes took
1.70 ms of CPU time versus 239 ms for scanning every cell in Python.
The measurement covers the strike calculation alone.

With a screen through \(2^{50}\), a budget of **2,592,000 individual
primality checks** gives over 50.0015% probability of discovery under
the fresh-step assumptions below. The [earlier grid](grid_order_new_theta36_rowjump.md)
used 160,071,680 raw addresses. Its refined budget of 2,587,346 long
tests is still smaller. The present improvement is in generating and
screening the addresses. Reading every trial prime up to that depth and
testing the survivors remain expensive.
[Replay](grid_rough_line.py) · [Direct discovery comparison](grid_rough_paths.md)

## Exact addresses

Write the labels as \(n_0+mk,\ 0\le k<M\) for \(m=2q\) as in the
[one-draw calculation](grid_rough_draw.md). The number M is a power
of two at least \(2^{221243944}\). For line length \(T=9994000\), set
\[
 W=\prod_{p\le T}p,\qquad P=1+W\lceil M/W\rceil .
\]
Thus \(M<P\le M+W\) and every nonzero difference of indices is a
unit modulo P. The bound \(W\le4^T\) follows by induction. At
\(T=2j+1\) the primes from \(j+2\) through \(2j+1\) divide
\(\binom{2j+1}{j}<2^{2j}\) for \(j\ge1\), and the even case above
two adds no prime.

Independently draw A and B uniformly modulo P. Form
\[
 w_i=\lfloor(A+iB)/P\rfloor,\qquad z_i=A+iB-Pw_i,\quad 0\le i<T.
\]
Use \(k_i=z_i\) when \(z_i<M\), otherwise draw a fresh independent
uniform address below M for this slot. Before patching, every pair of
distinct slots is uniform on the full square by the invertible
two-by-two matrix with determinant equal to their difference. The
independent replacement kernel takes each uniform input to a uniform
address below M, so independence of each pair survives. This includes
zero slopes, coincident addresses and repeated labels. The probability
of any replacement across eight lines is at most \(8TW/M<2^{-1000}\).
For a deterministic check, the count of replacements is the difference
of the two floor sums with starts \(A+P-M\) and A. If positive, report
the indices satisfying \((A-M+iB)\bmod P<P-M\) and handle them directly.

## One short calculation per trial prime

Try \(Q=2^{64}\), \(a=\lfloor QA/P\rfloor,\ b=\lfloor QB/P\rfloor\).
The integers \(\lfloor(a+ib)/Q\rfloor\) are all at most \(w_i\).
Equality of the two sums over i therefore certifies every value.
The [Euclidean floor sum](proth_diffusion_auxtrace.py) checks this
without a scan. If equality fails use \(a=A,\ b=B,\ Q=P\) exactly.
Failure on one line requires some \(z_i/P<(i+1)/2^{64}\), so its
probability is at most \(T(T+1)/2^{65}+T/P<0.00000271\) by uniformity.
The check and fallback preserve the original distribution.

For each odd trial prime p, solve \(k=-n_0/m\bmod p\) and call the
residue u. Every such p up to the cutoffs below is coprime to m.
When \(p\mid P\), simply report \(A+iB=u\bmod p\). Otherwise let
\(c=(A-u)/P,\ d=B/P\bmod p\) using modular division. At unpatched
positions divisibility is equivalent to
\[
 w_i=c+id\bmod p
 \quad\Longleftrightarrow\quad
 (a-Qc+i(b-Qd))\bmod(Qp)<Q .
\]
All huge integer inputs except the precomputed compression parameters
enter through residues. With the usual Q and \(p<2^{50}\), the
modulus fits 114 bits. Products can be wider. The residues modulo each
p must still be calculated. When \(p\le T\), the residue of P is one.

Use the [modular interval jump](grid_order_new_theta36_rowjump.md#reporting-the-columns-directly)
on a progression of slope D, start C, modulus L. To recover indices
even at a nonunit slope put \(g=\gcd(D,L)\), \(l=L/g\). Report only
the first \(\min(l,T)\) values in range. Each reported value v has
one preimage \(i=(v-C)/g\cdot(D/g)^{-1}\bmod l\), taking zero for
\(l=1\). Emit \(i,i+l,\ldots<T\). This costs one gcd and inverse,
\(O(\log T)\) descent steps plus work proportional to hits. Remove
the original hits at patched slots and insert those of the replacements.

## Discovery budget

Condition on a good q. With \(N=332192810\), the [prime windows](grid_rough_draw.md#counting-the-surviving-composites)
and \(q/\varphi(q)<1+2^{-492}\) bound the uniform prime fraction by
\[
 a_-=\frac{2(1-2^{-80})}{(N+1)\log2},\qquad
 a_+=\frac{2(1+2^{-80})}{N\log2}.
\]
Here \(V-X\) is between \(m(M-1)\) and mM. Pairwise independence and
the first two inclusion-exclusion terms give probability at least
\(b=Ta_- -\binom T2 a_+^2\) of a prime in one line. Eight independent
lines give \(1-(1-b)^8>0.50018804\).

Let S count all surviving positions, retaining repetitions, after a
screen through Y. Write \(C_Y=\prod_{p\le Y}p/(p-1)\).
One uniform address survives with probability at most
\(2/C_Y+2^{-800}\). Indeed, use inclusion-exclusion through order 256
on the odd trial primes. Each intersection has probability within
\(1/M\) of the reciprocal of its modulus. There are at most
\(2Y^{256}\) intersections. The independent product differs from
its upper truncation by at most \(5^{257}/257!\), since
\(\sum_{2<p\le Y}1/p<\log C_Y<5\) at the listed cutoffs.
Use the [explicit product bounds](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening).
Thus both the mean and variance of S are at most
\(\mu=8T(2/C_Y+2^{-800})\), by pairwise independence.

If \(S>r\) retain a uniform subset of r positions. The loss of a
possible discovery is at most \(\mathbb E[(S-r)_+]/r\), bounded by
\(\mu/(4r(r-\mu))\) since \((S-r)_+\le(S-\mu)^2/(4(r-\mu))\).
Test retained labels with the [order certificate](grid_radial_order_tree.md#certificate)
until one succeeds. Charge \(2^{-60}\) for bad q, duplicate abort and
witness failure at the first retained prime. The result is a sufficient
budget before the draw.

| Screen depth | Mean survivors below | Test cap | Discovery probability above |
|---:|---:|---:|---:|
| 28 | 4,626,229 | 4,630,000 | 50.01218% |
| 40 | 3,238,231 | 3,240,000 | 50.00468% |
| 50 | 2,590,551 | 2,592,000 | 50.00156% |

## Checks

For \(M=8,P=11,T=7\), exhaustive evaluation gave all 64 ordered
address pairs with equal mass in each of 21 position pairs. On the
16,384-slot reduced progression with \(P=16411\), the replay checked
11 lines including zero slope, 243 replacements and 17 exact fallbacks
across two compression settings. All 531,076 reported strikes agreed
with direct divisibility, counting repeated controls.

The timing above is the median of three single-thread CPU runs using
a 32,768-bit address space and 16,384 slots with 256 primes sampled
between 1,000 and 100,000. Both variants begin with supplied residues.
The direct loop also has every wrap count precomputed. These timings
exclude prime generation, large reductions, setup and survivor tests.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_rough_line.py
~~~
