# A quadratic permutation and the cost of translated root counts

The [affine support test](grid_affine_support.md) at order 256 is the
trace modulo 127 of a permutation with quadratic forward and inverse
maps. A simultaneous cyclic scan also gives the answer as the average
of one sequence. For a line containing a prime, a fixed linear
recurrence for that sequence has order above \(2^{332192809}\),
even after arbitrary reordering
at each label. Uniform sampling has probability below
\(2^{-253792784}\) of hitting any root on the entire 16-line grid
per probe. [Replay](grid_affine_orbit_sum.py)

## An exact fixed-point trace

Write \(B_n(x)=[x^{128}=-1\bmod n]\) and \(R_n=\sum_{x\bmod n}B_n(x)\).
All n are odd. At every prime power exactly dividing n, there are
128 roots if its prime is one modulo 256, otherwise zero. Hence
\(R_n\bmod127\) equals the mark bit, including composite marks.

On two residues take \((x,y)\mapsto(y,x+y^{128}+1)\).
The map is invertible by subtraction over every residue ring.
Its fixed points are \((x,x)\) with \(B_n(x)=1\).
For a lower degree use two seven-vectors u,v and put
\[
 H(v)=(v_0^2-v_1,\ldots,v_5^2-v_6,v_6^2+1),\qquad
 T(u,v)=(v,u+H(v)).
\]
Then \(T^{-1}(u,v)=(v-H(u),u)\). At a fixed point u equals v and
the first six equations force all six successive squares of \(v_0\).
The last equation is the mark test. Thus the permutation matrix
of T has trace \(R_n\). Take the direct sum over a selected line
or subinterval to obtain exactly the requested aggregate.

The permutation sign is always positive. Translation on an additive
group of odd order has only odd cycles. The swap of two blocks of
size \(n^7=1\bmod4\) has \(n^7(n^7-1)/2\) transpositions. The same
applies to the planar map with block size n. Replacing the trace by
the trace of any \(127^a\)-th power leaves the residue unchanged,
since all new fixed points come in cycles of size divisible by 127.
The quadratic map has \(n^{14}\) states in an explicit table.

## A single scan for the selected positions

Drop multiples of 127, which have zero roots. For the remaining
labels on one line let M be their least common multiple. Choose
arbitrary permutations \(\sigma_i\) of the residues at each label.
Over \(\mathbf F_{127}\) define
\[
    G(j)=\sum_i n_i B_{n_i}(\sigma_i(j\bmod n_i)),\qquad
    M^{-1}\sum_{j=0}^{M-1}G(j)=\sum_i R_{n_i}.
\]
Indeed each local residue occurs \(M/n_i\) times. M is invertible
in the coefficient field. This works with shared divisors among
composite labels and on any requested subset.

Suppose a selected label p is prime. Since \(X<n_i<3X\), all labels
are odd and distinct, and \(p>X=2^{332192810}\), no other selected
label has period divisible by p. By varying j modulo p while fixing
all other residues, any linear combination of shifts that is
constant on the whole sequence must be constant on the p component
separately. Equivalently, in the Fourier expansion over an algebraic
closure of \(\mathbf F_{127}\), every frequency of order p comes
only from that component. These expansions are valid since
\(127\nmid M\).

## Compressing exponents to bound the rank

The p component is a periodic mask with 128 nonzero positions. Use
the polynomial \(B(Z)=\sum_{x\in S}Z^x\) at its support S. For
affine permutations S is centrally symmetric, so after a translation
write \(S=\{\pm u_1,\ldots,\pm u_{64}\}\). For arbitrary permutations
translate one point to zero and use the 127 remaining offsets. Let
d equal 64 or 127 respectively and set
\[
               L=2^{\lfloor332192810/d\rfloor}.
\]
For each \(t\bmod p\) put the d fractional parts \(tu_i/p\bmod1\)
in a box of side \(1/L\). As \(L^d<p\), two values of t share a
box. Their nonzero difference a puts every \(au_i\bmod p\) within
\(p/L\) of zero. After dilation by a and a cyclic shift the mask
polynomial has degree \(D<2p/L\).

Dilation permutes the p-th roots of unity, and a monomial has no
zeros there. Therefore at most D of the p frequencies vanish.
For each selected prime p, the number of nonzero order-p frequencies
is at least \(p-1-D\). Add these bounds over the primes since their
frequencies have distinct orders. The number of nonzero frequencies
is the cyclic shift rank by diagonalizing translation. It lower-bounds
the dimension of any fixed linear representation \(u^\top A^j v\)
for all j, since every such sequence satisfies the characteristic
polynomial recurrence. In both cases one prime alone gives the
opening bound.

### Short linear combinations of shifts

Let \(\sum_j c_j G(t+j)\) be constant for every t, and combine
coefficients whose shifts coincide modulo p. If all combined
coefficients vanish, the p component contributes zero. Otherwise
there are two possibilities.

* For a nonzero constant on the p component, the translated masks
  must cover every residue. At least \(\lceil p/128\rceil\)
  distinct shifts are needed, more than \(2^{332192803}\).
* For zero on the p component, the product of B and the shift
  polynomial with exponents \(-j\) vanishes modulo \(Z^p-1\).
  Apply the same dilation to both polynomials. If the shift
  polynomial had at most \(L/2\) terms, a gap between consecutive
  cyclic exponents would have length at least \(2p/L>D\). Rotate
  its exponents after this gap. Its degree plus D is now below p.
  The ordinary product of two nonzero polynomials cannot vanish
  at that degree.

Thus nontrivial annihilation needs more than \(2^{5190511}\) shifts
in the affine case and more than \(2^{2615690}\) for arbitrary
permutations. These bounds apply to identities at every origin.
They leave open methods operating directly on the trace, on a
particular origin, or with other arithmetic information.

## Uniform probes including composite marks

For any marked label let s count its distinct prime divisors. The
j-th in increasing order is at least \(256j+1\). Consequently
\[
              3X>n>256^s s!>(256s/3)^s .
\]
At \(s=11200000\), \((256s/3)^{10}>2^{297}\) and
\(297s/10>332192812\), so s is smaller. There are \(128^s\)
roots. A uniform residue at each position therefore gives
\[
 \Pr(\text{any hit}) \le \sum_i R_{n_i}/n_i
       < 2^{26+7\cdot11200000-332192810}=2^{-253792784}.
\]
The residues can be correlated. The same union bound times the
number of probes holds for fixed shifts of one uniform origin.
If the origin is hidden and an adaptive search receives only hit information, its all-miss
path fixes all probes up to the first hit, so the bound also applies
after conditioning on its independent random seed.

## Checks

The replay checked every one of 657,733 planar points on five small
moduli. It tested the quadratic fixed-point equations on 301,318
possible starting coordinates and the inverse on 1,536 random pairs.
The traces on \(257^2\) and \(257\cdot769\) were 128 and 16,384.
Both supplied a mark despite being composite.

On the reduced progression \(3329+9984i,\ 0\le i<8\), the prime
positions were 0, 1, 2. The other five masks vanished. Each prime
mask had full rank with the original ordering, the cubic permutation
\((x+3)^3+1\) and an independent shuffle. This gave **39,936**
nonconstant frequencies. The cubic maps are permutations at these
primes since each prime is two modulo three.

For a separate test with primes 257 and 769 the replay constructed
the entire 197,633-term signal. Its average was two and its shift
rank was 1,025, both before and after shuffling. Another 536 reduced
tests with four-point supports checked the actual boxes, dilations
and polynomial ranks. The replay used 0.878 single-thread CPU
seconds after imports.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_orbit_sum.py
~~~
