# Root conditions from the 24 selected factors

At a prime in the [pair grid](grid_affine_word_paircode.md), each
prime divisor of the base B and each \(1-B^r\) for \(0<r<262144\)
is a 262144th power modulo the label. The corresponding Jacobi
products equal one **even on composites**. Combining the generators
by multiplication and division either gives an automatic test or
requires at least **332,203,543 stages** in the model below.

## A necessary condition and a composite example

Write \(N=1+B^D\), \(B=2^k u\), \(D=2^{17}\), \(k=1453\),
\(m=2D\) and \(E=(N-1)/m\). Then
\[
  N\ \text{prime}\quad\Longrightarrow\quad g^E=1\bmod N
\]
for every generator \(g\) above. The proof works for any power of
two \(D\ge2\), odd positive u and \(k\ge\log_2 m+2\).

For \(B=32,D=2\) the label is \(1025=5^2\cdot41\).
The full check for \(g=2\) gives \(2^{256}=961\bmod1025\), rejecting
it. At \(q=5,41\), express \(2^{(q-1)/4}\bmod q\) as a power of B.
The exponents are 1 and 2 respectively. Their sum with multiplicity
is \(2\cdot1+2=0\bmod4\), giving a passing Jacobi product.

## Why the local answers cancel

Let \(\zeta\) have order m in \(K=\mathbb Q(\zeta)\) and put
\(\alpha=1-B\zeta^{-1}\). Its norm is \(1+B^D\). The quotient by
\((\alpha)\) is \(\mathbb Z/N\), via \(\zeta\mapsto B\), since
\(\Phi_m(X)=X^D+1\). Each rational prime \(q\mid N\) sees B of
exact order m. It splits completely in K and just one prime above
q divides \(\alpha\), with multiplicity \(v_q(N)\).

Take any \(\beta\in K^\times\) whose finite valuations vanish
outside the primes above B. This includes prime factors of B and
\(1-\zeta^r\) for \(0<r<m\), since the latter have power-of-two
norm. At every odd prime above B, \(\alpha\equiv1\) and Hensel's
lemma gives an mth root. Above two, \(\alpha\in1+2^k\mathcal O\).
The local logarithm divided by m belongs to \(4\mathcal O\), so
exponentiation gives an mth root there too.

Apply the Hilbert reciprocity product formula to \((\beta,\alpha)_m\).
At places above B the symbol is one by the local roots. All infinite
places are complex. At the remaining finite places away from
\(\alpha\), both arguments are units and the tame symbol is one.
For \(q\mid N\), write
\[
  \beta(B)^{(q-1)/m}=B^{j_q}\bmod q .
\]
The tame symbols over \(\alpha\) give
\(\sum_{q\mid N}v_q(N)j_q=0\bmod m\) up to a common sign.
This is the Jacobi product equality on every label. For prime N
the sum has just one term and forces the full power check.

## Cost of multiplicative cancellation

Allow free inputs from roots of unity in K, positive divisors of B
and every \(1-\zeta^r\) above. Combine them by binary products and
quotients, allowing all identities in K and free substitution
\(B=\zeta\) multiplicatively. The target is \(\beta^E\) in this
formal group for any product or quotient \(\beta\) of the generators.
This model covers cancelling powers across different chosen bits.
Additional modular relations and additions fall outside the bound.

Factoring the 48 selectable integers shows each has a prime appearing
once and absent from every other entry. Choose such a prime from a
selected entry. It is odd and hence unramified in K. At any prime
above it the normalized valuation v satisfies \(v(B)=1\).
Define \(\gamma(x)=x/B^{v(x)}\) and measure \(h(\gamma(x))\) by
the absolute logarithmic Weil height in bits. The map is
multiplicative, and substituting B for \(\zeta\) changes its output
only by a root of unity. Every input has projected height below
4096. For a divisor a of B, the projection is a or \(1/(B/a)\),
with \(\log_2 B<4096\). For \(1-\zeta^r\) the valuation is zero
and all conjugates have magnitude at most two. Each stage can at
most double the maximum height by subadditivity.

For \(y=\gamma(\beta)\), take the automorphism
\(\sigma_3(\zeta)=\zeta^3\). As \(3\nmid B\), y is integral at
all primes above three. Frobenius gives \(y^3-\sigma_3(y)=0\)
modulo three at all those primes. If the difference vanishes in K,
iteration gives \(y^{3^f}=y\) for f the order of \(\sigma_3\).
Then y is a root of unity, hence a power of \(\zeta\). After
substitution \(\beta\) becomes a power of B and \(m\mid E\)
ensures a pass at every label.

Otherwise, the reciprocal of the difference has height at least
\(\log_2 3\) from the places above three alone. Heights are invariant
under inversion and field automorphisms, giving
\[
  \log_2 3\le h(y^3-\sigma_3(y))\le4h(y)+1,\qquad h(y)>1/8.
\]
For an L-bit label \(E\ge2^{L-19}\). At depth t the output must
therefore satisfy
\[
  2^{t+12}\ \ge\ h(\gamma(\beta^E))=E h(y)>2^{L-22}.
\]
Thus \(t\ge L-33\), with \(L\ge332203576\) on the full grid.

## Reduced checks

The [replay](grid_affine_word_paircode_root.py) uses 229 small
labels and 384 labels from the four-pair grid. It evaluated 12,882
powers. All 34 FLINT primes passed every check. At least one power
rejected each of 579 composites. These counts establish no general
converse. Factoring the 50 labels up to 64 bits gave 398 local
products, all one, including 259 with nonzero local exponents.
That subset contained 35 composites. At full scale the replay
checks only the selectable entries, sizes and depth bound.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_paircode_root.py
~~~
