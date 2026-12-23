# An exact cyclic return and the degree needed to see it

The [10,188,143 screened candidates](grid_return_blocks.md) admit a
single return count in a cyclic polynomial. Each prime gives one
constant path. Mixed paths contribute zero by a positivity argument.
On 11 small inputs the three-step version took **1.176 ms** including
decoding versus **0.216 ms** for direct Proth tests. Constructing the
step still requires a long modular power. [Replay](grid_return_near.py)

## One coefficient

Let \(A=2^m,\ m=332192810,\ H=2^{360}-1,\ U=H/27,\ E=AH/2\).
All the labels \(n_i=1+A d_i\) have distinct \(d_i\mid U\).
Let L be the lcm of any nonempty selection of labels. Use integer
polynomials modulo \(Y^L-1\) and write \(\tau\) for the constant
coefficient after cyclic reduction. Set
\[
 F_b=\sum_i Y^{bL/n_i},\qquad W=\sum_i w_iY^{L/n_i}.
\]
All \(w_i=1\) gives a count. Alternatively use the
[weights for the prime positions](grid_return_blocks.md#encoding-the-positions).

For every \(b\) coprime to L and positive K with \(KU^2<A\),
\[
 \boxed{\displaystyle
       \tau(W F_b^K)=\sum_{i:\ n_i\mid bK+1}w_i.}
\]
In particular put \(K=3^t,\ b=3^{E-t}\). The right side sums exactly
the prime labels by the [sign test](grid_return_blocks.md#the-sign-test).
The bound holds through **\(t=209589879\)**. Subtracting t from E
has a negligible effect on its binary length.

### Why every returning path is constant

Suppose a contributing monomial picks label j from W and picks label i
exactly \(k_i\) times from the other K factors. Then
\(1/n_j+b\sum_i k_i/n_i\) is an integer. Multiplication by \(n_j\)
gives \(n_j\sum_i k_i/n_i\) integral, since its denominator divides L
and \(\gcd(b,L)=1\). Write \(u_i=U/d_i\) and \(x=AU\). As
\(n_i=(x+u_i)/u_i\), the quantity
\[
 S=u_j n_j\sum_i k_i/n_i-\sum_i k_i u_i
  =\sum_i\frac{k_i u_i(u_j-u_i)}{x+u_i}
\]
is an integer of magnitude at most \(KU/A<1\). Thus \(S=0\).
Multiplying by x and rearranging gives
\[
 T=\sum_i k_i u_i(u_j-u_i)
  =\sum_i\frac{k_i u_i^2(u_j-u_i)}{x+u_i}.
\]
This second integer has magnitude at most \(KU^2/A<1\).
Consequently
\[
 0=(x+u_j)S-T=\sum_i\frac{k_i u_i(u_j-u_i)^2}{x+u_i}.
\]
Positivity forces \(i=j\) whenever \(k_i>0\). That constant path
has coefficient one and returns precisely for \(n_j\mid bK+1\).

### Reading an ordinary power

The same result follows modulo \(3^{t+1}\) by taking
\(\tau(W F_1^{3^E})\). Indeed
\(F_1^{3^{E-t}}\equiv F_b\bmod3\) by Frobenius. Each of t cubings
gains a factor of three in the congruence. Already \(t=79\) covers
the 127-bit locator. The modulus matters. For labels 17 and 113
at \(e=56\), a dense cyclic polynomial calculation of \(F_1^{3^e}\)
gave the correct two indicators modulo \(3^7\), with both changing
modulo \(3^8\). The small pair falls outside the size condition for
these larger t.

## Can the lower moments predict the answer?

Fix \(t=209589879,\ K=3^t,\ b=3^{E-t}\). Use all weights one and
consider \(z_k=\tau(W F_b^k)\) for \(0\le k\le K\). The initial
term is zero. Each label can contribute at just one index at most,
since \(bk=-1\bmod n_i\) and \(K<n_i\). Thus there are at most
\(N=10188143\) nonzero terms. If the grid contains a prime then
\(z_K>0\). Among the intervals ending at successive nonzero terms,
starting the first at index 0, some interval has length at least
\((K+1)/N\). It is all zeros except for its last term. A fixed
homogeneous linear recurrence valid from its order through K must
therefore have order at least
\[
                   (K+1)/N>2^{332192075}.
\]
This holds also modulo \(3^{15}>N\). It concerns a recurrence for
this finite prefix, even if tailored to the particular labels.

## A sharp test for mixed moments

Take instead \(t=104795164,\ K=3^t,\ b=3^{E-t}\). The smallest
remaining multiplier is 7, so \(K^2<7A<n_i\) for every label.
Suppose a power b is accessible only by asking for the cyclic constant
terms of scalar-coefficient polynomials in the individual monomials
\[
                  Y^{\pm L/n_i},\qquad Y^{\pm bL/n_i}.
\]
Each signed monomial counts as a degree-one variable. Even with
independent tags and adaptive questions, **total degree K** cannot
distinguish the actual b from a second power of three below. When
the grid contains a prime, the displayed return at degree \(K+1\)
distinguishes them.

Let P equal E times the lcm of the odd parts of the orders of 3 at
the composite labels, taking the empty lcm as one. At composites the
order's two-part divides \(2^{m-1}\). Otherwise some prime divisor
would be \(1\bmod 2^m\) and so would its cofactor, exceeding n by
the [size argument](grid_return_cycle.md). Therefore
\(b'=3^{E-t+P}\) agrees with b on every composite. At every prime p
it negates b, since \(P/E\) is odd and \(3^E=-1\bmod p\).

A prime label p is coprime to every other label because a shared
divisor divides the difference of their multipliers, below \(2^{353}\).
For a monomial to return, let h and k be its signed multiplicities
at p from the first and second families. Then \(h+bk=0\bmod p\)
at b, giving \(Kh-k=0\bmod p\). At \(b'\) the sign changes to plus.
With \(|h|+|k|\le K\), either integer has magnitude at most
\(K^2<p\). Either equality thus forces \(h=k=0\), since a nonzero
h would need at least K more factors. Once all prime contributions
cancel, the composites agree. This proves equality of every queried
coefficient. At degree \(K+1\), \(\tau(W F_{b'}^K)=0\), whereas
\(\tau(W F_b^K)\) counts the primes. This restriction applies to
the specified trace queries. An algorithm can use the given
exponent directly or access other coefficients.

## Independent checks

* Four small pairs were raised to the full power \(3^e\) in the
  cyclic ring modulo \(3^{25}\). The numbers of matching trits in
  their two indicator coefficients were 7 and 7, 8 and 7, 7 and 6,
  and 8 and 5.
* For the prime 114,689 and composite 16,385, take \(K=27\).
  All 441,729 signed multiplicity vectors of degree at most 28
  were checked directly. Exactly four distinguish the powers,
  each at degree 28.
* On the [11-label control](grid_return_blocks.md#replay-results),
  enumerating all nine-step multisets gave the integer
  5795657873783110070705421626967094. It decoded indices
  1, 2, 3 and 8, agreeing with FLINT. At half and twice E the
  coefficient was zero. The timings at the top are medians of eight
  groups of ten batches, alternating order. The three-step walk uses
  one common power modulo the lcm and includes all multiset checks.

At prize size the [lcm bound](grid_return_blocks.md#can-a-short-linear-recurrence-supply-the-coefficient)
already exceeds \(3.01\cdot10^{15}\) bits. The actual return is unknown.
An efficient way to extract a single coefficient would have to avoid
the full cyclic array and the measured long power.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_near.py
~~~
