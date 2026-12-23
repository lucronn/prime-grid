# One-bit Mersenne screening with odd powers

For a prime exponent p at least 5, write \(M=2^p-1\). A single parity
comparison rejects any composite M with probability at least **1/4** for
a pair of independent uniform units. Every prime passes. There is no
squarefreeness condition. The bit admits many different representations,
including an arbitrary choice of one element from every opposite pair.
A schedule of independent probes takes fewer than **3.292 probes in
expectation** per composite.

A supplied divisor \(q=30p+1\) allowed an exact 15-term evaluation on
38,422 prize-size composites. In the absence of a divisor, the direct
implementation still takes \((M-1)/(2p)\) inputs per candidate. Finding
a cheap aggregate using the freedom of representation is the open step.

[Low-bit identity for squares](principal_mersenne_seven_low.md) · [Odd-power replay](principal_mersenne_power_sign.py) · [Prize-size replay](principal_mersenne_power_sign_sieve.py) · [Separate two-sum test](principal_mersenne_cyclic_probe.md)

## The bit

Let \(b_m(u)\) denote the negative Jacobi bit, equal to 1 when
\((u/m)=-1\). Select a Boolean function L on residues with \(L(0)=0\)
and \(L(y)+L(-y)=1\) for all nonzero y. For example, take the leading
bit \(L(y)=[[y]_M>M/2]\). Define
\[
 P_w(y)=L(y)(1-L(wy)),\qquad
 B_t(U,V)=\bigoplus_{x=1}^{(M-1)/2}
 \left(P_{V^t}(x^{2t})\oplus P_{V^t}(U^t x^{2t})\right)
\]
for a positive odd t and units U and V. Then
\[
 \boxed{B_t(U,V)=\sum_{q^e\parallel M}
         \left\lceil\frac{e}{2t}\right\rceil b_q(U)b_q(V)\pmod2.}
\]
This formula works for any odd modulus greater than one. Its use below
is to test the Mersenne candidate. The left side uses no supplied divisors.

### Proof including repeated powers

Consider the multiplicity of a nonzero y as \(x^{2t}\bmod M\).
A zero component modulo \(q^e\) has \(q^{e-\lceil e/(2t)\rceil}\) roots,
an odd number. In a nonzero component its valuation must be
\(i=2th<e\). Write \(a=e-i\), let G be the units modulo \(q^a\) and
put \(g=\gcd(t,|G|)\). The unit part has to lie in \(G^{2t}\). Since G
is cyclic, the root multiplicity, when positive, is \(2gq^{i-h}\).
Here g is odd. Dividing the total multiplicity by two for opposite x
shows that only y with exactly one nonzero component can contribute
to the parity. The same argument holds with the multiplier \(U^t\).

Fix that component and write \(y=(M/q^a)k\) with \(k\in G\).
Its valid k form one coset of \(G^{2t}\). If \(b_q(U)=0\), the
second term selects exactly the same coset and cancels. Otherwise
the two cosets together form one coset of \(H=G^t\). The group H
contains \(-1\) since t is odd. Multiplication by \(V^t\) permutes
the opposite pairs in this coset.

Select the element with \(L(y)=1\) in each such pair. Their product
modulo \(q^a\), using the unit coordinates k, is invertible. After
multiplication by \(V^t\) the product is the same up to one sign per
flip. Thus the flip sign is
\[
 (V^t)^{|H|/2}
   = V^{(t/g)\varphi(q^a)/2}
   \equiv (V/q)\pmod q ,
\]
since \(t/g\) and \(q^{a-1}\) are odd. Each flipped pair contributes
one to the sum of P. This proves the formula after counting the
\(\lceil e/(2t)\rceil\) admissible valuations.

## Specialization to Mersenne numbers

Use \(t=p\). Every \(e<p\), hence all local weights become one.
In addition \(x^{2p}\) is invariant under multiplication of x by
any signed power of two. Every nonzero orbit has size \(2p\), since
the order of 2 on every nontrivial divisor is p and the order is odd.
The half interval contains p members per orbit, leaving precisely one
copy modulo two. The replay reuses the [rotation enumerator](principal_mersenne_triples.py).
The number of representatives exceeds \(2^{p-30}\) on the current list.

For a prime M the prediction is \(b_M(U)b_M(V)\). Let k count
distinct prime factors and let c have entries \(e\bmod2\). The discrepancy
as a bilinear form on local character vectors has matrix
\[
 D=I+cc^{\mathsf T}.
\]
The kernel is contained in the span of c, giving rank
\(R=k-(c^{\mathsf T}c\bmod2)\). A composite M has \(k\ge2\). Even powers
fail modulo eight, and for an odd higher power \(M=q^e\), the integer
\((q^e+1)/(q+1)>1\) would be an odd divisor of a power of two.

Independent uniform units yield independent uniform local sign vectors by
the Chinese remainder theorem. A draw from 1 through \(M-1\) with a
nontrivial gcd already rejects the candidate. The first vector gives a
nonzero row with probability \(1-2^{-R}\), then the second returns a one
with probability \(1/2\). Hence a pair rejects with probability
\((1-2^{-R})/2\). If all e are odd, \(R\ge2\) and the bound improves to
\(3/8\). If any e is even, the diagonal probe \(B_p(U,U)\) compared with
\(b_M(U)\) rejects with probability \(1/2\), by the nonzero linear
form with coefficients \(1+c_i\).

### Early stopping

Use a fresh independent draw for every trial. Run a pair, a diagonal,
128 more pairs, then 33 more diagonals, stopping at the first mismatch.
The all-odd case has pass probability at most \((5/8)^{129}\).
The case with even multiplicities has pass probability at most
\((3/4)^{129}2^{-34}\). Each bound multiplied by the previous list size
7,410,663 is less than \(2^{-64}\). These are bounds for an undetected
composite. A final candidate still requires a proof such as Lucas–Lehmer.

The expected probe count sums the probabilities of reaching each trial.
In the even-multiplicity case it is less than \(1+(3/4)(1+4/2)=3.25\).
In the all-odd case it is below
\(8/3+5/8+33(5/8)^{129}<3.292\). The replay checks the finite sums
with exact rational arithmetic. It also verifies all 119 nonzero
multiplicity-parity patterns in dimensions two through six.

Using the [baseline](../../broad-screen/cuda/summary.json) of 1,546,929
equal-odds candidates, reserving 26.111 days for one final test leaves
18.93 seconds per candidate for screening on one T4-equivalent device.
At the upper bound on expected probes this gives an illustrative budget
of **5.75 seconds per probe** before overhead. The reference estimate
already assumes deep sieving. The budget calculation excludes further
screening work and the cost of checking the final proof independently.

## Checks without a known divisor

- The direct calculation checked 3,456 combinations of modulus, power,
  unit pair and orientation. The leading bit, low bit and a pseudorandom
  choice from each opposite pair agreed. Controls include powers through
  \(7^7\) and examples with t sharing a prime with the modulus.
- At \(74431=7^4\cdot31\) the square version missed all 36 pairs.
  Both \(t=3\) and \(t=7\) rejected nine. The first witness was \((3,3)\).
- For prime exponents from 5 through 23 the orbit calculation checked 12
  fixed pairs per exponent. It rejected 8 pairs at \(p=11\) and 4 at
  \(p=23\), with zero rejections on the prime examples. At \(p=23\) the
  182,361 representatives cost roughly 15–17 ms for 12 pairs together,
  compared with roughly 0.9 microseconds for one Lucas–Lehmer test.
- A separate calculation using known small factorizations agreed with
  Lucas–Lehmer on the rank-zero prediction for every odd prime exponent
  through 127. The observed ranks were zero in 11 cases, two in 18 cases
  and four in one case.

The [affine phase bound](principal_mersenne_quarter_identity.md) limits
piecewise linear approximations to the earlier square criterion.
The new freedom to choose L could support other representations.

## Exact reduction using a supplied divisor

Start from the [previous list](principal_mersenne_quarter.md) in
\(335544235\le p\le500000000\). The next possible divisor \(q=30p+1\)
has to be \(7\bmod8\), forcing \(p\equiv1\bmod4\). The progression
sieve checked every decision, including discarded q values, against FLINT
primality. Of **575,619** eligible prime pairs, **38,422** had
\(2^p=1\bmod q\). All hits passed a Lucas trace check and a separate
power modulo \(q^2\) proving exact multiplicity one. This extends the
complete small-factor coverage to \(q<32p+1\).

Let \(R=M/q\) and choose \(U=1+cR\) with \(c=-2R^{-1}\bmod q\).
Only \(R\bmod q\) is needed and is available from the power modulo
\(q^2\). Then \(U\equiv-1\bmod q\) and \(U\equiv1\bmod R\).
Choose a small signed prime V with \((V/M)=1\) and \((V/q)=-1\).
Quadratic reciprocity computes the first sign from \(2^p\bmod |V|\).
Every hit admitted such a V with \(|V|\le67\).

Only the q component survives in the parity formula. The subgroup
\((\mathbf F_q^\times)^{2p}\) has size **15**. Let h generate it and
put \(y_j=R^{-1}h^j\bmod q\) for \(0\le j<15\). The other coset
selected by U is its negative. Taking the leading-bit orientation,
the entire calculation reduces to the parity of
\[
  \sum_{j=0}^{14}
    \left([y_j>q/2]\oplus[[V^p y_j]_q>q/2]\right).
\]
The predicted prime bit is zero and the measured parity was one on
all hits. At \(p=335545417,\ q=10066362511\), the replay found
\(c=8943192280,\ V=23\) and all 15 terms flipped. Independent full
orbit evaluations at \(p=11,23\) checked the same reduction with
respective divisors 23 and 47, where the subgroup has size one.

| Flips | 1 | 3 | 5 | 7 | 9 | 11 | 13 | 15 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Inputs | 27 | 876 | 6853 | 13904 | 10968 | 2832 | 297 | 2665 |

In the checksum replay the direct modular powers took 0.278 CPU
seconds. The 15-term evaluation after obtaining the factors took
another 1.307 CPU seconds. The full replay, including previous screens
and independent checks, used 10.75 user CPU seconds. All exclusions
come from ordinary divisibility. This calculation adds no measured
discovery speedup beyond the baseline sieve.

The sorted little-endian unsigned 32-bit exponent lists have these checksums.

| List | Count | SHA-256 |
|---|---:|---|
| Additional exclusions | 38,422 | 58cfad7eeada409ff38059b0b530a4c6d0638e9c969a4a36fe6e06d1486c7ffc |
| Remaining exponents | 7,372,241 | 4a2e5b56ab53e8b2fde18eff32d335219576f693ef17004e011c6509dafcabdb |

The remaining exponents sum to 3,078,183,512,357,539. Both scripts
run from this directory under Python 3.12 with assertions enabled.
The second command reconstructs and checks the prior list.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_power_sign.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_power_sign_sieve.py
~~~
