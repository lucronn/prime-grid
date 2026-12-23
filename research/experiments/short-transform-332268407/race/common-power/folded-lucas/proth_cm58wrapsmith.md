# Smith forms and a pooled zero-product test

The [diffusion norm](proth_cm58wrapkernel.md) vanishes exactly
when the zero-product kernel on nonzero residues is zero. An
integer index recovers this decision for a whole pool without
knowing the factors. A product tree and multipoint evaluation
reduce the list lengths to order \((\max_i n_i)^{1/4}\).
At the target size this construction still needs more than
\(2^{83\,048\,217}\) polynomial degrees and evaluation points
combined. [Replay](proth_cm58wrapsmith.py)

## Which invariants retain the signal?

For \(1\le L<n\), take the integer matrix
\[
 A_{xy}=[n\mid xy],\qquad 1\le x\le L,\quad 1\le y<n,
 \qquad S=\{d:d\mid n,\ 1<d\le L\}.
\]
Unit rows vanish and the other rows depend only on
\(\gcd(x,n)\in S\). For \(d,e\in S\), rows \(x=d\) and
columns \(y=n/e\) give the triangular minor \([e\mid d]\)
with determinant one. Thus the nonzero Smith invariants are
exactly \(|S|\) ones. The rank over every field is \(|S|\).
The rank at \(L=n-1\) is twice the rank at
\(\lfloor\sqrt n\rfloor\), less one if \(n\) is square.

The integer Gram matrix satisfies
\[
 (AA^\mathsf T)_{xz}=\gcd(x,z,n)-1,\qquad
 AA^\mathsf T=Z\operatorname{diag}(\varphi(d):d\in S)Z^\mathsf T,
 \quad Z_{xd}=[d\mid x].
\]
The first identity counts common nonzero annihilators and the
second expands the GCD by Euler's divisor sum. The rows \(x\in S\)
of \(Z\) form a unit triangular matrix. Integer row operations
therefore reduce \(Z\) to an identity block above zeros. Applying
the same change on both sides shows that the nonzero Smith
invariants of the Gram matrix are those of the displayed diagonal
matrix. Its image has index \(\prod_{d\in S}\varphi(d)\) in the
integer points of its rational span.

For odd \(n\) the index exceeds one precisely when \(S\ne\varnothing\).
But modulo two the Gram matrix vanishes. At \(L=n-1\) the
kernel is symmetric, so \(A^2=0\bmod2\). Its characteristic
polynomial is \(X^{n-1}\) and all positive power traces vanish
over this field. Recovering the binary rank would still detect
the signal.

## One integer index for a pool

For \(n_i=1+29s_i^2 2^m\) with \(m\) odd and positive, every
prime divisor has \((-58/p)=1\) because
\((58s_i2^{(m-1)/2})^2=-58\bmod n_i\).
Hence all divisors fall in the 56 unit classes
\(\mathcal A=\{1\le a<232:(-58/a)=1\}\) modulo 232.
Write \(P=\prod_i n_i\). Choose \(b,h\ge1\) with
\[
 \lfloor\sqrt{\max_i n_i}\rfloor\le L=232bh-1<\min_i n_i.
\]
Define
\[
 F(X)=\prod_{a\in\mathcal A}\prod_{j=0}^{b-1}(X+a+232j),
 \qquad G(X)=\prod_{k=0}^{h-1}(X-232bk).
\]
The resultant \(E=\operatorname{Res}(G,F)=\prod_k F(232bk)\)
is the product of all integers in the selected classes through
\(L\). Take the index
\[
 I=[\mathbb Z:P\mathbb Z+E\mathbb Z]=\gcd(P,E).
\]
If \(n_i\) is composite, a prime divisor at most \(L\) occurs
in \(E\). If \(n_i\) is prime, every factor in the product is
strictly smaller. Thus \(\gcd(I,n_i)=1\) exactly at the prime
labels. A full GCD here also certifies a composite, by the upper
limit on each individual factor. The test recovers whether the
rank vanishes. The value of \(I\) need not give the rank itself.

Compute \(F\) by a balanced product tree modulo \(P\), evaluate
at all centers and multiply the results modulo \(P\). Remainder
trees divide by monic polynomials, so differences of evaluation
points may be nonunits. With fast polynomial operations the
ring-operation count is quasi-linear in \(56b+h\). The modulus
itself can be very large. This is a version of the
[factorial blocking method](proth_eta_strassen.md) for the
allowed divisor classes.

For \(m=332192807\), all \(29s_i^2<2^{63}\). A common cutoff
\(2^{166096435}\) thus covers all square roots. For this cutoff
\[
      (56b+h)^2\ge 4\cdot56bh
       \ge (224/232)2^{166096435}>2^{2\cdot83048217}.
\]
Skipping the already sieved initial interval saves a negligible
part of this range. The very large exponent applies to this
rectangular construction.

## Checks

Exact integer Smith computations checked 68 kernels and their
Gram matrices on 34 odd moduli, at both prefix lengths. The full
binary characteristic polynomial agreed on every modulus.
The pooled runs used \(s=1,7,13,19\) at \(m=9\) and
\(s=61,67,\ldots,247\) for the three larger exponents.

| \(m\) | Labels | Square-root cutoff | Degree | Centers | Bits of \(P\) | Bits of \(I\) | Primes | Full GCDs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | 4 | 2,315 | 56 | 10 | 77 | 20 | 2 | 1 |
| 21 | 32 | 1,926,242 | 672 | 692 | 1,286 | 620 | 2 | 9 |
| 23 | 32 | 3,852,484 | 952 | 977 | 1,350 | 552 | 8 | 8 |
| 25 | 32 | 7,704,969 | 1,344 | 1,384 | 1,414 | 755 | 4 | 12 |

All 100 decisions agreed with FLINT primality checks. The first
pool also agreed with a direct integer resultant. Each larger pool
had nonunit center differences. One low-priority thread used
0.198 internal CPU seconds and 0.28 seconds elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_cm58wrapsmith.py
~~~
