# Direct terminal signs on the prime grid

The [first raw parity](grid_section_unit.md) equals a single product
of cyclotomic values modulo three. Its primitive factors carry the
information. Trying to replace them with shared Jacobi translations,
short binomials or small finite-ring evaluations encounters an exact
ambiguity. For **every** set of labels at the current scale there is
a larger common exponent where all inputs are composite, every raw
bit is zero and the listed observations agree.

At each of three fixed exponents, reduced experiments found two
equal-sized groups with opposite parities and identical products
of thousands of translation signs. [Single-thread replay](grid_translate_sign.py)

## Terminal product

For \(n=17\bmod24\), write \(b(n)=\tau(n)/2\bmod2\). Then
\[
  (-1)^{b(n)}
    \equiv R(n)=\prod_{d^2\mid n}\Phi_{n/d^2}(1)
    =\prod_{v\mid n}(n/v)^{\lambda(v)}
       \pmod3,\qquad \lambda(v)=(-1)^{\Omega(v)} .
\]
The two products are equal as rational numbers. The first is integral.
Each \(n/d^2\) is still 17 modulo 24. The
[primitive value](proth_cm58wrapcyclonorm.md) is one except at prime
powers, where it equals their base prime. Those prime powers have odd
exponent and their bases are 2 modulo 3. The square-divisor identity
for \(b\) now gives the sign. For the second formula use the Möbius
product for each cyclotomic polynomial and collect terms. The
exponent at \(n/v\) is \(\sum_{d^2\mid v}\mu(v/d^2)=\lambda(v)\).

For \(N_u=1+B(3u+1)\), \(B=2^m\) with \(m\ge4\) even and \(3u+1<B\),
proper prime powers are excluded. The unit-sign product over a set
is simply \(\prod_u\Phi_{N_u}(1)\bmod3\). The raw sign uses
\(\prod_u R(N_u)\bmod3\). Both avoid forming the periodic streams.
The expensive step is still extracting primitive factors or divisors.

## A common exponent with all bits zero

Take any finite nonempty set of these labels, \(m\ge4\). Put
\[
 X=\max_u N_u,\quad L=\operatorname{lcm}(1,\ldots,X),\quad
 m'=m+L^2,\quad B'=2^{m'},\quad N'_u=1+B'(3u+1).
\]
The exponent is symbolic. For every odd \(h\le X\), both \(h\)
and \(\varphi(h)\) divide \(L\), so \(\varphi(h^2)\mid L^2\).
Thus \(B'=B\bmod h^2\). Also \(B'=B\bmod h\) for every \(h\le B\),
using the power of two and the odd part separately.

For \(n=N_u\), this gives \(N'_u=nC\) with \(C=1\bmod n\) and
\(C>1\). In particular the factors are coprime. The first is
nonsquare modulo three. The second is also nonsquare. Otherwise
\(C=x^2\) would yield
\[
             n x^2-(n-1)y^2=1,\qquad y=2^{L^2/2}.
\]
Every positive solution of this Pell equation has odd \(y\). Indeed
if \(y>1\) then \(x<y\), so
\(n=(y^2-1)/(y^2-x^2)\le(y^2-1)/(2y-1)<y\). Set
\[
 x'=(2n-1)x-2(n-1)y,\qquad y'=(2n-1)y-2nx .
\]
This preserves the equation and the parity of \(y\).
The first coordinate is positive since \(x/y>\sqrt{(n-1)/n}>
2(n-1)/(2n-1)\). For the second,
\((2n-1)^2 y^2-4n^2x^2=y^2-4n>0\) because \(y>n\ge5\).
Also \(x/y>(n-1)/n\), giving \(y'<y\). Descent ends at \(y=1\).
The proposed \(y\) is even, a contradiction.

Both \(n,C\) have even divisor counts, hence \(4\mid\tau(nC)\).
Every \(N'_u\) is composite and contributes zero to both questions.

## Which terminal probes agree

The following data are identical at both exponents, including any
adaptive combinations using just these data and the labels.

* **Translations.** For any shift \(t\),
  \[
      \left(\frac{N_{u+t}}{N_u}\right)
        =-\left(\frac{t}{N_u}\right).
  \]
  This uses \(N_{u+t}-N_u=3Bt\) and \(N_u=17\bmod24\).
  For each odd prime \(q\le X\), quadratic reciprocity makes
  \((q/N_u)=(N_u/q)\), including the zero case. Hence all the
  signs agree whenever every prime dividing \(t\) is at most \(X\).
  Shift zero gives zero on both. Products over arbitrary subsets
  agree as well.

* **Polynomial Jacobi numerators.** Put \(k=3u+1\). For an integer
  polynomial \(F\) of degree at most \(D\), set \(A=k^D F(-1/k)\).
  Modulo \(N_u\), \(k^D F(B)=A\), and \((k/N_u)=1\) since
  \(kB=-1\bmod N_u\). The Jacobi sign of \(F(B)\) therefore agrees
  with that of \(F(B')\) at the lifted label if \(A=0\) or every
  prime factor of \(A\) is at most \(X\). At the actual \(m=332192806\),
  \(k<2^{25}\), this includes all \(D\le13,000,000\) and coefficient
  magnitudes at most \(2^{7000000}\).
  The bound \((D+1)2^{7000000} k^D<B\) leaves room to replace \(F\)
  by \(F-j\) for \(0\le j<2^{34}\). On the 232,138 ordinary labels
  every denominator through that cutoff is a unit. Thus the Jacobi
  signs of \(\binom{F(B)}r\) agree for \(0\le r\le2^{34}\),
  by multiplying the individual factors and dividing by \(r!\).

* **Binomial residues.** For \(r,h\le2^{m/2}\), the values of
  \(\binom{F(B)}r\bmod h\) agree for any fixed integer polynomial \(F\).
  Put \(a=F(B')-F(B)\). For \(1\le j\le r\) we have \(jh\le B\)
  and \(jh\mid a\), so \(\binom aj=(a/j)\binom{a-1}{j-1}=0\bmod h\).
  Apply Vandermonde convolution. This permits generalized integer
  binomials. The [shared large-modulus binomial test](proth_eta_binomial.md)
  uses a different modulus.

* **All-root evaluations.** Every fixed orbit on at most \(B\) states
  has the same state at \(N_u\) and \(N'_u\). Both indices exceed
  the preperiod and their difference is divisible by the period.
  This includes \(1+z+\cdots+z^{N_u-1}\) in any fixed ring of
  cardinality at most \(B\), by iterating \(x\mapsto1+zx\) from zero.
  Folded geometric evaluations with a two-coordinate recurrence
  at index \((N_u-1)/2\) also agree if the state count is at most
  \(B/2\). The primitive factor can still change.

The lift rules out a positive certificate valid uniformly over these
exponents from the indicated observations alone. For example at
\(u=2,m=120\), \(1+7\cdot2^{120}\) is prime by Proth and FLINT,
while its lifted input has both bits zero. Exact dependence on the
exponent, a primitive-factor operation or probes outside these bounds
leave other methods open. This argument makes no prediction for
the true first parity at the prize exponent.

## Fixed-exponent terminal collisions

For each \(m\) below take the first 1,024 labels with all prime
factors above 8,192 in \(0\le u<8192\). Full factorization, FLINT
primality and the base-three Proth check agree on both bits throughout
these sets and the corresponding held-out sets.

A row at odd prime \(q\) contains the bits of the negative signs
of \((q/N_u)\). The row at three is all ones. The products of
translation signs over an arbitrary subset give precisely the
linear measurements spanned by these rows through the allowed
shift bound, including the subset parity via shift one.

Eliminate rows in increasing prime order until the vector of true
prime bits first belongs to their span. Immediately before this
insertion the replay constructs a vector orthogonal to all earlier
rows with odd dot product against the answer. Its weight is even.
Split its support in half. The two halves have identical measurements
and opposite terminal answers, so even a nonlinear function of all
those products cannot recover every subset parity. The replay
independently verifies the equalities by Jacobi symbols on the
two integer products. The listed first prime separates the pair.

| \(m\) | Labels per half | All shifts through | First prime spanning the answer | Primes in fit | Product bits |
|---:|---:|---:|---:|---:|---:|
| 32 | 262 | 8,160 | 8,161 | 517 | 5,831 |
| 40 | 250 | 8,178 | 8,179 | 519 | 5,872 |
| 48 | 257 | 8,166 | 8,167 | 525 | 5,948 |

Conversely the fitted product gives one Jacobi symbol per input
that is exact on the fitting set. It uses the supplied primality
answers for training. Apply it unchanged to the first 1,024 rough
labels in \(8192\le u<16384\) at that exponent.

| \(m\) | Predicted ones | Actual primes | Joint ones | Fit ms | Jacobi ms | Proth ms |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 514 | 487 | 257 | 33.872 | 0.276 | 0.418 |
| 40 | 508 | 438 | 232 | 33.391 | 0.282 | 0.469 |
| 48 | 508 | 366 | 176 | 33.622 | 0.408 | 0.617 |

The fitted products missed 626 of the 1,291 held-out primes.
Timings for the held-out blocks are medians of seven CPU runs,
with fitting and generation of the control answers excluded.

## Direct checks and cost

The replay checked the two products at 341 raw inputs, and 264
positive Pell solutions above the base case took 276 descent steps.
A literal lift of 17 and 65 used a shared increment of 53,040,
sufficient for both squared moduli and the reduced probes. Checks
covered 106 Jacobi signs including binomials, 270 geometric evaluations
and 30 binomial residues.

On 21 inputs \(1+256k,\ k=1,4,\ldots,61\) the raw bit was zero and
there were seven primes. Direct cyclotomic evaluation took median
0.913 ms for the raw product and 0.866 ms for the unit product.
The individual Proth checks together took 0.005 ms.
The full low-priority replay used 0.514 internal CPU seconds on
one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --offline --python 3.12 --with python-flint==0.9.0 --with numpy==2.5.5 python -B -u grid_translate_sign.py
~~~
