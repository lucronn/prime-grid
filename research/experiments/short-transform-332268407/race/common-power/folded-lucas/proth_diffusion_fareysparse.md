# How large a factor can a short shift expression reach?

For the [shifted GCD](proth_diffusion_fareyshift.md) there is a
ceiling on the size of every answer, including for untested shifts.
For the [norm point search](proth_diffusion_fareywhole.md), any
representation of an extra point by at most **eleven** shared
binary shifts with coefficient sum at most \(2^{47}\) must carry
the smaller divisor in its denominator. This holds for every label
in the actual pool. There is also a bound for hundreds of thousands
of terms when their shifts form an arithmetic progression.
[Arithmetic checks](proth_diffusion_fareysparse.py)

## A cutoff for all translated quadratic probes

Use \(M=2u+1=332\,192\,807,\ s=3073+6i,\ 0\le i<2^{26}\),
\(A=29s^2,\ n=1+A2^M\). Take any integer \(a\), \(0\le t\le M\)
and \(Q=(2^t+a)^2+58\). Choose \(H\) with
\(\log_2 A+\tfrac12\log_2(a^2+58)\le H<M/2\). Then
\[
          \log_2\gcd(n,Q)\le 2+2\sqrt{2MH}.                       \tag{1}
\]
Indeed, the lattice \((j,r)=(j,kM-jt)\) has determinant \(M\).
The diamond \(H|j|+|r|\le\sqrt{2MH}\) has area \(4M\), so
Minkowski gives a nonzero lattice point, using compactness at equality.
Since \(|r|<M\) we can orient it with \(j>0\) and \(0\le k\le j\).

In \(\mathbb Z[w]\), \(w^2=-58\), take
\(V=(-A)^k(w-a)^j2^{\max(r,0)}-2^{\max(-r,0)}\).
This vanishes under substitution \(w=2^t+a\) modulo the GCD.
It is nonzero as an algebraic integer. Otherwise taking norms
would give \(A^{2k}(a^2+58)^j2^{2r}=1\), impossible since
\(a^2+58\) has an odd factor greater than one. For odd \(a\)
it is odd, and for even \(a\) its valuation at two is one.
Thus the GCD divides a positive integer \(|V|^2\).
The triangle inequality gives \(\log_2|V|\le1+Hj+|r|\),
proving (1).

For a constructive search for this row, minimize \(Hj+|r|\)
over convergents to \(t/M\), including the exact fraction.
For any denominator \(j\) below the exact reduced denominator,
the last convergent of denominator at most \(j\) has at most
the same absolute residual by the best approximation of the
second kind. Larger denominators are dominated by the exact
fraction. Testing both neighboring relations permits the
[index calculation](proth_diffusion_fareyshift.md).
Thirty-five target exponents, including the endpoints, had
sampled short norms of at most 289,986 bits at \(a=1\).

### Consequence for discovery

Allow free access to every result in a row of this table.
The cutoff \(K\) is an unconditional upper bound with
\(\gcd(n,Q)<2^K\). The last column uses the conditional marginal
assumption of the [local sieve model](proth_diffusion_fareybudget.md).
It is an upper bound on the modeled probability that twelve
discovery tests find a prime.

| Allowed \(a\) | \(H\) | \(K\) | Success upper bound |
|---|---:|---:|---:|
| \(a=1\) | 66 | 418,808 | 3.354% |
| \(|a|\le2^{64}\) | 128 | 583,240 | 4.659% |
| \(|a|\le2^{14000}\) | 14,064 | 6,113,568 | 48.572% |

Here \(K=3+\lfloor\sqrt{8MH}\rfloor\). Even adaptive choices
of \(a,t\) in the stated family are covered when based on the
available local data. Every GCD is determined by the valuations
at primes through \(Y=2^K\). Give the selector all these data.
Assume each surviving label has conditional prime probability
at most \(1.125\cdot10^{-7}R(Y)\), with
\[
 R(Y)=\prod_{\substack{2^{17}<p\le Y\\(-58/p)=1}}\frac{p-1}{p-3}.
\]
Following the all-failure path, the union bound for the twelve
selected labels is \(12\cdot1.125\cdot10^{-7}R(Y)\).
The replay uses the prior explicit Mertens bound with 160-bit
interval arithmetic. The model can fail on the fixed sequence.
It covers decisions based on the GCD answers and local information.
Other information, including a new primality criterion using
the relation values themselves, would need a separate argument.

### Charging the set of possible prime factors

Add the second [local model assumption](proth_diffusion_fareybudget.md).
After all prime information through \(2^b\) is given, each fixed
larger prime in the smaller-divisor range has conditional incidence
probability at most \(2/(p-1)\) on each label. By (1) every prime
that can contribute to the table's GCDs is in this range.
A stronger ceiling then follows by counting all possible primes in
the probes, even granting all their factor lists.

For \(|a|\le2^B,\ 0\le B\le14\,000\), there are fewer than
\(2^{B+2}\) choices for \(a\) and fewer than \(2^{29}\) shifts.
Each \(Q\) has at most \(2M+3<2^{30}\) bits. Thus the whole
family can involve at most \(2^{B+61}\) distinct primes.
Give away information through \(b=B+128\) bits. The union
bound for a larger prime from this family hitting any of
\(2^{26}\) labels costs at most \(2^{-40}\). On the path
with every larger incidence absent and every final test failed,
the selected labels are fixed by the information through
\(2^b\) and the selector's coins. Their contribution has the
same upper bound \(12\cdot1.125\cdot10^{-7}R(2^b)\) as before.
The sum of these bounds allows any adaptive choice within this
fixed family.

| \(B\) | Free information through \(b\) bits | Success ceiling with both assumptions |
|---:|---:|---:|
| 0 | 128 | 0.003494% |
| 64 | 192 | 0.005044% |
| 14,000 | 14,128 | 0.143337% |

Even allowing \(2^{100}\) adaptive probe choices with
\(B=14\,000\), one can use \(b=192\) bits. Only the probes
actually requested on the all-miss path matter up to the first
larger incidence. They contain at most \(2^{130}\) prime factors,
so the extra term is at most \(2^{-35}\). Success under the two
assumptions is then below **0.005044%**. These estimates are
conditional comparisons for using the probes as GCD screens.
The unconditional size limit (1) does not rely on the model.

## A gap for arbitrary sparse shift expressions

Let \(\pi=1+2^u sw\), so \(n=\pi\bar\pi\). Substitution
\(w=58\cdot2^u s\bmod n\) identifies the quotient by \(\pi\)
with \(\mathbb Z/n\). Indeed \(\pi\) vanishes there, the map is
onto, and the two indices are equal. Write \(g(Z)\) for the
GCD of \(n\) with the image of \(Z\). Suppose
\[
 Z=\sum_{i=0}^{h-1} c_i 2^{t_i},\quad c_i\in\mathbb Z[w],\quad
 0=t_0\le t_i\le u,\qquad
 H=32+\log_2\sum_i |c_i| .
\]
Use complex absolute values. Assume at least one nonzero coefficient.
One can divide away a common power of two, a unit in the quotient.
Set \(R=(2^{h-1}H u^{h-1})^{1/h}\). For \(R<u\),
\[
               \boxed{g(Z)\le2^{2R}\quad\text{or}\quad g(Z)=n.} \tag{2}
\]

### Simultaneous approximation

Consider the lattice with coordinates \(J\) and
\(r_i=Jt_i-uk_i\) for \(1\le i<h\), of determinant \(u^{h-1}\).
Set \(r_0=k_0=0\). The body
\[
 H|J|+\max_i r_i-\min_i r_i\le R
\]
is convex and centrally symmetric. The unit spread ball on
the last \(h-1\) coordinates has volume \(h\). A minimum of
zero gives a unit cube. For each other possible minimum \(-v\)
integrate over \(0\le v\le1\), with each remaining free coordinate
in \([-v,1-v]\). Integrating over \(J\) now gives volume
\(2R^h/H=2^h u^{h-1}\). Minkowski yields a nonzero lattice point.
Since \(R<u\) it has \(J\ne0\). Choose \(J>0\). All
\(0\le k_i\le J\) follow from \(|r_i|<u\).

### A nonzero resultant is small

Form the polynomials over the ring
\[
       P(y)=\sum_i c_i2^{t_i}y^{k_i},\qquad
       B(y)=1+2^u s w y^J .
\]
If \(P=0\) then \(Z=0\), giving the second case of (2).
Otherwise take \(d=\deg P\) and discard any canceled groups.
Evaluation at \(y=1\) gives a common root of \(P,B\) modulo
\(g(Z)\) under the substitution for \(w\). Their resultant is
therefore zero in that quotient by the Bézout identity for
resultants. Put
\[
 E=2^{-ud-\min r_i}\operatorname{Res}(B,P).
\]
This is integral. To see this, choose \(z^J=-1/(2^u s w)\).
The resultant is \((2^u s w)^d\prod_{\zeta^J=1}P(\zeta z)\).
In the product, only terms with total degree \(Jv\) survive,
by invariance under changing \(z\) to any \(\zeta z\).
Moreover the coefficients of this product in the formal variable
\(z\) lie in the ring, since the polynomial is symmetric in the
roots of unity with integral coefficients. For individual surviving
monomials the same integrality follows by grouping terms with
the same multiplicities of the selected \(c_i\)'s before substituting
their values. The exponent of \(sw\) is \(d-v\ge0\), and that of
two after scaling is
\[
       \sum t_i-uv-\min r_i=\frac1J\sum r_i-\min r_i\ge0
\]
with sums over the \(J\) factors. Scaling by two preserves
vanishing in the odd quotient.

At every complex root of \(B\),
\(|2^{t_i}(\zeta z)^{k_i}|\le2^{r_i/J}\), since \(|sw|>1\).
Using \(d\le J\) and \(|sw|<2^{32}\), we get
\[
 |E|\le \left(2^{32}\sum_i|c_i|\right)^J
                      2^{\max r_i-\min r_i}\le2^R .
\]
Thus a nonzero \(E\) has positive integer norm at most \(2^{2R}\)
divisible by \(g(Z)\).

### A zero resultant forces a full multiple

Over \(K=\mathbb Q(w)\), the polynomial \(B\) is irreducible.
For a root of degree \(d'\le J\), take its norm from the root
field to \(K\), then take absolute field norms to the rationals
in the \(J\)-th power equation. This forces \(J\mid M d'\)
and \(J\mid (1+2\nu_{29}(s))d'\). Here
\(M=31\cdot10\,715\,897\) with both factors prime, and
\(1+2\nu_{29}(s)\in\{1,3,5,7,9,11\}\) since \(s<29^6\).
They are coprime, giving \(d'=J\). A zero resultant now forces
\(P=C B\), with \(C\) integral from the constant coefficient.
Then \(Z=C\pi\). All interior groups of equal \(k_i\) cancel.
This proves (2).

### What an extra point must encode

Take a [genuine extra point](proth_diffusion_fareywhole.md)
\(X^2+58y^2=n\). The two values \(g(X\pm wy)\) form a
proper factor pair because multiplying the images by \(2^u s\)
gives \(2^u s X\mp y\bmod n\). Let \(d\) be the smaller one.
The larger exceeds \(2^u\).

Suppose \(Z=D(X+wy)\) for a nonzero rational integer \(D\).
Conjugating the coefficients preserves the description bounds.
If \(R\le u/2\), use the sign giving the larger factor.
By (2) its scaled GCD has to be \(n\), which implies \(d\mid D\).
Thus a denominator already sharing a factor is necessary.
For \(D=1\) the description is impossible. In particular
a denominator smaller than the current sieve bound cannot work
on an unresolved label.

The condition \(R\le u/2\) is \(2^{2h-1}H\le u\). For eight,
nine, ten and eleven terms it permits \(\log_2\sum|c_i|\)
up to 5,036, 1,235, 284 and 47 respectively.

### Many regularly spaced shifts

Suppose the \(t_i\)'s lie in a box of shifts
\(\sum_{\ell=1}^b a_{i\ell} T_\ell\) with
\(0\le a_{i\ell}\le D_\ell\), all integral and \(D_\ell>0\).
Use differences from the term at the smallest exponent if there
is a common translation. Replace the lattice above with the
\(b+1\) coordinates \(J,\rho_\ell=JT_\ell-u k_\ell\).
The spread of the induced residuals is at most
\(\sum D_\ell|\rho_\ell|\). The weighted cross-polytope
\(H|J|+\sum D_\ell|\rho_\ell|\le u/2\) has volume
\(u^{b+1}/((b+1)!H\prod D_\ell)\), so the same conclusion
holds whenever
\[
              2^{b+1}(b+1)!\,H\prod D_\ell\le u .
\]
For coefficient sum at most \(2^{32}\), taking \(H=64\)
allows products of the step counts \(D_\ell\) up to 324,407,
54,067, 6,758, 675, 56 and 4 for ranks one through six.
In particular even a 324,408-term arithmetic progression is
covered, subject to the coefficient and exponent bounds.

## Controls

A block integer Sylvester determinant computes the norm of the
resultant directly for 432 inputs, with 110 nonunit GCDs and 108
vanishing resultants from known multiples. Each vanishing result
had full GCD. Each nonvanishing norm after scaling was integral,
within the size bound and divisible by the direct GCD.
This checks the algebra at small sizes. The target conclusions
come from the proof and the exact parameter inequalities.

The final low-priority single-thread M4 replay took 0.0557 internal
CPU seconds, 0.46 elapsed and 52,576,256 peak resident bytes.
It includes the 35 large-exponent relation checks and the
interval estimates. Two initial assertion checks used the wrong
power of 29 for the endpoint and an insufficient rounding of the
square-root bound. Both checks were corrected before reporting.
Development runs were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareysparse.py
~~~
