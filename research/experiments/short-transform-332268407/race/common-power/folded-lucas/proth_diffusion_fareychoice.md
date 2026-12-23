# Can a special multiplier force extra splitting or a ready-made root?

Write \(u=166\,096\,403,\ M=2u+1=332\,192\,807\), and
\[
 F(X)=1+58\big(2^u f(X)\big)^2.
\]
The [original pool](proth_diffusion_fareypool.md) uses
\(f(X)=3073+6X\). Consider special choices such as powers,
primorial multiples or polynomials designed to supply a second
representation by a binary quadratic form.

* For integer polynomials of degree at most \(2^{20}\) with
  leading coefficient divisible by at most \(2^{64}\) in its
  dyadic part, **no second rational-function norm**
  \(F=U^2+D V^2\) exists for positive squarefree \(D\ne58\).
  There is also no rational function supplying a square root of
  \(-1\) identically modulo \(F\).
* For every \(f=X^d,\ 1\le d\le2^{20}\), the root field has
  maximal abelian subfield exactly \(\mathbb Q(\sqrt{-58})\).
  In each fixed reduced progression of primes the mean number
  of roots of \(F\bmod p\) is the same as for \(d=1\).
  This includes the exceptional-looking \(d=31\) dividing \(M\).
* After the [trial sieve through \(2^{20}\)](proth_diffusion_fareybelt.md),
  the normalized local prime-density gain from an affine stride
  within the pool is less than **1.00000191×**. Even allowing
  strides across the entire Proth multiplier range gives below
  **1.390×**. With the inverse-log size correction and multiplier
  at least the stride, the bound is **1.125×**.

The algebraic statements concern identities in a parameter.
The density bounds concern the stated Euler factors. Actual
prime counts in a short finite interval require additional
distribution information. [Replay](proth_diffusion_fareychoice.py)

## A local obstruction to a second norm

Let \(K=\mathbb Q(\sqrt{-58})\) and
\(\eta=1/(2^u\sqrt{-58})\). Over \(K\), the nonconstant factors
of \(F\) come from the coprime polynomials \(f-\eta,\ f+\eta\).
Take \(f\in\mathbb Z[X]\) of degree \(1\le d\le2^{20}\), with
leading coefficient \(c\ne0,\ v=\nu_2(c)\le64\). Write
\(a=\nu_2(d)\).

The degree and leading coefficient assumptions cover every integer
polynomial that takes \(d+1\) consecutive parameter values into
the original multiplier range \(0<s<2^{29}\). Indeed its \(d\)-th
forward difference gives
\(d!|c|\le2^{d-1}(2^{29}-1)\), by summing the positive and negative
binomial coefficients separately. This fails for \(d=16\) and
every larger \(d\). It implies \(v\le29\) for the remaining degrees.

**Local degree lemma.** Let \(b\) be any nonzero rational number
and \(E=K(\sqrt b)\). Every factor of \(f-\eta\) over \(E\)
has degree divisible by \(2^a\).

To prove this, complete at a place over two and normalize the
extended valuation by \(\nu(2)=1\). For a root \(\alpha\) of
\(f-\eta\),
\[
 \nu(\alpha)\le-(u+1/2)/d<-158.
\]
Otherwise every term of \(f(\alpha)\) would have valuation greater
than \(\nu(\eta)=-u-1/2\). Hence
\(f(\alpha)=c\alpha^d(1+e)\) with \(\nu(e)>94\), by dividing
each lower-degree term by the leading term. The local field
\(K_2(\alpha)\) contains a \(2^a\)-th root of \(1+e\) by Hensel
at one, since \(\nu(e)>2a\). Multiplying this root by
\(\alpha^{d/2^a}\) gives \(\gamma\) with
\[
                    \gamma^{2^a}=\eta/c .
\]

Use the integer-normalized valuation on \(K_2\), twice \(\nu\)
since \(-58\) has odd valuation. The right side has odd valuation
\(-M-2v\). Thus \(L=K_2(\gamma)\) is totally ramified of degree
\(2^a\), by the denominator of the valuation of \(\gamma\).
In the tower \(L_j=K_2(\gamma^{2^{a-j}})\), the indicated
generator at level \(j\) has odd integer-normalized valuation.
No rational number nonsquare in \(K_2\) can become a square
in this tower. If it first did at the next quadratic step,
its square class would equal that of the generator at the
previous step. Rational numbers have even valuation there,
contradicting the odd valuation. The assertion about square
classes follows directly by squaring \(x+y\sqrt z\) over the
previous field and using \(2xy=0\).

The completion \(E_w\) is either \(K_2\) or a quadratic extension
obtained by adjoining \(\sqrt b\). In the latter case
\([L E_w:L]=2\) by the preceding argument. In both cases
\([L E_w:E_w]=2^a\). The local root field \(E_w(\alpha)\)
contains \(L E_w\), giving the required divisibility on every
local irreducible factor, and therefore on global factors by
addition of degrees. This also works with \(-\eta\).

Now suppose \(b\) is nonsquare in \(K\), so that \(E/K\) is
quadratic. A factorization of \(f-\eta\) into two conjugate
polynomials over \(E\), up to a scalar, would require a factor
of degree \(d/2\). This is impossible by the lemma, including
the case of odd \(d\). In particular \(F\) cannot be a norm
from \(E(X)\) to \(K(X)\). Indeed in a norm every irreducible
factor over \(E\) fixed by conjugation (written monic) must have
even multiplicity, by adding its two valuations. Other factors
occur in conjugate pairs with equal multiplicity. Since \(f-\eta\)
is coprime to \(f+\eta\) and fixed by conjugation, these conditions
would partition the factors of \(f-\eta\) into conjugate halves.
This argument allows rational functions with denominators.

Taking \(b=-D\) proves the stated second-norm obstruction.
It also follows that no rational function with denominator
coprime to \(F\) can satisfy \(R^2=b\bmod F\). If it did, every
irreducible factor of \(f-\eta\) over \(K\) would have a root
field containing \(E\). Each would then split over \(E\) into
conjugate halves, by the degree formula, giving the same
contradiction. In particular \(b=-1\) is excluded. A formula
for a primitive root of unity of order divisible by four would
yield such a square root on taking a power. This constrains
attempts to supply the last few squarings of the
[Proth test](proth_diffusion_fareypool.md) through a polynomial
identity. Individual specialized integers can admit extra roots.

## When all abelian restrictions reduce to the original one

Under the preceding assumptions put \(g=\gcd(d,M+2v)\).
Either of the following conditions suffices for \(F\) to be
irreducible over the rationals and its root field to have
maximal abelian subfield \(K\).

1. \(g=1\).
2. \(29\nmid c\) and \(\gcd(g,7\cdot29)=1\).

Every root \(\alpha\) generates a field \(A\) containing \(K\),
since \(f(\alpha)=\pm\eta\). The leading-term argument above
gives the exact dyadic valuation
\[
                     \nu(\alpha)=-\frac{M+2v}{2d}.
\]
At every place over two the ramification index is therefore a
multiple of \(2d/g\). Under the first condition \([A:\mathbb Q]=2d\),
the full polynomial degree, and the field is totally ramified at
two. Under the second condition use the 29-adic valuation instead.
As \(\nu_{29}(\eta)=-1/2\), a root has negative valuation,
and the leading term alone dominates because \(29\nmid c\).
Thus \(\nu_{29}(\alpha)=-1/(2d)\), giving irreducibility and
total ramification at 29.

For clarity, in a cyclic extension of prime degree \(\ell\)
totally ramified over \(\mathbb Q_p\), either \(\ell=p\) or
\(\ell\mid p-1\). The action on a uniformizer \(\pi\) maps
\(\sigma\) to \(\sigma(\pi)/\pi\bmod\pi\) in
\(\mathbb F_p^\times\). If a nonidentity element lies in the
kernel, write \(\sigma(\pi)-\pi\) of valuation \(k\ge2\)
in integer normalization. The difference is nonzero because
the uniformizer generates the field. Iteration gives
\(\sigma^\ell(\pi)-\pi\equiv\ell(\sigma(\pi)-\pi)\bmod\pi^{k+1}\),
forcing \(\ell=p\). This proves the assertion.

Under condition 1 an odd prime degree cyclic subfield would be
totally ramified at two, impossible by the assertion. Under
condition 2 total ramification at 29 permits only \(\ell=7,29\)
of odd prime degree. Such a cyclic subfield would split completely
at two or be unramified and inert, since total ramification at two
is impossible. In the split case the sum of local degrees of
\(A\) above a single place of the subfield over two is \(2d/\ell\).
Each summand is a multiple of \(2d/g\), so \(\ell\mid g\).
In the inert case every residue degree at two is divisible by
\(\ell\), and each ramification index by \(2d/g\). Their products
sum to \(2d\), again forcing \(\ell\mid g\). Both contradict
condition 2.

The earlier quadratic obstruction gives uniqueness of the
quadratic subfield. Indeed a second quadratic field inside
\(A=\mathbb Q(\alpha)\) would give a rational polynomial in
\(\alpha\) squaring to a nonsquare in \(K\), hence a congruence
modulo the irreducible \(F\). Any larger abelian subfield
containing \(K\) must consequently have cyclic Galois group of
2-power order, by the structure of finite abelian groups. Its
quartic subfield would be cyclic with imaginary quadratic
subfield \(K\). This is impossible since complex conjugation
in a cyclic group of order four acts trivially on the unique
quadratic subfield. This proves the claim.

For \(f=X^d\), condition 2 always holds here since
\(\gcd(M,7\cdot29)=1\). Replacing \(X\) by \(1+6t\) preserves
the root field by an invertible rational affine change. The
same result holds for any nonconstant linear choice directly,
regardless of its leading coefficient, since its root field
is exactly \(K\).

## Prime progression consequence

For a positive fixed modulus \(m\), write \(C=\mathbb Q(\zeta_m)\).
Under either condition above, \(A\cap C=K\cap C\). Thus if
\(232\nmid m\) the intersection is rational, and otherwise it
is \(K\), using the conductor 232 of this quadratic field.
For any fixed reduced class \(r\bmod m\), the limiting average
of the number of roots of \(F\bmod p\) over primes \(p\equiv r\bmod m\)
is
\[
 \begin{cases}
  1,&232\nmid m,\\
  2,&232\mid m,\quad \chi(r)=1,\\
  0,&232\mid m,\quad \chi(r)=-1,
 \end{cases}
 \qquad \chi=(-232/\cdot).
\]
In particular every compatible class has infinitely many primes
admitting a parameter root. The result is asymptotic and gives
no bound for the first such prime.

To see this, take the normal closure of \(AC\), with Galois group
\(G\). By the Chebotarev density theorem the desired mean is the
mean number of fixed roots of elements of \(G\) inducing
\(\zeta_m\mapsto\zeta_m^r\). The excluded bad primes dividing the
discriminant, leading coefficient or modulus are finite. Each root
stabilizer has order \(|G|/(2d)\), with image
\({\rm Gal}(C/(A\cap C))\) by restriction. The intersection is the
same for every conjugate of \(A\). If the class automorphism is in
that image, the contribution summed over \(2d\) roots and divided
by \(|G|/\varphi(m)\) is \([A\cap C:\mathbb Q]\). Otherwise no
root is fixed. The average therefore matches the original
quadratic family even in residue classes. Also \(K\) contains
only the roots of unity \(1,-1\), so \(A\) cannot supply any
primitive root of order at least three as a rational function.

## A finite test for powers

In the size band \(2^{20}<p<2^{22}\), enumerate all primes
with \(\chi(p)=1\). For \(s=X^d\), put \(v=-58\cdot4^u\bmod p\)
and \(h=\gcd(2d,p-1)\). The root count \(\rho_d(p)\) equals
\(h\) if \(v^{(p-1)/h}=1\bmod p\), and zero otherwise,
by cyclicity of the multiplicative group. Compare the finite
Euler factors \(\prod_p(p-\rho_d(p))/(p-2)\) to \(d=1\).
Inert primes contribute ratio one. This calculation uses uniform
parameter residues and includes the earlier thin-prime subcollection
inside the band. It measures local factors for the polynomials.

| Power \(d\) | Split primes admitting a root | Total roots | Ratio, rounded |
|---:|---:|---:|---:|
| 1 | 106,878 | 213,756 | 1.000000 |
| 2 | 80,109 | 213,748 | 0.999924 |
| 3 | 71,105 | 213,162 | 1.000292 |
| 4 | 73,408 | 213,584 | 1.000027 |
| 8 | 71,779 | 213,992 | 0.999986 |
| 16 | 71,347 | 213,624 | 1.000087 |
| 31 | 103,443 | 214,686 | 0.999558 |

The replay tested every 2,048th split prime starting at the first
by computing the degree of \(\gcd(F,X^p-X)\) in the finite field.
All 371 checks agreed. For \(z=(2-\rho_d)/(p-2)\) it accumulates
\(z-z^2/2\) rounded down to 64 fractional bits, then allows
one rounding unit and \(|z|^3\) error per term. The latter
bounds the logarithmic tail because \(|z|<1/2\).
The number of supporting primes falls markedly for square
and higher powers while the number of excluded residues
stays close to that for the original family in this band.

## Strides and primorials under the actual size limit

For \(s=a+bt,\ b>0\) and \(p>2^{20}\) not dividing \(b\),
the affine map permutes residues, preserving root counts.
At \(p\mid b\) the polynomial is constant modulo \(p\). A zero
constant obstructs the entire progression. Otherwise a split
prime contributes ratio \(p/(p-2)\) and an inert prime contributes
one. These are exact ratios of normalized local factors. The
residual product has only finitely many nontrivial terms. The same
upper bounds hold when previously tested primes above the cutoff
are omitted.

A stride between two positive pool multipliers is below \(2^{29}\).
At most one of its prime divisors exceeds \(B=2^{20}\). Hence
the local ratio is at most \(B/(B-2)<1.00000191\).
In the [separate shared-unit model](proth_diffusion_fareybudget.md),
a prime dividing a single chosen \(s\) is avoided automatically.
Its relative survival gain against an otherwise eligible unit
is \((p-1)/(p-3)\) at a split prime. The same numerical bound
of 1.00000191 follows from \(p\ge B+1\). In particular a square
\(s\) in the original pool has every prime divisor below \(B\),
so this advantage is exactly one.

For wider families retain the Proth condition \(29s^2<2^M\).
Any stride between two such positive multipliers, and any single
multiplier, has binary logarithm \(x<166\,096\,402\). Both local
ratios above have log gain at most \(2/(p-3)\) per split prime.
View a prime as consuming \(\log_2 p\) bits of the product budget.
The replay uses the [certified split-prime bins](proth_diffusion_fareymix.md)
for \(2^{20}<p<2^{29}\). In bin \(j=\lfloor256\log_2 p\rfloor\)
charge only \(j/256\) bits per prime, and allow the gain from
the least odd integer in that bin. These gain-per-bit ratios
decrease with the bin. Taking fractional primes in that order
therefore gives an upper bound \(G(x)\) for the log gain.
The bins before \(2^{29}\) already exhaust the entire budget,
so larger primes have no effect on this upper estimate.
The replay gives \(\exp G(x)<1.389701485\).

If \(s\ge b\) for a progression, or when the product advantage
comes from \(s\) itself, \(\log_2 n\ge M+2x\) at the relevant
product length \(x\). Relative to any original label with
\(\log_2 n<M+63\), the inverse-log model therefore bounds the
combined gain by
\[
            \exp G(x)\frac{M+63}{M+2x}.
\]
Its logarithm is convex on each linear piece of \(G\), so
checking the endpoints suffices. The largest upper value is
below 1.124028948 at the relaxed endpoint \(9\,929\,175.3125\)
bits. An initial progression term \(s<b\) can instead use the
uncorrected bound. A favorable Euler product does not supply
a primality certificate or specify an optimal candidate.

The single-thread low-priority M4 replay took 0.5597 internal CPU
seconds for the bins and bounds and 0.3900 for the finite band.
Wall time was 1.22 seconds with 63,586,304 peak resident bytes.
Small pilot checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareychoice.py
~~~
