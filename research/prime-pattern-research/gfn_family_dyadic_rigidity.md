# Candidate supply when every divisor prime must be 1 modulo 2²⁵

## Protocol before checking the auxiliary primes · December 23, 2026

Use the [same height envelope](gfn_family_eighth_stock.md) and
$N=2^n$. Demand that, outside finitely many odd primes, a root of
$C(X)^N+1$ modulo $p$ implies $p=1\bmod 2^{25}$. Take nonconstant
rational polynomials taking integer values at every integer.
For $d=2,4,8,16$ and $n=24-\log_2 d$, test whether $d+1$ distinct
integer inputs with positive radices of the prescribed height
force $C=A h^d$ with linear $h$ over the rationals. The degree
under test is $d$. This would restrict dense fibers at all four
exponents to a single pool of 46,399 odd candidates, counting
before screening. Also test quartic substitutions into the
current $4z^4$ twist at $n=21$.

For $e=1,2,\ldots,d/2$ in powers of two take auxiliary primes
$p=1+2^{n+1} e s$ with $1\le s<4096$ and $d/e\nmid s$.
With $D=d/e$ keep only $(D-1)\sqrt p < eN-2D$.
Prove that reduction forces a $2e$-th power up to scaling,
then compare the product of these primes with the bound
$(2e)^d d!\,(2dK)^d$ for cleared formal coefficients,
$K=2^{d+1}dH$. Here $H$ is the largest allowed integer input
height for the radix, from $C^8\le\mathrm{HIGH}^d$.
Count the primes dividing the scaled leading coefficient only
if the reciprocal polynomial argument works. Also report the
product margin when dropping any such primes at a cost of $K$.
Predict sufficient products for degrees 2, 4 and 8. The
degree-16 initial product could fail. Report all stages.

Independently compare direct trial division with Proth
certificates for every retained prime, check the exact integer
height and interpolation bounds, and test the formal-root
criterion on perfect powers and controlled perturbations.
For the quartic substitution take $H=640080325293$ and
primes of the degree-eight $e=4$ step. Use an independent
count of distinct candidate representatives at the endpoints.
Compute upper bounds on a 2,675-column grid with one restricted
degree. A bound on one map or a finite union of fibers
does not bound a collection of arbitrary unrelated sparse maps.
Use one low-priority CPU thread. No candidate tests or device cost.

### First audit and correction before the second pass

Ten of eleven product checks passed. At degree 16 the initial
step passed with 203 primes, but the final step had a 5,040-bit
product against a 5,609-bit bound. The first run stopped at that
assertion before counting the pool. It took 1.00 CPU second.
Keep every original prime, bound and result. Use the stronger
inductive hypothesis at each later step. If the normalized
polynomial is already an $e$-th power, its monic root has degree
$D=d/e$. Only through order $D$ of the next formal root is
needed to prove that this monic root is a square. Replace
the exponent $d$ on $2dK$ alone by $D$. Require positive
margins even after discarding all divisors of the leading
coefficient. Check perturbations of the degree-$D$ root itself,
raise back to the $e$-th power and compare the decisive term.
Recount the three distinct successful prime sets and the
initial degree-16 set independently by sieving the indices.

## Result

Across the four exponents, **all degree-$d$ maps with at least
$d+1$ distinct bounded integer inputs draw from the same 46,399
odd candidates**. Each map is a linear polynomial raised to the
$d$-th power times a constant. This resolves the nonsymmetric
cases in the [earlier stock bound](gfn_family_eighth_stock.md#limits-and-reproduction)
and covers rational polynomials taking integer values at every
integer. Quartic substitutions into the $4z^4$ twist also fail
under the five-input condition below.

| $n$ | $d$ | Inputs needed per nonconstant map | Grid ceiling including sparse columns |
| ---: | ---: | ---: | ---: |
| 23 | 2 | 3 | 51,749 |
| 22 | 4 | 5 | 57,099 |
| 21 | 8 | 9 | 67,799 |
| 20 | 16 | 17 | 89,199 |

A grid here has 2,675 columns. Each fixes the second parameter,
leaving an integer-valued polynomial of degree at most $d$ in
the first. Require the universal progression on each contributing
nonconstant column. Requiring it for all even outputs of the
formula at all integer arguments suffices by the Chinese remainder
theorem. Each sparse or constant column adds at most $d$ distinct
candidates. A complete rectangle with more than $d$ in-range
inputs in every column and no constant columns uses only the
common pool. The degree in the second parameter is unrestricted.

The largest ceiling is under 6% of the
[1,550,678 primary jobs](gfn_family_four_step_margin.md) at that
fixed quota. These are counts before screening. They assign
no prime rate. A rule imposed only on the selected finite grid,
or an unrestricted union of sparse maps, needs separate analysis.

### Field and finite-prime steps

Write $\zeta_j$ for compatible primitive $2^j$-th roots of
unity and $E=\mathbf Q(\zeta_{25})$. The
[Chebotarev argument](gfn_family_eighth_stock.md#the-field-forced-by-a-universal-progression)
gives $E\subseteq\mathbf Q(\alpha)$ for every root $\alpha$ of
$C^N+1$, even with finitely many exceptions in the progression.
Every irreducible factor has degree divisible by $2^{24}$.
Thus every positive degree of $C$ is divisible by $d=2^{24}/N$.
At degree $d$ there is one irreducible factor and
$\mathbf Q(\alpha)=E$. For any odd $p$ outside $1\bmod 2^{25}$
there cannot be a root even in $\mathbf Q_p$. Such a root
would embed $E$ there, whereas reduction injects prime-to-$p$
roots of unity into $\mathbf F_p^\times$.

Induct for $e=1,2,4,\ldots,d/2$. Suppose $C=A h^e$ over the
rationals with leading coefficient $A$ and monic $h$ of degree
$D=d/e$. Start with $h=C/A$. At later steps $A>0$ because
some value is positive. Choose $\alpha$ with
$C(\alpha)=\zeta_{n+1}$. Then
$\zeta_{n+1+\log_2 e}/h(\alpha)$ is an $e$-th root of $A$
in $E$. All choices differ by roots of unity in $E$. The
positive real root $b$ thus lies in $E$. Its real subfield
$\mathbf Q(b)$ is Galois over $\mathbf Q$ since $E$ is
abelian. The only possible real conjugates are $b$ and $-b$.
Hence $b^2$ is rational, and $b$ is rational or a rational
multiple of $\sqrt2$ by the unique real quadratic subfield of
$E$. Thus $A$ has an $e$-th root locally at every auxiliary
prime where $A$ is a unit, since $p=1\bmod8$. For $e=1$
use $b=A$ directly.

At a retained prime $p\nmid d!A$, both $C$ and $h$ are
$p$-integral by the normalization below. Suppose $h$ is
nonsquare modulo $p$. It cannot be a constant times an $r$-th
power over the algebraic closure for any $r>1$ dividing $2s$.
Indeed $r$ would divide the power of two $D$, and a monic
square over the algebraic closure is already a square over
the ground field.

Elements of order $2eN$ form one coset of the subgroup of
size $eN$, of index $2s$ in $\mathbf F_p^\times$. Count
$x$ for which $bh(x)$ belongs to that coset. Expand its
indicator as the average of the $2s$ multiplicative characters
trivial on the subgroup, evaluated on the argument divided by
a coset representative. Extend every character by zero at
zero. The trivial character contributes at least $p-D$ before
division. The multiplicative-character Weil bound (Lidl and
Niederreiter, *Finite Fields*, Theorem 5.41) bounds each
nontrivial sum by $(D-1)\sqrt p$ under the nonpower condition
just checked. The count is at least

$$
\frac{p-D-(2s-1)(D-1)\sqrt p}{2s}
\ \ge\ eN-D-(D-1)\sqrt p > D.
$$

Each such $x$ is a root of $C^N+1$. At most $D-1$ are critical
since $h'$ is nonzero and $h(x)\ne0$. Hensel's lemma lifts a
simple root to $\mathbf Q_p$, contradicting the field obstruction.
So $h$ is a square modulo every retained prime away from the
leading coefficient. This works even if the auxiliary prime
was on the original finite exception list.

### Turning congruences into identities

Take $d+1$ distinct bounded inputs $x_0<\cdots<x_d$ and
$L=x_d-x_0$. Put $g(X)=d!C(x_0+X)$ and $a=d!A$.
All coefficients of $g$ are integers by the finite-difference
basis. For its coefficient of degree $d-j$, Lagrange
interpolation gives

$$
|g_{d-j}|\le \binom dj K L^{j-1},
\qquad K=2^{d+1}dH,\qquad 0\le j\le d.
$$

At node $i$ the denominator is at least $i!(d-i)!$ by the
integer gaps. One factor runs to an endpoint at distance
at least $L/2$, replacing a rank distance at most $d$. Thus
$i!(d-i)!L/(2d)$ is a lower bound. Each numerator coefficient
has magnitude at most $\binom dj L^j$ before multiplying by
the value $d!C(x_i)$. Summing gives the stated $K$.
In particular $|a|L\le K$. The monic integral polynomial

$$
G(X)=a^{d-1}g(X/a)=a^d C(x_0+X/a)/A
$$

has $|G_{d-j}|\le \binom dj K^j$ for $j\ge1$. Write
$f(z)=z^d G(1/z)$, which starts with 1. Since $G$ is
already a monic $e$-th power, $f$ is an $e$-th power of a
polynomial of degree at most $D$, normalized at zero.
This holds even when reversal lowers the degree. The monic
rational polynomial whose $e$-th power is $G$ is integral by
Gauss's lemma. Undoing the change of variables at $p\nmid a$
preserves $p$-integrality.

Set $t=2e$ and let $c_j=[z^j] f^{1/t}$ using the formal
series with constant term 1. By binomial expansion,
$t^d d! c_j$ is an integer through degree $d$. For $j\ge1$,
$|c_j|\le (2dK)^j$ since each coefficient of $f-1$ at order
$i$ is bounded by $(dK)^i$, the absolute binomial weights
are at most 1 and $j$ has $2^{j-1}$ ordered positive compositions.
At every retained $p\nmid a$, the modular square condition on
$h$ makes $f$ a $t$-th power modulo $p$. Uniqueness of the
formal root starting at 1 forces $c_j=0\bmod p$ for
$D/2<j\le D$. The product of the discarded primes divides
$|a|\le K$. The audit proves that the full product exceeds

$$
K\, t^d d!\,(2dK)^D.
$$

These coefficients therefore vanish exactly over $\mathbf Q$.
The square of the truncation through $D/2$ now agrees with
$f^{1/e}$ through order $D$. Both are polynomials of degree at
most $D$, hence equal. Reverse and undo the scaling to deduce
that $C/A$ is a monic $2e$-th power. This proves the induction
without requiring any prime dividing $a$.

### Pooling exponents

Finally $C=A(X-r)^d$. Apply the same real-radical argument
with $e=d$. At a positive integral output the radix has form
$u^d$ or $2^{d/2}u^d$ for rational $u>0$. Integrality forces
$u$ integral, including at two. In the first form $u$ must be
even to give an odd target. Thus in both cases

$$
P=v^{2^{23}}+1,\qquad v=u^2\ \text{with even }u
\quad\text{or}\quad v=2u^2.
$$

The height envelope becomes $\mathrm{LOW}\le v^4\le\mathrm{HIGH}$.
The two families have disjoint valuations at two. Direct
enumeration gives 19,219 and 27,180 entries, agreeing with the
[earlier endpoint proof](gfn_family_eighth_stock.md#complete-classification-of-the-monomial-twists).
Both forms attain the progression since at a divisor prime
$C$ has order $2N$, two is a square and $C$ is a $d$-th power,
forcing $2dN=2^{25}$ to divide $p-1$.

### Quartic substitutions into the current twist

Set $n=21$, $C=4f^4$ with $f$ an integer-valued quartic
and $|f|\le U$ at five distinct integer inputs. For a prime from
the degree-eight $e=4$ step, $p=1+2^{24}s$ with odd $s$.
If $f$ is nonsquare up to scaling modulo $p$, apply the same
character count to $\sqrt2 f$ and elements of order $2^{24}$.
Here the degree is four, so the bound needed is
$3\sqrt p<2^{23}-8$, true since $p<2^{36}$.
The local contradiction applies at the primes outside the
scaled leading coefficient. The degree-four height audit
then gives $f=a h^2$ over $\mathbf Q$ with $h$ monic quadratic,
where $a$ now denotes the leading coefficient of $f$.

Put $m=4N$, $\beta=\zeta_{24}/\sqrt2$ and
$K_0=\mathbf Q(\beta)=\mathbf Q(\zeta_{24})$ since
$2\beta^2=\zeta_{23}$. Choose $s_0^2=\beta/a$.
If $s_0\in E$, then $(s_0/\zeta_{25})^2=1/(a\sqrt2)$.
Multiplying the ratio by $i$ if $a<0$ gives a real element in
$E$ with rational fourth power and irrational square. This
contradicts the real-radical argument. Hence $K_0(s_0)$ and
$E=K_0(\sqrt{\zeta_{24}})$ are distinct quadratic extensions.
For a solution of $h(\alpha)=s_0$ we have $C(\alpha)=\zeta_{22}$,
so $\mathbf Q(\alpha)$ contains both fields. Its degree over
$K_0(s_0)$ is at most two and thus it is their compositum.

If $\Delta$ is the discriminant of $h$, it follows that
$\Delta+4s_0$ is $\zeta_{24}$ times a square in $K_0(s_0)$.
Its relative norm $\Delta^2-16\beta/a$ must be a square in
$K_0$. For $\Delta=0$ this would make $\beta/a$ a square
since $-16=(4i)^2$. Otherwise the absolute norm, using the
minimal polynomial $X^m+2^{-m/2}$ of $\beta$, is

$$
\Delta^{2m}+2^{7m/2}a^{-m}
=(\Delta^{m/2})^4+(2^{7m/8}a^{-m/4})^4.
$$

Fermat's theorem on the sum of two nonzero fourth powers
excludes a square after clearing denominators. This rules out
quartic substitutions subject to the five-input condition.
Together with the [quadratic obstruction](gfn_family_eighth_stock.md#quadratic-changes-to-the-fourth-power-construction)
and degree divisibility, every nonconstant substitution of
degree at most four fails once it has five bounded inputs.

### Exact checks

The [arithmetic audit](gfn_family_dyadic_rigidity.py) compares
trial division with a sieve on $s$. It additionally certifies
every prime by a Proth witness no larger than 29. Since the
power of two in $p-1$ exceeds $\sqrt p$, a residue of $-1$ at
exponent $(p-1)/2$ forces every prime divisor to exceed
$\sqrt p$. Each set below depends only on $D$.

| $D$ | Primes | Product bits | Maximum witness |
| ---: | ---: | ---: | ---: |
| 2 | 146 | 5,040 | 29 |
| 4 | 243 | 8,171 | 29 |
| 8 | 302 | 9,828 | 23 |
| 16 | 203 | 6,209 | 23 |

The last column below is the floor of the base-two logarithm
of the product divided by the full bound including $K$. Lists
run in order of increasing $e$. The quartic substitution uses
the first prime set with its own degree-four height bound.

| Degree | Bits of $t^d d!(2dK)^D$ | Spare bits after dropping primes dividing the leading coefficient |
| ---: | --- | --- |
| 2 | 95 | 4,901 |
| 4 | 367, 192 | 7,717, 4,761 |
| 8 | 1,423, 731, 390 | 8,234, 7,269, 4,479 |
| 16 | 5,561, 2,827, 1,468, 796 | 309, 6,662, 6,364, 3,904 |
| Quartic substitution | 206 | 4,787 |

An independent FLINT primality and GMP root calculation reproduced
all eleven bounds, both pool counts and all four grid ceilings.
It took 0.10 CPU seconds. The corrected standard-library audit
used 0.51 CPU seconds, 0.54 elapsed seconds, 28,360,704 peak
bytes and rejected 74 direct and 28 inductive perturbations.
The finite checks cover the constants and formal-series controls.
The argument above supplies the polynomial identities.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_dyadic_rigidity.py
~~~
