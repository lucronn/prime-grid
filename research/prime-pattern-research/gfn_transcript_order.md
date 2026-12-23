# Adaptive character observations at a fixed generalized Fermat prime

## Protocol · December 21, 2026

A necessary test might take the norm of a rational expression,
read a Jacobi or higher symbol, and choose the next calculation
from the answer. The [digit-window result](gfn_prefix_digits.md)
treats consecutive binomial observations. Here allow arbitrary
rational calculations that remain regular, including adaptive
questions at separated powers. Preserve the exact order of
the witness and selected later states in the same field.
Predict that every path consistent with ordinary multiplicative
identities is available while degree, projected data and
transcript information fit the character-sum bound.

A preliminary size and primality search selected the following
two cases before inspecting any transcript. Use \(p=B^L+1\),
\(B=2d,\ n=p-1,\ m=2^L\operatorname{rad}(d)\).
Take \(L=2,d=343\), then \(L=4,d=71\).
Require three to have exact order n. Enumerate every
\(x=3^{1+mj}\) for \(0\le j<n/m\). Record the quartic
code of \(A=(x^2-1)/(x+1)^2\), then the sign bit of
\(x-1\) for an even code or of \(x+1\) for an odd code.
Require all eight paths, the predicted counts within the
theorem's error and correct derived responses at the three
further expressions below. Use direct powers on the first
128 rows of each field for the rational formulas and order
checks. Include both the fixed neighbor branch of literal
three and the unrestricted coset.

As an additional diagnostic give the character of x at order
\(q^2\), where q is the only odd prime in d. Count joint
paths even where the large-field bound is insufficient.
Challenge preservation of order by dropping q from m and
by appending the bits that produce literal exponent q. Test
whether increasing m by q restores that order. Reject on a
single failed asserted identity or missing path within the
quantitative guarantee. These are exhaustive local controls
on necessary conditions, with no prime-frequency fit,
candidate exclusion or timing extrapolation.

## Which witness information is fixed?

Let \(p=1+B^L\) be an actual prime on the
[shift-four grid](gfn_shift_four.md),
\(n=p-1,\ B=2^s d,\ L=2^{23},\ 4\le s\le10\).
Use a generator u of the field's multiplicative group
to describe the argument. Write \(3=u^b\).
The full-side event of the [order test](gfn_order_remainders.md)
gives
\[
 h=\gcd(b,n)\mid W_*/\operatorname{rad}(d),\qquad
 W_*=\prod_{q\mid d}w_q,\qquad
 w_q=\min\{q^k:q^k\ge 2^{37}\}.
\]
Here q runs over primes and \(W_*\) includes the omitted
sides too. Three is a nonsquare since \(p\equiv17\bmod24\).
One can also condition on a retained-side pass alone
and assert the indicated valuations only at retained
primes. The exact-order assertion below uses all sides.

For \(m\mid n\) and nonzero a, consider the field elements
\[
 C=\{x:x^{n/m}=a^{n/m}\}=\{a t^m:t\in\mathbb F_p^\times\}.
\]
There are \(n/m\) elements, each with m preimages.
At \(a=3\), take \(m=2^{sL}W_*\). The entire dyadic
projection and all the specified odd projections agree
with those of three. The logarithm of x is \(b\bmod m\).
For every prime \(q\mid n\), the q-adic valuation of b
is strictly below that of m, so every x has **the same
exact order** as three. Even \(m=2^{24}W_*\) suffices
for order and the [known base orientation](gfn_rational_axis.md),
since b is odd. It grants fewer dyadic values.

This also works inside a calculation with the literal
multiplier three. At a saved entry of exponent e take
\(a=3^e\). For chosen later prefixes \(e_j=2^j e+c_j\)
including \(e_0=e\), use
\[
 m=\gcd\left(n,2^{sL}W_*\operatorname{lcm}_j e_j\right).
\]
Starting at x, the corresponding state is
\(z_j=3^{c_j}x^{2^j}\). Its logarithm differs from
\(b e_j\) by a multiple of m. At q the valuation of
m is at least
\(\min(v_q(n),1+v_q(b)+v_q(e_j))\).
Therefore \(\gcd(\log_u z_j,n)=\gcd(b e_j,n)\).
Every selected state has its original order, is an
\(e_j\)-th power, and agrees under the projection
to order m. This does not assert that all selected
states are powers of a *common* modified multiplier.
The suffix uses literal three. A large lcm can exhaust
the bound below.

## The possible replies at a single prime

A regular path fixes a list of nonzero rational functions
\(f_i(X)\in\mathbb F_p(X)\) and symbol orders
\(K_i\mid n\). Ask for the code of \(f_i(x)\) in
\(\mathbb Z/K_i\), meaning its multiplicative logarithm
modulo \(K_i\) or equivalently its \(n/K_i\)-th power
in the orientation given by u. The generator is only
a mathematical labeling convention. Include any prior
character constraints in this same list. Polynomial
norms in a fixed basis also qualify when the resulting
field-valued expressions are rational. Different paths
may use different functions, coefficients and orders.

A regular reply avoids zeros and poles of all queried
functions, failed denominators and roots of every
nonidentical equality probe on the path. Identical
equalities must take their forced branch. Let D count
the distinct **nonzero** roots and poles over the
algebraic closure, including the excluded guard roots.
Factor formally in the prime field
\[
 f_i(X)=\lambda_i X^{v_{i0}}\prod_P P(X)^{v_{iP}}
\]
with monic irreducible P different from X. Negative
powers are allowed. In \(G=\prod_i\mathbb Z/K_i\)
take the subgroup T generated by
\[
       (m v_{i0})_i,\qquad (v_{iP})_i\quad\text{for each P}.
\]
Set \(r=\log_2|T|\). The offset vector is the code of
\((\lambda_i a^{v_{i0}})_i\). The offset plus T is
the set of *formally compatible* replies. In particular
ordinary square or higher-power identities, leading
constants and the zero valuation may force signs. A
proposed branch must also satisfy the prior conditions
and the adaptive choice of questions. Formal compatibility
does not hold for every arbitrary string of answers.

**Claim.** Every actual regular reply belongs to that
coset. For each formally compatible vector the number
of distinct inputs in C giving that vector differs
from \(n/(m\,2^r)\) by at most
\[
                         D(\sqrt p+1).
\]
One applies the claim to the list fixed by the particular
path, with no union bound over trees. The conclusion
also gives a simultaneous conditional support test for
any prescribed prior symbols by keeping only vectors
matching them.

**Proof.** Substitute \(x=a t^m\). Evaluating the
displayed factorization gives containment. For the
count expand the indicators by the finite character
group of G, and put \(K=\operatorname{lcm}_i K_i\).
A mode with frequencies \(b_i\bmod K_i\) has exponents
\[
  d_0=m\sum_i b_i v_{i0}K/K_i,\qquad
  d_P=\sum_i b_i v_{iP}K/K_i .
\]
Modes annihilating T have all exponents zero modulo
K. They give exactly \(1/|T|\) times the regular
input count for a compatible reply. Removing irregular
inputs from C costs at most D in the count.

For every other mode reduce exponents to
\([0,K-1]\) and ignore a constant phase. On regular
inputs its sum uses the character of order K at
\[
 Q(t)=t^{[d_0]}\prod_P P(a t^m)^{[d_P]} .
\]
All nonzero pullback roots are simple before their
indicated powers and disjoint for distinct P, since
\(p\nmid m\) and the field is perfect. Thus Q is
not a K-th power up to a scalar. Apply the multiplicative
Weil bound for a character of order K evaluated on a
polynomial with v distinct roots over the algebraic
closure, giving at most \((v-1)\sqrt p\) in absolute
value over the complete field. If zero is a root it
already contributes zero and \(v\le mD+1\). Otherwise
\(v\le mD\) and deleting zero costs at most one.
After division by m the bound is \(D\sqrt p\).
Deleting the other excluded inputs costs at most D.
Averaging the Fourier modes proves the claim, since
the trivial modes have total weight \(1/|T|\) and
their individual count discrepancy is at most D.
The case T trivial follows directly by containment.

A single arbitrary equality probe has an exceptional
zero path whenever its rational expression has a root
in C. The claim concerns the paths avoiding those
exceptions. In particular it cannot dismiss the
identity \(x=3\) at the literal seed, or a procedure
using the exact integer value of an entry.

## Circuit budget

Allow free field-linear combinations and g binary
multiplications, squarings or divisions along the
chosen path. Store a common polynomial denominator
for the registers, initially one. At a multiplication
square the denominator and rescale the old numerators.
At a division by a register with numerator V, multiply
the common denominator and old numerators by V and
form the new numerator from the dividend numerator
times the old denominator. Every numerator and the
denominator have degree at most \(2^g\), including
differences used for equality queries. Include each
denominator failure in the guard count.

With at most \(2^{40}\) scalar observations and guards,
\(D\le2^{g+41}\). The physical lower bound
\(n>2^{332192806}\) gives \(n/\sqrt p>2^{166096402}\).
The base has at most nine distinct odd primes, because
\(3\nmid B,\ d<2^{36}\) and the product of the first
ten eligible odd primes exceeds \(2^{36}\).
Consequently \(W_*<2^{333}\operatorname{rad}(d)<2^{369}\).
A sufficient condition for positive count at \(a=3\)
and all the projected data is
\[
                     g+r\le166095990-sL .
\]
Indeed even \(2^{g+43}\sqrt p\) is then less
than \(n/(m\,2^r)\). The budget is **132,541,558**
at shift four and **82,209,910** at shift ten.
For just the orientation and odd phases the analogous
budget is **166,095,966**. For selected later states
subtract \(\log_2\gcd(n/(2^{sL}W_*),\operatorname{lcm}_j e_j)\)
from the full-projection budget.

This rules out a deterministic rejection justified
solely by impossibility of a *regular, formally
compatible* path on the stated witness family.
It grants the field and its exact integer shape.
The variation is in the input of the rational circuit.
A proof using the literal value three, an exceptional
algebraic equality, a prime-specific factorization
identity or data outside this circuit model needs
separate analysis. The theorem does not transfer an
empirical prime rate from random witnesses to the
fixed seed.

## Finite controls and price

The [checker](gfn_transcript_order.py) verifies primality
by trial division and verifies that three generates
each field. With \(a\) now denoting the quartic code of A,
the adaptive second bit b recovers the sign bit of
\(x-1\) as \(t=b\mathbin{\mathrm{xor}}(a\bmod2)\).
The quartic code of \(A(x-1)^2\), sign bit of \(x^2-1\)
and quartic code of \(x/(x-1)^2\) must respectively be
\(a+2t\bmod4,\ a\bmod2,\ 1-2t\bmod4\).
Only \(\pm1\) occur as nonzero roots or poles.
All eight formal paths are possible because the two
quartic codes of the linear factors are formally free.
Here \(D=2,\ 2^r=8\) per path and the lower bound is
positive at both primes.

| p | m | Inputs | Minimum / maximum among eight paths | Largest count error | Extended paths |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 470,597 | 28 | 16,807 | 2,019 / 2,152 | 81.875 | 56 / 56 |
| 406,586,897 | 1,136 | 357,911 | 44,515 / 44,907 | 223.875 | 568 / 568 |

Fixing both neighbor signs of literal three leaves
exactly two paths per field. The first gives
\((a,b)=(1,0),(3,0)\) with counts 2,152 and 2,128.
The second gives \((0,0),(2,0)\) with counts
44,669 and 44,515. The extension by the order-\(q^2\)
code is a finite observation outside the sufficient
bound. All extended cells occurred, with minimum
counts 261 and 565. The code uses \(1+mj\bmod q^2\)
and checks it by literal powers on the first 128
rows. Orders and projections at exponents 1, 2, 5,
11 were also checked directly on those rows.

Dropping q from m admitted a witness of order \(n/q\)
in each field. Appending the bits after the initial
one of q changes the logarithm from q to
\(q+2^{\lfloor\log_2 q\rfloor}mj\). It changed
the target order on 2,401 and 5,041 entries.
Restricting to j divisible by q, equivalent to
multiplying m by q, removed every order change.
The smaller coset is a real cost of that constraint.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --python 3.12 python -B -u gfn_transcript_order.py
~~~

The run used 1.03 CPU / 1.15 wall seconds on
one low-priority M4 thread, peak RSS 18,530,304
bytes. Two preliminary size and primality searches
used .28 CPU / .64 wall seconds, peak 27,115,520
bytes. There was no GPU use, cloud allocation,
training or full target test. The [matched campaign
estimate](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check)
remains 112,353.623 or 125,907.976 T4-years at
.500088250031 modeled odds, including screening,
retries, proof and independent replay. This obstruction
earns 0% time credit. A next test for a proposed
screen must identify which input beyond the specified
phases, ordinary power identities and side orders
forces a restriction at the literal seed.
