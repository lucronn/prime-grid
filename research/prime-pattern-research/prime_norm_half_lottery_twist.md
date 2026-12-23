# Matching the register phase on every slope

## Protocol · 2026-12-20

Use the first scalar of the [ordinary register](prime_norm_half_lottery_window.md).
Test whether a root of the stride in the register field, or a
smaller binary quotient of the product, suffices to move its
weight ahead of the residue match. Predict that the phase splits
after carrying the low residue and absorbing **all** register
prime powers from the slope. Predict that the residual matching
cost remains exponential for dense tapes even after independent
wheel projections. Reject either identity at the first mismatch.
Require counterexamples to omission of the carry, omission of
joint clipping, and dropping a repeated register prime.

* Use the two cubic register factors of order seven, all origins
  in \(N_j=127+672(a+j\Delta)\), \(0\le a<\Delta\),
  \(\Delta=1,2,7,14,49\), and eleven slots. Compare the
  grouped weighted unary products with direct positive norm
  counts on the same labels. Count unary inputs, products
  visited and discarded high matches. Compare every projected
  low class count with an independent enumeration at these
  moduli. Check the prime-power formula at all unit targets
  for \(p=5,7,11\) through the third power.
* Check the full field-period arithmetic at synthetic
  \(\Delta=1,47,178481,2P,47^{11}178481^3\), with the
  physical register and reduced powers. Check the extension
  degrees on toy strides 7 and 49 by exhaustive small orders.
  For strides \(7,14,21,28\) test all origins, fourteen slots
  and seeds \(1,11,13,32\). Compute binary matrix ranks
  directly for both the periodic core and the clipped scalar,
  with a restricted set of residue classes as a second panel.
  The seeds divisible by a cubic must lose periodic rank.
* Use one low-priority local process. This is an exact
  arithmetic comparison. No fitted scores, candidate selection,
  changes to the sieve, or extrapolation of toy prime rates.

### Follow-up after the two-variable ranks

Fix the actual first unary, then the actual second. Predict
that a quotient encoding arbitrary coefficients of the other
unary even on **one** regular low residue must have binary
degree \(>\sqrt g/2^{h+4}\), where \(h\) counts odd wheel
primes from five. On \(C=28,196\) and \(H=2048,8192\)
respectively, use \(g=CH,\ e=5,\ n=11\), residues four
and one, and seeds one and 32. Compute all impulse responses
on the last live interval from the entire register, compare
to the reversed unary section and measure the longest run
of zeros immediately before a one. Require the claimed
degree bound on every panel. Count all runs including the
initial zero prefix.

## Result

The register phase splits exactly for **every** slope. Only
the two valuations at 47 and 178481 change the required
modulus for the unary weights. There is a large
saving in the number of dense coefficient positions by matching
only compatible wheel residues, but even the low matching step
has more than \(2^{161968576}\) such residues. The cost of
a generic binary quotient also remains prohibitive when one
of the two unary factors is fixed to its actual quadratic
series. The case of both fixed supports acting together remains
open.

## Which roots are needed

Keep \(k=166096420,\ X=2^{2k},\ q=2^{23}\),
\(P=q-1=47\cdot178481\), the [ordinary row](prime_norm_half_lottery_window.md)
of \(n=7900000\) slots and its unit seed \(s\). Write
\(m=2^{d+1}W_0,\ g=(m/24)\Delta,\ e=(A-7)/24<g\),
\(\Delta=\lfloor255X/(256qm)\rfloor+b\), where
\(0\le b<J=2^{k+368}\) is uniform. Let \(T\) be the
register variable modulo \(D\), of degree 69, and let
\(\ell\) read its highest coordinate. Set
\[
 R=47^{v_{47}(\Delta)}178481^{v_{178481}(\Delta)},\qquad
 G=PR .
\]
The smallest field degree **over** \(\mathbb F_q\) for
a root of \(w^g=\beta^{-i}\), \(i=1,3,5\), is exactly
\(G\). This extends the [fixed squarefree pole argument](quadratic_line_radius_strip_singular_grid_cmspinoddeissection.md)
to the full random slope. Both wheel primes occur once in
\(m/24\). For each \(p\mid P\), the right hand side has
order divisible by \(p\), so the order of \(w\) must have
valuation \(1+v_p(g)\). Since
\(v_p(q^t-1)=1+v_p(t)\) by lifting the exponent, \(G\mid t\).
Conversely \(PG\mid q^G-1\) and raising the subgroup of
order \(PG\) to \(g\) gives order \(P\). The absolute
degree is \(23G\) because \(w^g\) generates the base field.
The three root orbits are disjoint since their powers are.
Frobenius can remove the dyadic part of \(g\) for this root
problem, leaving the extension requirement intact.

## Carry the offset before splitting the phase

Let \(C\mid g\) contain \(G\), and put
\[
 H=g/C,\quad e=c+C e',\quad 0\le c<C,\qquad
 \xi=T^{-H^{-1}\bmod P}.
\]
Then \(H\) is invertible modulo \(P\). For the Euler
factors \(F,B\) with exponents \(a=2u(3u-1)\),
\(u\in\mathbb Z\), and \(b'=v(v+1)/2,\ v\ge0\),
respectively, restrict both to \(I=e+(n-1)g\).
Match \(a=r+C i\) with \(b'=r'+C j\) where
\(r'=(c-r)\bmod C,\ \kappa_r=[r>c]\). Their total
is \(c+C(i+j+\kappa_r)\). If this equals \(e+t g\),
\[
       \xi^{i+\kappa_r}\xi^j\xi^{-e'}=T^{-t}.
\]
Both powers are unary since \(\kappa_r\) uses only the
first residue and the origin. With \(C=G\), the weights
need only the exponents modulo \(PC=P^2R\). This extends
the [aligned address](prime_norm_half_lottery_tag.md)
without changing the slope distribution. At \(R=1\)
this is 46 bits. The probability of either valuation
exceeding 11 and 3 respectively is at most
\(47^{-12}+178481^{-4}+2/J<2^{-66}\) by counting in
the draw interval. On the complementary event
\(R<2^{114}\), hence at most 160 bits suffice. Larger
valuations use the same identity with larger moduli.

For an exact dense construction choose \(C=(m/24)R\).
For each residue let \(F_r(Y)=\sum_i F_{r+Ci}Y^i\)
and define \(B_{r'}\) likewise. Form
\[
 M(Y)=\sum_{r}(\xi Y)^{\kappa_r}
                F_r(\xi Y) B_{r'}(\xi Y).
\]
First discard terms above \(e'+(n-1)H\), then reduce
modulo \(Y^H-1\). The coefficient at \(e'\), multiplied
by \(sT^{n-1}\xi^{-e'}\) and read by \(\ell\), is exactly
the requested scalar. The whole register is available
before the last projection. Directly folding the two
inputs instead can add terms from later slots. One can
also defer **all** phases to the output coefficients by
using ordinary binary products in each channel. The count
below concerns dense binary positions, before any extra
work for the phases.

## How many low channels survive

Let \(D_C\) count residues with both unary projections
possible separately. At \(2^{d-2}\) the first image
is exactly the multiples of four. Taking \(u=2j\)
gives \(a/4=6j^2-j\), a permutation by the odd
difference factor. Every triangular residue occurs
since \(v(v+1)=2b'\) has a simple root modulo two
that lifts one power higher.

For each \(p^\alpha\Vert C\), \(p\ge5\), the two
projected degrees correspond bijectively to coordinate
squares in
\[
 4x^2+3y^2=N,\qquad x=6u-1,\quad y=2v+1,\quad
 N=24e+7.
\]
Here \(N\) is a unit at every such prime. Write
\(\chi\) for its local Legendre symbol and put
\[
 z_p=(2+\chi(N)+\chi(3N))/2,\qquad
 t_p=(p-\chi(-3)-2z_p)/4.
\]
There are \(p-\chi(-3)\) points modulo \(p\) by
the split or nonsplit norm count. The \(z_p\) axis
classes have two signs each and each regular class has
four, giving \(t_p\) regular classes. All regular degree
lifts work by simple-root lifting. On an axis, the zero
coordinate square can be zero or have positive even
valuation while the other square remains a unit. Thus
the exact local count is
\[
 d(p,\alpha)=t_p p^{\alpha-1}+z_p
 \left(1+\frac{p-1}{2}\sum_{j=1}^{\lfloor(\alpha-1)/2\rfloor}
                                      p^{\alpha-2j-1}\right).
\]
In particular \(d(47,1)=13,\ d(178481,1)=44621\),
with 11 and 44620 regular classes. Multiply by CRT to
get \(D_C=(2^{d-2}/4)\prod d(p,\alpha)\). These
are independent unary projections, as in the earlier
[wheel comparison](prime_cache_unary.md).

Write \(h=2063687\) for the [number of wheel primes from five](quadratic_line_radius_strip_dense.md).
By the [wheel density](prime_norm_split.md),
\(\prod_{p\ge5,\ p\mid C}(1-1/p)^{-1}<10.3\).
The upper count at each prime is at most
\(p^{\alpha-1}(p+5)/4\), and
\(1+5/p\le(1-1/p)^{-5}\). For the lower count use
\((p-1)/4\) at exponent one and the regular classes
at the two possible repeated primes, whose combined
correction to this bound exceeds one half. Hence
\[
 2^{-4127381}=2^{-2h-7}
     <D_C/C<2^{15-2h}=2^{-4127359}.
\]
The [size bounds](prime_norm_prefix.md) \(2^{k-458}<m<2^{k-456}\)
give \(D_C>2^{161968576}\) on every draw. When
\(R<2^{114}\), \(C<2^{k-342}\) and \(g>X/2^{29}\).
Every projected residue then occurs on each actual
clipped unary separately. Choose representatives
\(0\le u<C,\ 0\le v<2C\), whose degrees are at most
\(6C^2<g\). Even the low match alone therefore has
binary rank \(D_C\) with freely variable coefficients
on the actual unary supports. One representative per
class gives a permutation minor and summing by class
attains the bound. This last rank concerns the low
match before the high condition and endpoint are imposed.

## Two-variable rank including the finite endpoint

Allow arbitrary binary tapes on independently compatible
low residues. For a residue \(a_0\bmod g\) on the first
side, its unique partner is \((e-a_0)\bmod g\). There
are \(D_C H\) such blocks. Put \(u_i=\ell(sT^i)\) for
\(i\ge0\), zero for negative indices, and let
\(\lambda\le68\) be its first live index. In block
\(a_0\) the scalar pairing of the two heights \(i,j\)
is
\[
             u_{n-1-\delta-i-j},\qquad \delta=[a_0>e].
\]
Its exact rank is \(n-\delta-\lambda\) by the final
nonzero anti-diagonal. Rows and columns beyond \(I\)
are already zero. Thus the sum of ranks is at least
\[
         D_C H(n-69)>2^{328065452}.
\]
This lower bound applies even to nonlinear, separate
fixed-length summaries followed by an arbitrary decoder.
Two inputs giving different linear functionals on the
opposite side must have different summaries. A rank
\(b\) pairing gives \(2^b\) such functionals. Conversely
the ordinary channel products above use \(O(n H D_C)\)
dense positions in total, with extra work for arithmetic.

On the first 69 heights per side there is no endpoint
loss. The 69-by-69 block has full rank since
\(1,T^{-1},\ldots,T^{-68}\) is a basis and
\((x,y)\mapsto\ell(xy)\) is nondegenerate. For a
nonzero polynomial choose a monomial taking its highest
term to degree 68. Multiplication by the unit
\(sT^{n-1-\delta}\) preserves this pairing.
This gives rank \(69D_C H\) on the core.

For a universal binary polynomial quotient reading
an **already jointly clipped** unrestricted product,
the exact minimum degree is \(69g\). Indeed the
unrestricted core takes that rank and every pair
there has total degree below the cap. A degree-\(b\)
quotient would let each side send \(b\) bits and the
decoder multiply before reading. Equality follows
by reducing modulo \(D^*(z^g)\), where
\(D^*(t)=t^{69}D(1/t)\). In the residue-\(e\) part
interpret \(z^g=T^{-1}\) and apply \(\ell(sT^{n-1}\cdot)\).
This argument includes all dyadic multiplicities.

## A fixed actual unary and one variable residue

Assume \(R<2^{114}\). Fix either entire actual unary
and allow arbitrary binary coefficients of its partner
on just one matching residue modulo \(C\). Choose
the pair so that both squares are units at the two
possibly repeated odd primes. Such pairs exist by
the regular counts. Write \(r\) for the fixed side's
residue. Even a quotient tailored to this fixed series,
origin, slope and seed needs degree
\[
             b>\sqrt g/2^{h+4}>2^{164032714}.
\]

To see this, put \(L=e+(n-1-\lambda)g\). For
\(a=r+iC,\ 0\le i<H\), an impulse on the variable
side at \(L-a\) returns precisely the fixed unary
coefficient at \(a\). Later slots have zero weight
and earlier slots have negative complementary degree.
Read these impulses in order of increasing variable
degree, so \(i\) decreases. A polynomial quotient of
degree \(b\) makes the response a linear recurrence
of order at most \(b\) by Cayley–Hamilton applied
to multiplication by \(z^C\). This also holds with
a nonlinear decoder because exactness on every sum of
the impulses forces linearity on their image. The
argument allows a fixed linear transition per step.

Modulo each odd prime there are at most two parameter
roots, also at both higher powers by regularity.
For the first unary there are at most four roots
modulo the dyadic part, by dividing the equation by
two and lifting \(u(3u-1)\) whose derivative is odd.
For the second there are at most two roots modulo
twice the dyadic part by lifting \(v(v+1)\). Since
\(|u|\le\sqrt g/2,\ 0\le v\le\sqrt{2g}\), the
number of ones in the response is at most
\(2^{h+3}\sqrt g/C\), allowing periods \(C,2C\)
respectively. A representative at degree at most
\(6C^2\) puts a one in the latter half of the
response. Before and including its last one there
are more than \(H/2\) positions. Each run of zeros
ending with a one, including that one, has length
at most \(b\), since \(b\) successive zeros would
force all further outputs to vanish. Dividing the
length by the upper number of ones proves the bound.
This proof still allows a computation specialized
to *both* actual unary supports, or one with
nonconstant transitions.

## Replay and cost

Run [the control](prime_norm_half_lottery_twist.py) with
the repository's Python 3.12 environment, python-flint 0.9.0
and NumPy 2.5.5.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_twist.py
~~~

All 73 rows agreed with independent positive norm counts.
There were 5,845 first and 10,124 second terms, 949 low
matches, 623 retained matches and 156 matches above the
cap. Omitting the carry changed 56 words and dropping
the cap changed 62. The 1,796 local counts and 560
core and 560 clipped ranks all matched. For the fixed
unary follow-up, the longest zero runs for the two
factors were 95 and 242 at \(C=28\), 498 and 1,205
at \(C=196\), each reproduced with both delays. All
40,960 impulse responses agreed.

The initial M4 run used 0.31 user and 0.04 system
seconds, 0.42 wall, 51,003,392 bytes peak RSS.
The complete replay with the extra control used
0.34 user and 0.03 system seconds, 0.39 wall,
52,166,656 bytes peak RSS. No GPU or cloud work.
These tests check identities and the scope of the
rank bounds. Independent large-scale validation is
open. There is no fitting or candidate enrichment,
and no timing credit toward the [reader allowance](prime_norm_half_lottery_window.md)
after proof and independent replay. A next test must
use both actual sparse supports before the high
residue match. The cost of explicitly listing even
the low channels already exceeds that allowance.
