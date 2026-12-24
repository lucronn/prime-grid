# Can a Jacobi input collision survive a retained quarter?

## Protocol before replay · December 23, 2026

Extend the [binary32 collision](gfn_discovery_lift_inputs.md) by
allowing arbitrary integral quartic factors on **both** sides of
the center and perturbation, in the variable $Y=X^{n/4}$. Keep one
quarter of a fixed field p, every other field, input and output
parity, and the same digit, $.26n$ energy and raw square bounds.

* Prove necessary Euclidean bounds using the exact Jacobi product
  and the same-rounding constraint. Permit reallocating all nine
  remaining full prime cofactors and absorbing scalar multipliers
  into the quartic factors. Check which side can vanish at the
  retained root. Treat the two quarter pilots $p=1102053377$
  and $p=1092616193$ first, then extend when affordable.
* Use the physical $d=538$ fixture and its Jacobi carrier at
  $q=985661441$. Look for independent zero rows to forbid an
  arbitrary quartic perturbation against a scalar center. For
  a nonconstant center, sample actual coefficient fibers and
  intersect exact necessary inequalities. Enumerate the short
  quartic factors by the [retained-root lattice](gfn_discovery_lift_geometry.md).
  A survivor is a candidate for further checks. A rejection by a
  necessary inequality is definitive for that construction.
* Test signed wraps and the Jacobi coefficient formula on short
  examples. Consider the impact of a small input error before
  binary32 rounding. Distinguish direct rounded-input equality,
  the live carry, and other ways to collide. One low-priority
  CPU thread, no new labels, no device work or campaign credit.

### Extension before the second carrier

The first 538 replay rejected all pairs using only 192 coefficient
fibers, including the $4\cdot10^{-9}$ live error allowance. Repeat
on the specific 548 arithmetic example from the earlier collision
with $q=998244353$. Use common relaxed bounds covering both sets.
Check a known unpruned 538 collision against the rounding boundary
lookup and compare its endpoints to an independent rational formula.

The relaxed 548 check left 38 pairs at the carry-error allowance.
For these survivors restore the actual prime allocation and the
corresponding offset scale. Distinguish direct rounding if the
looser live-error model still leaves candidates.

## Result

**Neither earlier Jacobi collision extends to one retained
quarter by multiplying the center and perturbation by arbitrary
integer quartics and redistributing the full prime cofactors.**
All six fixed primes and four retained roots per prime are
covered on each of the two arithmetic fixtures below. Even
granting separate errors up to $4\cdot10^{-9}$ in each
normalized input before binary32 rounding leaves zero pairs.

The count uses the actual Jacobi coefficients on only 192 of
524,288 quartets. A contradiction on this subset suffices.
No bound on the transform error after input rounding enters
the argument. The result limits this construction. Other
inputs could still coincide, and a predictor could still err
during the [binary32 square](gfn_discovery_lift_quarters.md).

## What may be varied

Keep $n=2^{21}$, $X^n=-1$, $L=n/4$, $Y=X^L$, $C=dS$ and
the six fixed fields with product T. Let p be the fixed
prime kept at a single root $\rho^4=-1\bmod p$, and
$P=ST/p$ the product of the ten complete fields. Use the two
[earlier carriers](gfn_discovery_lift_inputs.md).

| d | Carrier prime q | S |
| ---: | ---: | --- |
| 538 | 985,661,441 | [Public 538 plan](gfn_discovery_ordinary.py) |
| 548 | 998,244,353 | Product of variable fields 11 through 15, descending indices from zero |

With $A(X)A(-X)=q$ and $A(-X)=A(X^{-1})$, try
$$
 x_\pm=u\pm v,\qquad
 u=a A(X)G(Y),\qquad v=b A(-X)F(Y).
$$
The integer quartics G and F have degree below four. Allow
all nonzero coefficients or any pattern of zeros. Require
$P\mid abq$. This covers the previous scalar choices, arbitrary
integer multipliers, and reassigning any of the nine other
complete primes to either side. We can assume $ab=P/q$,
absorbing excess scalar factors in G and F. When one quartic
is a monomial the full scalar allocation is automatic after
taking out common factors. Indeed $P\mid q\,a b G F$
coefficientwise by the common squares and odd P, and every
unallocated prime then divides every coefficient of the
other quartic. With two general quartics, splitting a complete
prime's four roots between them is a separate possibility.

The true square difference is $4P G F$. At the retained root
it vanishes precisely when $G(\rho)F(\rho)=0\bmod p$.
Requiring input parity costs nothing for these pairs. The
zero center would give opposite inputs with the same full
square, so only nonzero G and F are relevant.

## Norms and binary32 cells

Let $R(z)$ be the distance to the nearest boundary of a binary32
rounding cell at $z=|u_i|/C$. If $|v_i|/C$ exceeds the allowed
error $\epsilon=4\cdot10^{-9}$, the two perturbed inputs still
bracket the interval of radius $|v_i|/C-\epsilon$ about $u_i/C$.
A common rounded value requires
$$
 |v_i|/C\le R(z)+\epsilon,\qquad
 R(z)\le\min(2^{-25},\,2^{-24}z+2^{-150}).
$$
The first cap uses $z\le1$ and the nearer boundary below one at
the endpoint. The second allows the smallest subnormal spacing.
Use $\eta=4.001\cdot10^{-9}$ to absorb the subnormal allowance.

The Jacobi identity gives **exact** Euclidean energies by taking
the constant coefficient after multiplying by the conjugate.
$$
 \|u\|_2^2=qa^2\|G\|_2^2,\qquad
 \|v\|_2^2=qb^2\|F\|_2^2 .
$$
The mean of the two input energies is their sum, so the
$.26nC^2$ guard implies
$$
 \|u\|_2\le\sqrt{.26n}\,C,\qquad
 \|v\|_2\le(2^{-24}\cdot .51+\eta)\sqrt n\,C .
$$
Taking the smallest five eligible primes already exceeds the
allowed b even for $\|F\|_2=1$. Taking the smallest six exceeds
the allowed a. Thus a has exactly five primes and b four.
Use the smallest four, smallest five and largest five from
all ten primes other than q, even allowing p, to get common
bounds $b_{\min},a_{\min},a_{\max}$. The
[integer replay](gfn_discovery_lift_pair.py) checks
$$
 \|G\|_2^2\le140,\qquad \|F\|_2^2\le760000,\qquad
 2^{-24}a_{\max}/b_{\min}<100,\quad \eta C/b_{\min}<2200 .
$$

Every nonzero quartic W vanishing at the retained root
has integer norm at least p in magnitude. Its multiplication
matrix is singular modulo p and nonsingular over the rationals
by irreducibility of $Y^4+1$. Its columns are signed rotations,
so Hadamard gives $p\le\|W\|_2^4$. Since $140^2<p$,
**only the perturbation F can supply the required zero**.
The original raw square guard can further restrict the inputs.
The contradiction already follows using the energy and digit caps.

## Exact rows of the carrier

For generator g and quadratic character $\phi$, compute
$$
 A_i=\sum_{j=0}^{(q-1)/n-1}(-1)^j
       \phi(1-g^i(g^n)^j).
$$
Use offsets $i=0,\ldots,191$ and all four quarter translations.
For one fiber $(w_0,w_1,w_2,w_3)=(A_{i+jL})_{j=0}^3$ take
the row $c=(w_0,-w_3,-w_2,-w_1)$ and its next three signed
rotations. Each row gives the integer magnitudes
$t=|cG|$ and $h=|cF|$. Since L is even, replacing A by
$A(-X)$ changes an entire fiber by one common sign.

With exact input rounding and G scalar, $w_0=0$ forces
$cF=0$. Otherwise opposite nonzero normalized inputs would
have to round together. The minimum nonzero size $1/C$
alone is too small to justify this with subnormals, but
$b_{\min}/C$ exceeds $2^{-150}$. The first three such rows
give the following determinants after removing the first
column.

| d | Three remaining rows | Determinant |
| ---: | --- | ---: |
| 538 | $(10,-17,10),(8,4,-38),(-2,-2,-8)$ | −3,540 |
| 548 | $(-34,7,-34),(-30,38,-8),(6,-18,34)$ | −42,836 |

Thus F is scalar too. It cannot supply a nonzero multiple of
p within its energy bound. The general test below handles both
nonscalar centers and the pre-rounding errors.

## Exhausting the multipliers

Rotate G and F together by a signed power of Y to put a
largest absolute entry of G first and positive. This only
permutes or negates rows and preserves vanishing. Enumerate
every such center within the norm cap, keeping ties. For each
p and root take the [balanced factor](gfn_discovery_lift_geometry.md)
B of norm p and adjoint D satisfying $BD=p$. The integer
multiples $F=BZ$ fill the kernel of evaluation modulo p.
Both lattices have index p by the determinant and surjectivity
of evaluation. Thus
$$
 \|Z\|_\infty\le\|D\|_2\sqrt{760000}/p .
$$
The resulting integer coordinate cap is at most six. Enumerate
the corresponding cubes, omitting one of each pair of opposite
Z since the two inputs can be exchanged.

First apply the digit and absolute binary32 bounds to every
row. Then require $h\le100t+2200$ on the small t rows,
rounding t upward to the next of $0,2,4,8,16,24,32$ through
32 and allowing larger t for free. The replay intersects
bit masks of allowed offsets.

| Stage | 538 | 548 |
| --- | ---: | ---: |
| Enumerated center entries | 13,877 | 13,877 |
| Enumerated offset entries over 24 root choices | 30,832 | 30,832 |
| Limits on t and h | 486 and 17,925 | 501 and 18,491 |
| Centers after absolute row caps | 1,436 | 2,050 |
| Offsets after absolute row caps | 160 | 308 |
| Pairs after small t tests | 1,132 | 3,387 |
| Pairs sharing a possible center scale | 0 | 38 |
| Compatible prime assignments for these pairs | 0 | 18 |
| Pairs left with actual scales | **0** | **0** |

For the shared center scale, allow all $\binom{10}{5}=252$
choices of a, initially using $b_{\min}$ for every one.
For $0<at\le C$ let $s=2^{23-\lfloor\log_2(at/C)\rfloor}$.
The nearest midpoint within this binade gives
$$
 R(at/C)\le \frac{|2((sat)\bmod C)-C|}{2sC}.
$$
Require $h\le2200+\lfloor |2((sat)\bmod C)-C|/(2sb_{\min})\rfloor$
and at zero require $h\le2200$. The same a must pass every
row. For the remaining pairs, recover p from the quartic
norm of F. It is unique since $760000^2$ is smaller than
the product of two fixed primes. Reject $p\mid a$ and restore
$b=P/(qa)$. Recheck $at+bh\le C$ and the midpoint inequality
with $\eta$ using integers. No assignment survives.

The result applies to the stated fixtures and the indicated
cofactor model. It leaves arbitrary input pairs and finer
allocations of complete fields open. It supplies no fallback
frequency or measured device saving.

## Replay

The short check constructs all coefficients at $n=32,q=193$,
verifies the signed rows against direct quartic multiplication
and checks the energy identity. Removing signs changed the
result. Five boundary checks from the earlier 538 example
matched an independent rational calculation, including the
last accepted and first rejected offsets.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_pair.py
~~~

The final replay used 1.60 CPU / 1.63 elapsed seconds and
112,984,064 peak resident bytes on one low-priority Apple M4
thread. The exploratory runs and earlier 538 check were additional.
