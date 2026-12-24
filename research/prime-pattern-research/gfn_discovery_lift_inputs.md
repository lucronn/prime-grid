# Can rounded binary32 inputs distinguish the missing field?

## Protocol before checking the alias · December 23, 2026

Keep the [real lift](gfn_discovery_real_lift.md) with the whole
fixed prime $p=1091043329$ removed. The retained product is
$SU$, $T=pU$. Test whether the **input** rounding already loses
information, giving the predictor exact arithmetic after that step.
Grant all ten complete retained square images, all input and square
parities, the entire normalized binary32 input and public parameters.
Require two actual inputs satisfying the digit, raw square and
$.26n$ energy guards, with distinct answers modulo $C^n+1$.

* Try a Jacobi sum with one multiplicative character of order
  $2k$ and the quadratic character in a retained prime q.
  Test whether conjugation is substitution $X\mapsto-X$ in
  $X^k=-1$. This would give a constant cross product and equal
  magnitudes at every coordinate. Require an exact symbolic check
  and direct polynomial replay on small examples.
* First try $k=n$ and a variable prime with $2n\mid q-1$.
  Exchange one retained fixed factor into the larger term.
  Use the seven published parameter sets first, then the public
  parity parameter envelope if needed. Check every admissible
  coefficient magnitude by exact binary rounding. The constant
  coefficient can be computed independently on a short subgroup.
  For $k<n$ use the signed embedding $X^{n/k}$ in the full ring.
* If the full collision fails, bound the unavoidable coefficient
  error of a predictor that reads only the rounded input and
  parity. Separate input and output parity, raw coefficients,
  normalized values and scaled answers. Check changed rounding
  precision, the omitted field and an incorrect sign.
* No new candidate labels, holdouts, GPU use, heavy transforms
  or campaign repricing. One low-priority host thread. Report
  the scope of any impossibility and what a verified fallback
  could still do.

## Result

**On the public $d=538$ fixture, two actual guarded inputs have
identical normalized binary32 words, identical input parity and
identical retained square coefficients in all ten fields.** Their
raw squares differ by the constant $4SU$. The exact real-lift
quotients differ by four at position one. Even granting perfect
arithmetic after input rounding, the worst error of any point
estimate from these observations is at least two. The
[whole-field recovery](gfn_discovery_real_lift.md) requires
error below one half for ordinary nearest-integer rounding.

The same pair construction works throughout a $d=548$ parameter
family for **each of the six possible omitted fixed primes**.
For five of them the worst lift error can be forced to at least
12. Both results use a Jacobi sum. Only a few hundred possible
digit magnitudes enter the full-length certificates.

## A constant product with matching coordinate magnitudes

Let $n=2^{21}$ and $X^n=-1$. Choose a retained prime q with
$2n\mid q-1$, a generator g modulo q and the quadratic character
$\phi$ with $\phi(0)=0$. Define the integer polynomial in the
signed ring
$$
 A(X)=\sum_{j=0}^{q-2}\phi(1-g^j)X^j .
$$
Two properties make the construction work simultaneously.
$$
 A(X^{-1})=A(-X),\qquad A(X)A(-X)=q .
$$

To prove them, evaluate at a primitive $2n$-th root $\zeta$
and use the character $\chi(g)=\zeta$. The value is the Jacobi sum
$J=\sum_{x\ne0}\chi(x)\phi(1-x)$. Substitute $x=y^{-1}$ in
the conjugate sum. Since $\phi(-1)=1$,
$\phi(1-y^{-1})=\phi(y)\phi(1-y)$, so the conjugate is
$A(-\zeta)$. To calculate the norm, group the pairs in
$|J|^2$ by the ratio t of the two nonzero arguments. This gives
$$
 |J|^2=\sum_{t\ne0}\chi(t)
       \sum_{v\ne0}\phi((1-tv)(1-v)).
$$
The inner sum is $q-2$ at $t=1$. Otherwise $v=1$ contributes
zero and $(1-tv)/(1-v)$ runs once through the field except
$1,t$. The inner sum is $-1-\phi(t)$. Both $\chi$ and
$\chi\phi$ are nontrivial, so their complete sums vanish and
$|J|^2=q$. The identities hold in the integer quotient because
$X^n+1$ is the minimal polynomial of $\zeta$.

Thus the conjugate has coefficients $(-1)^i A_i$ and the
constant coefficient of $A(X)A(X^{-1})$ gives
$\sum_i A_i^2=q$. Each coefficient is a sum of $m=(q-1)/n$
signed terms. The even number m bounds every magnitude. The
only zero summand occurs at $j=0$, so all nonconstant
coefficients are even. Compute the odd constant directly as
$$
 A_0=\sum_{h=0}^{m-1}(-1)^h\phi(1-g^{hn}).
$$
This reduces the full-size rounding check to $m/2+1$
possible nonzero magnitudes.

## Two input vectors

Use the [parity parameters](gfn_discovery_parity_grid.md),
$C=dS$, $M=C^n+1$, the omitted prime p in T and $U=T/p$.
Take q dividing S and a retained prime r dividing U. Set
$$
 a=rS/q,\qquad b=fU/r,\qquad x_\pm=aA(X)\pm bA(-X)
$$
for a positive integer f. The two coefficient vectors differ
by $2bA(-X)$, so their input parity maps coincide. Their
actual negacyclic squares satisfy
$$
 c_+-c_-=4abq=4fSU .
$$
Every retained square therefore agrees coefficientwise, including
all evaluations or invertible scales of those field residues.
All square parities agree. Every branch in p sees a difference,
since $p\nmid 4fSU$. For a scaled modular value $d x(C)$,
the two squared values differ by $4fd^2SU$ before reduction.
Even after an optional triple this is positive and below $C^3$
by the integer checks below. The required answers modulo M
are distinct.

For the real lift, choose the same inverse representatives of
the common field observations. Let R denote the five-field
reconstruction from S, W the corresponding provisional fixed
sum, and $D=dR+X(c-R)/S$. R and W agree on both inputs.
Consequently
$$
 (D_+-W)/U-(D_--W)/U=4fX .
$$
The constant raw difference moves to coefficient one. A single
point prediction is wrong by at least $2f$ on one member.
A randomized decoder that must answer has error probability
at least one half on some member, by averaging the two
indistinguishable observations. A verified fallback can obtain
additional information before answering.

## Exact binary32 check

Write $\alpha=a/C=r/(dq)$ and $\beta=b/C=fT/(prC)$.
For magnitude t, the normalized values have a common sign
and magnitudes $t(\alpha\pm\beta)$. Put $z=t\alpha$ and
let h be the binary32 spacing in the binade of z. Every nearest
center used in the certificate lies strictly inside its binade.
Compute the distance to the nearer rounding boundary by exact
rational arithmetic,
$$
 L(z)=h/2-|z-h\operatorname{round}(z/h)|.
$$
The [replay](gfn_discovery_lift_inputs.py) proves
$L(z)>t\beta+5\cdot2^{-53}$ for every allowed nonzero t.
At a zero coordinate both exact inputs are zero. The certificate
covers rounding the true normalized digits once, and tolerates
the indicated perturbation at nonzero coordinates. It also
checks both signs by binary32 packing after binary64 conversion.
Binary64 itself distinguishes every tested nonzero pair.

The guards follow from
$$
 \|x_\pm/C\|_\infty\le m(\alpha+\beta),\qquad
 \|x_\pm/C\|_2^2\le q(\alpha+\beta)^2 .
$$
By Cauchy–Schwarz the same energy bounds each absolute raw
coefficient in units of $C^2$. The energies below are less
than both $.26n$ and $.995\cdot5450\le.995ST/C^2$.

### Public fixture

On the [538 plan](gfn_discovery_ordinary.py), use
$q=985661441$, $r=1103626241$, $p=1091043329$ and $f=1$.
The generator is 3, $m=470$, $A_0=-17$, and
$$
 a=1194801422636881084305169820724819736908005377,
 \qquad b=1450623854789117279256801394408554497 .
$$
Of 236 tested magnitudes, the smallest $L(z)/(t\beta)$ was
1.15095247 at 442. The largest permitted normalized magnitude
is below .978160 and the energy is below 4,269.252. The raw
separation is $2.07334127238\cdot10^{-5}$ in units of $C^2$.
The chosen p is the smallest fixed prime. The same construction
with recomputed U shrinks b for every other omission except r.

### A family covering every fixed omission

Take any parity parameters with $d=548$ and $q=998244353$
dividing S. The five variable primes at indices 11 through 15
in the descending inventory give one admissible arithmetic
example. Use the public lower bound on C in $\beta$ so the
certificate applies throughout this envelope. Here $g=3$,
$m=476$ and $A_0=7$. All 239 magnitudes were checked.

| Omitted p | r | f | Minimum boundary ratio, rounded down | Lift error floor |
| --- | ---: | ---: | ---: | ---: |
| Any except 1,092,616,193 | 1,092,616,193 | 1 | 6.2012 | 2 |
| Same five | 1,092,616,193 | 4 | 1.5503 | 8 |
| Same five | 1,092,616,193 | 6 | 1.0335 | 12 |
| 1,092,616,193 | 1,099,431,937 | 1 | 1.7773 | 2 |

The largest normalized magnitude is below .956661 and
energy below 4,032.169. At $f=4$ every input word agrees
modulo eight and every raw square word agrees modulo sixteen.
The envelope is an arithmetic statement independent of
screening or candidate survival.

## Visibility and scope

Both vectors can be fixed points of one common legal redraw
table. For a positive coordinate use the lowest midpoint and
for a negative coordinate the highest, with arbitrary choices
at zero. The signs coincide. For $H=C-X$ the tail from $x_i/C$
to $(H^{-1}x)_i$ is at most $1/(C-1)$. With the displayed
digit margins and errors of at most $2^{-15}$, every coordinate
of $\lfloor H^{-1}x+U_{\rm draw}+e\rfloor$ is zero.

This proves a worst-case obstruction on the guarded arithmetic
domain. It gives no lower bound of practical size on random
redraw frequency or the probability of a fallback on the
witness trajectory. Access to exact previous input residues,
noncanonical inverse information, a second rounding, a checksum
or a verified recomputation changes the observations. For
example bit 1 of the first input digit already distinguishes
the public $f=1$ pair since $bA_0$ is odd. No universal
sufficiency of that extra bit follows.

## Replay

The [checker](gfn_discovery_lift_inputs.py) evaluates the
constant coordinate and uses the identities for all $2^{21}$
positions. It avoids a billion-term construction. At six
short lengths it also constructs the entire Jacobi polynomial
and compares the two direct signed squares, their retained
residues, and their integer evaluations. All 252 positions
agreed with the predicted difference. Substituting the
unmodified signs for conjugation changed 236 positions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_inputs.py
~~~

The final replay used 0.84 CPU / 0.87 elapsed seconds,
76,791,808 peak resident bytes on one low-priority M4 thread.
Small parameter pilots were additional. No device timing or
change to the discovery budget follows from the collision.
