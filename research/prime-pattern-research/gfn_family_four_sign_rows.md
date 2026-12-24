# Two direct checks on the signed quadratic grid

## Protocol · December 23, 2026

Transfer the [two direct equations](gfn_discovery.md#two-intact-equations-or-one-good-equation)
to one signed quotient, including its [rotated scale](gfn_family_four_sign_rotate.md).
Test whether the [sparse endpoint](gfn_family_four_sign_rootgate.md)
retains the same limited protection. Keep the observed
sample sequence immutable and the mutable rows independent.
Check noncyclic examples already in the reduced arithmetic
panel and a partial-component failure. Use one mixed
$2^{20}$-step segment with the old spacings, and count
the scale correction separately. Use tiny quotients only,
one low-priority CPU thread and no new prime labels.

## What transfers

Work in $R=\mathbb Z[S]/(S^2-2,G)$ with
$G=X^2+\sigma S X+1=u+vS$, $X=\alpha^m$, of order
$P=u^2-2v^2$. The [sign identification](gfn_family_four_paired_power.md#keeping-the-signs-together)
lets the same verifier use the negacyclic digits.
The characteristic is $P/\gcd(u,v)$. For a difference
$c+dS$ require both $uc-2vd$ and $ud-vc$ to vanish
modulo P. This is the exact zero test by multiplication
by $\bar G$. A test of scalar equality modulo P alone
can reject correct equalities. An all-zero digit test
can also miss a nonzero representative of zero.

Use $T=n+1\ge2$ transitions with widths $a,B,\ldots,B$,
the specified chunks $c_i$, and multiplier $3^{c_i}$.
Three is a unit by the [modulo-three calculation](gfn_family_four_dual_norm.md#the-integer-and-its-progression).
The true states are stored as $Y_i=D X_i$, with
$D=UJ^{-1}(1+S)^k$ in the resident representation.
The [filter condition](gfn_family_four_sign_rotate.md#rotation-and-inverse)
makes U a unit, and J and $1+S$ are units as well.
Require a **trusted rejection of zero in R**.
For row $j=0,1$ put

$$
\begin{aligned}
L_j &= \prod_{i=1}^n Y_i^{2^{j(n-i)}},&
C_j &= \sum_{i=1}^T c_i 2^{j(T-i)},\\
p_j &= 2^B-2^j,& q_j &= 2^{a+jn},\\
e_j &= p_j\sum_{i=1}^n 2^{j(n-i)}+q_j-1.
\end{aligned}
$$

Check $Y_T D^{e_j}=L_j^{p_j}Y_0^{q_j}3^{C_j}$
independently in each row. The D exponents on both
sides agree. Cancelling the common unit gives the
original direct equation on unscaled samples.

## Fault scope

Use the [original trust model](gfn_discovery.md#what-is-protected)
with at most two faults counting incorrect transitions
and damaged rows together. Decompose the finite commutative
ring into local factors for the proof only. At a unit
endpoint, any intact row forces every sample to be a
unit on that factor. With a faulty transition at least
one row is intact. Write transition errors additively
in the abelian unit group. The two discrepancies are
$A_0,A_1$ for $A_j=\sum_i(2^{T-i})^j x_i$ and the
endpoint discrepancy is $A_B$. With one error an intact
zero propagates by multiplication. With two, both rows
are intact and
$A_{j+2}=(s+t)A_{j+1}-st A_j$ for the two position
weights s and t. Thus $A_B=0$, including in noncyclic
components. With no transition errors this is immediate.

Every nonunit in a finite local factor is nilpotent
with index at most $\log_2 P$ rounded up. Indeed the
chain of principal ideals of its powers must strictly
decrease until zero. Equality would give
$x^i(1-xy)=0$ with the parenthesis a unit. Each
strict decrease at least halves the size. At target
$B\ge29$ gives $2^B-2>\log_2 P$.

Consequently every accepted endpoint is zero or a unit
on each factor. An exact final transition or an intact
row with any nonunit interior already gives the claim.
If all interiors are units but the seed s is a nonunit,
a faulty last transition requires a faulty first one too.
Both rows then give $s^{2^a}u=s^{2^{a+n}}v$ with u,v
units. The difference after factoring out $s^{2^a}$
has a unit second factor, so both expressions vanish.
A nonzero endpoint therefore retains a unit component
through any clean continuation. At a prime the quotient
is a field. At a composite a unit terminal match forces
the exact chain backwards through normal intervals.
A composite can itself pass the arithmetic filter.
The [two-curve proof](gfn_family_four_dual_norm.md#certificate)
remains necessary for a prime claim.

### Failures

With seed one, zero chunks and widths 1,2, setting both
samples to zero passes both rows. In the synthetic ring
$\mathbb Z[\sqrt2]/(7)$, $e=4+6\sqrt2$ is a nontrivial
idempotent. Using e twice passes both rows and the
nonzero check after just one faulty transition. The
correct endpoint was one. The surviving component is
correct. In $\mathbb Z[\sqrt2]/(17)$, widths 2,2,2
and zero chunks, the three faulty outputs $3,3,729$
pass both checks with a wrong unit endpoint. The same
729 reduces to one modulo seven, so that ring would
miss the last negative control.

## Shortened endpoint and verifier cost

The [rotation test](gfn_family_four_sign_rootgate.md)
removes 24 trailing zero steps. Its targets
$\pm J^i(1+S)^k\alpha^r$ are units since
$\alpha^{4m}=-1$. Adjust the final segment framing
to keep a full final width B and at least one interior.
The proof applies to this shorter exponent as well.

For resident Z first remove $UJ^{-1}$ to recover small
templates. Apply the five existing filters to Z itself,
solving $(J-\Delta)K=JZ\bmod U$. Take each K centered
modulo U. Then $d=(\Delta K+J(Z-K))/U$ is integral
and represents $(1+S)^k z$. For $R_0=A+2B_0$ with
$\Delta=A+B_0 S$, its coefficient bound is
$(R_0+1)/2+(R_0+2)/U<2^{162}$ under the existing
guard. The ordinary sparse detector now applies.
This final conversion has its own cost.

For a full mixed interval $a=1552$, $B=1584$, $n=661$,
the scaled equations add two products per interval.
Independent binary exponentiation of the fixed D factors
takes 3,838 squares and 3,102 products once per scale and
interval shape. If the factors are recomputed each time,
the same counts are an upper bound per interval.
The prior [mixed schedule](gfn_discovery.md#pricing)
charges 4,595 squares and 1,403 products plus other
fees. Transferring the archived 6.885231 and 11.020750 ms
primitive prices gives 60.611884 seconds of setup rounded
up, then 57.732254 seconds per mixed interval including
the previous 57.710212359 seconds. This is a sensitivity
at equal operation prices. A signed verifier still needs
a measured general product, equality, conversion, protected
publication and independent replay.

## Replay

The [short calculation](gfn_family_four_sign_rows.py)
used one synthetic mixed segment of $2^{20}$ bits on
three earlier noncyclic examples at $(x,y,m,\sigma)$
equal to $(14,6,8,+1)$, $(22,9,8,-1)$ and
$(48,2,16,+1)$. The generator coordinate gcds were
193, 193 and 257. Both scaled equations accepted the
correct endpoint and rejected the one-unit perturbation
in every case. The seed was one and each full integer
power agreed with the chunked computation.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_rows.py
~~~

One low-priority M4 replay took 2.94 CPU / 2.98 wall
seconds and 80,150,528 bytes peak RSS.

The publication replay reproduced the three generator
gcds, injected failures and scale counts in 2.85 CPU /
2.87 wall seconds.
