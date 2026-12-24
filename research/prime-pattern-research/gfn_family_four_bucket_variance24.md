# Variance of a shallow fourth-power screen

## Protocol frozen before the checks · December 24, 2026

Use the [released class model](gfn_family_four_tail_classes.md)
on a fixed list entering a panel. At each prime $q=1+2Dk_q$,
$D=4N$, draw one of the $k_q$ compatible power classes
uniformly and independently across primes. Incompatible rows
always pass that gate. Include empty classes and require
$k_q\ge2$. Condition on the list and all prior screening.
Weights are fixed and nonnegative. The response $Z$ is the
total weight passing the panel. There are no terminal coins.

Predict that the first-order projection is a lower bound,
that both the pair-product and one-gate replacement bounds
cover the true variance, and that separate histograms need
not determine it. Reject a bound on any exact violation.
Use the two released eight-row fixtures at $N=2,4$, all
255 nonempty sublists each with unit weights, and the full
lists with weights 1 through 8. Compare with direct draw
enumeration on the identical lists. Also use two balanced
binary gates with equal or crossed partitions to probe the
limit of histogram information. Check the progression against
the published 36- and 40-bit prime digests and report
coefficients for the two successive bands. This is a test
of finite probability laws, with no fitted scores, prime
labels, held-out deep screens or candidate exclusions.

## Replacement of one gate

All gate histograms here use the **same frozen input**.
Histograms computed after successive strikes give conditional
variances for individual steps. Adding those conditional
variances would miss the random change in the expected
survivor count at later steps.

For a single gate suppress $q$, let $k=k_q$ and let $n_c$
be the input weight of compatible class $c$. For unit weights
these are integer counts. Write $\langle f\rangle$ for the
average over all $k$ classes. Set $\mu=\langle n\rangle$
and $V_q=\langle n^2\rangle-\mu^2$. With all other gates
removed the output variance is exactly $V_q$.

Let $R_c$ be the weight in class $c$ surviving the other
gates, and $e_c=E R_c$. A row $i$ has passage probability
$p_i=\prod_{r\text{ compatible with }i}(1-1/k_r)$, so
$e_c=\sum_{i\in c}w_i p_i/(1-1/k)$. A table of compatible
signs suffices for this extra weighting. Without such a table,

$$
(1-\delta_q)n_c\le e_c\le n_c,\qquad
\delta_q=1-\prod_{r\ne q}(1-1/k_r).
$$

Define the two quantities

$$
A_q=\operatorname{Var}(E[Z\mid X_q])=
\langle e^2\rangle-\langle e\rangle^2,\qquad
B_q=E[\operatorname{Var}(Z\mid X_{-q})]
=E[\langle R^2\rangle-\langle R\rangle^2],
$$

where $X_q$ is the draw and $X_{-q}$ denotes all other
draws. Equivalently $B_q$ is half the expected squared
change in $Z$ on independently redrawing gate $q$ alone.
The pointwise inequality $R_c^2\le n_c R_c$ and Jensen give
$B_q\le C_q=\langle n e\rangle-\langle e\rangle^2$.

For independent gates the following sandwich improves the
usual one-gate replacement upper bound $\sum_q B_q$.

$$
\sum_q A_q\le\operatorname{Var}Z
\le\frac12\sum_q(A_q+B_q)
\le\frac12\sum_q(A_q+C_q).
$$

To see this, expand $Z$ in a product orthonormal basis with
one constant and $k_q-1$ centered functions for each gate.
A squared coefficient with nonempty support $S$ contributes
once to the variance, once to $\sum A_q$ if $|S|=1$ and
zero otherwise, and $|S|$ times to $\sum B_q$. This counts
each interaction involving two or more gates at least twice
in the last sum. With only one or two gates the middle
inequality is an equality.

## Upper bounds with raw counts

For any real $t$ write $x_+=\max(0,x)$ and $\delta=\delta_q$.
Replacing $-\langle e\rangle^2$ by
$t^2-2t\langle e\rangle$ gives

$$
C_q\le V_q+(\mu-t)^2+\delta\langle n(2t-n)_+\rangle.
$$

Taking $t=\mu/(1+\delta)$ and using $n(2t-n)_+\le t^2$
gives $C_q\le V_q+\delta\mu^2/(1+\delta)$. For a
separate projection estimate, center $e$ about
$(1-\delta/2)\mu$. Then
$A_q\le\langle((1-\delta/2)|n-\mu|+\delta n/2)^2\rangle$.

A joint calculation can save more. In $(A_q+C_q)/2$ replace
$-\langle e\rangle^2$ by the same tangent upper bound.
The resulting average of
$(e^2+(n-4t)e+2t^2)/2$ is bounded by maximizing each convex
quadratic at $e=n$ or $e=(1-\delta)n$. Consequently

$$
\frac{A_q+C_q}{2}
\le V_q+(\mu-t)^2+
\frac{\delta}{2}\langle n(4t-(3-\delta)n)_+\rangle.
$$

Try both $t=(1-\delta)\mu$ and
$t=(3-\delta)\mu/(3+\delta)$, taking the smaller bound
per gate. For the latter nonnegative $t$ the positive-part
term inside the average is at most $4t^2/(3-\delta)$.
This yields a bound using only two moments per gate,

$$
\operatorname{Var} Z\le
\sum_q\left(V_q+\frac{2\delta_q}{3+\delta_q}\mu_q^2\right).
$$

These formulas need only the existing histogram and a
constant number of sums per class. They avoid constructing
any table of pairs of rows. Building a histogram on a new
panel still requires computing compatible class memberships.

## A second bound from pair survival probabilities

Let $d_q=1/(k_q-1)$, $u_i=w_i p_i$, $m_c=\sum_{i\in c}u_i$,
$M=\sum_c m_c$ within each gate and set

$$
H=\sum_q d_q\sum_c m_c^2,\qquad
L=\sum_q d_q^2(M^2-\sum_c m_c^2).
$$

For a nonempty panel define

$$
\alpha=\frac{\prod_q(1+d_q)-1}{\sum_q d_q},\qquad
\beta=\frac{1-\prod_q(1-d_q^2)}{\sum_q d_q^2}.
$$

Then

$$
H-L=\sum_q A_q\le\operatorname{Var} Z\le\alpha H-\beta L.
$$

The equality follows by substituting $e_c=(1+d_q)m_c$.
For each ordered pair including the diagonal, divide the
joint survival probability by $p_i p_j$. The ratio is $AB$,
where $A$ multiplies $1+d_q$ over matching compatible
classes and $B$ multiplies $1-d_q^2$ over distinct compatible
classes. Any gate with an incompatible member contributes
one. Since $A\ge1$ and $0\le B\le1$,
$AB-1\le(A-1)-(1-B)$.

The ratio $(A-1)/\sum d_q$ over a nonempty subset increases
weakly on adjoining a positive factor $1+x$, since
$A\sum d_q\ge A-1$ by the product union bound
$1-A^{-1}\le\sum d_q$. The ratio $(1-B)/\sum d_q^2$
decreases weakly on adjoining $1-x$, since
$B\sum d_q^2\le1-B$ by expanding
$B^{-1}\ge1+\sum d_q^2$, with $B=0$ immediate.
Empty subsets contribute zero. Multiplying by $u_i u_j$
and summing proves the upper bound. For the diagonal replace
$\alpha u_i^2\sum_{q\text{ compatible with }i}d_q$ by its
exact contribution $w_i^2p_i(1-p_i)$ to sharpen it.

With raw weights alone use $m_c\le(1-1/k_q)n_c$ in $H$
and $m_c\ge n_c\prod_r(1-1/k_r)$ in the nonnegative
cross-products of $L$. Take the minimum of valid total
upper bounds. The pair bound and replacement bound can
favor different panels.

## Exact checks and limits

The [enumerator](gfn_family_four_bucket_variance24.py)
reuses the released residue classes and counts every draw
tuple. It compares exact first and second moments with the
histogram calculations. The replacement refinements were
added following the initial check on the same fixtures.
All 510 nonempty unit-weight sublists and both full lists
weighted 1 through 8 passed every inequality. The full
unit-weight results using the sign-weighted refinement are

| N | Draw tuples | Projection lower | Exact variance | Replacement upper |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 504 | 66487/63504 | 292487/254016 | 92327/72576 |
| 4 | 144 | 12823/10368 | 443/324 | 60797/41472 |

Two binary gates each dividing four rows into two pairs
have identical marginal counts $(2,2)$ and zero projection.
If the partitions agree the survivor count is zero or two
with equal probabilities, giving variance one. If they
cross, exactly one row survives and variance is zero.
The code checks both laws. Even identical sign-weighted
histograms cannot recover the interaction variance in
general.

The [released progression](gfn_family_four_even_census.py)
gave both archived SHA-256 digests. Floating-point
coefficients below describe each band separately.

| Bits | Gates | $\alpha$ | $\beta$ | $1-\prod_q(1-1/k_q)$ |
| --- | ---: | ---: | ---: | ---: |
| 32–36 | 289 | 1.113501990 | .999860042 | .191516038 |
| 36–40 | 4,569 | 1.111751006 | .999991468 | .188068031 |

~~~sh
/usr/bin/time -l nice -n 19 python3 -B gfn_family_four_bucket_variance24.py
~~~

On one low-priority M4 thread the initial run used .17 CPU
and .19 wall seconds. The extended run used .37 CPU and
.44 wall seconds. Peak RSS was 28,540,928 bytes. No GPU
or cloud allocation. The exact checks have no sampling
error. The independent uniform draw model still needs
calibration against deterministic targets. No predictor
was trained, no full tests removed and no discovery-rate
or proof-cost credit follows. The next test is to apply
the raw and sign-weighted bounds to a frozen released panel
and charge the actual histogram construction cost.
