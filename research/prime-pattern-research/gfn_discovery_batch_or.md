# A lower bound for one shared formal power test

A single yes/no answer can cost almost as many scalar products as a
separate squaring chain on every input. For **independent formal
inputs over the complex numbers**, the one-sided test below needs at
least **528,541,004,471,215 products or quotients** at the current
primary quota, even allowing \(2^{64}\) zero tests. The gap from the
sum of the minimum binary squaring counts is under 45 operations per input.

The scope matters for the [current campaign](gfn_discovery_prefix42.md#result-at-matched-odds).
It starts from the same witness 3 in different residue rings. This
bound applies to proposals for a universal scalar formula accepting
independent witnesses. It gives no elapsed-time estimate for that
fixed-witness computation.

## Model and result

Let \(m\ge1\), \(D_i\ge1\) be integers. On each \(x\in\mathbb C^m\)
a detector must flag the batch whenever

\[
                 x_i^{D_i}=-1\quad\text{for at least one }i.
\]

It can flag additional inputs. Require rejection on the generic path,
meaning the path followed over the rational functions in independent
indeterminates \(x_1,\ldots,x_m\). This excludes the constant detector
that flags every batch. Zero tests on affine forms can branch
adaptively. Allow arbitrary constants and affine combinations of
inputs and earlier gate values for free, with all intermediate values
available for reuse.

Along the finite generic path let \(s\) count binary products and
quotients of affine forms. Let \(h\) count the nonidentically zero
affine forms tested for zero, including every division denominator.
An already guarded denominator can reuse its test. Repeated forms
can be counted once. A denominator must be nonzero when the division
executes. Then

\[
              \boxed{\displaystyle
              \prod_i D_i\ \le\ 2^s {m+s+h\choose m}.}
\]

The [earlier Gaussian calculation](gfn_gaussian_linear.md#counting-lifts-over-the-complex-numbers)
counted the inverse images of many outputs. A batch detector may
reveal only one bit, so the proof here counts critical points of a
single auxiliary polynomial. It permits nonlinear mixing between
inputs, unlike the private part of the [shifted power model](gfn_discovery_shared_chain.md#unlimited-access-to-shifted-powers).

## Reducing a decision path to one polynomial

Write \(g_j\) for each nonlinear gate, \(A_j,B_j\) for its two
affine inputs, and \(L_\ell(x,g)\) for the \(h\) tested forms.
The gate equations are triangular in the \(g_j\),

\[
 Q_j=g_j-A_jB_j=0\quad\text{or}\quad Q_j=g_jB_j-A_j=0.
\]

Use the open set on which all the \(L_\ell\) are nonzero. There the
gates are defined uniquely, the graph Jacobian in \(g\) is invertible,
and the detector follows the generic path. Tests identically zero as
rational functions still vanish wherever the preceding divisions are
defined.

Choose positive integer weights \(b_\ell\) so that

\[
                F(x)=\prod_\ell L_\ell(x,g(x))^{b_\ell}
\]

is a nonzero polynomial containing **every** hyperplane
\(x_i=\zeta\), \(\zeta^{D_i}=-1\), in its zero set. To see this,
start with one copy of every test. Substitute gates in reverse order.
At a quotient \(g_j=A_j/B_j\), add \(k+1\) copies of \(B_j\) before
substituting, where \(k\) is the current polynomial degree in \(g_j\).
The denominator uses only earlier variables, so substitution clears
all fractions and leaves at least one factor \(B_j\). Multiple uses
of the same denominator simply increase its weight. The product is
nonzero as a rational function by the generic path definition.

At a generic point of any required hyperplane, either a denominator
first vanishes or all divisions remain defined. In the former case
the spare factor survives evaluation through all earlier gates. In
the latter case a tested form must vanish, since otherwise the
detector would reject. Thus the polynomial vanishes on each whole
hyperplane, and is divisible by \(\prod_i(x_i^{D_i}+1)\). Its nonzero
set agrees with the open set above by the same first-denominator
argument. The weights are auxiliary constants and their powers never
need to be evaluated by the detector.

## Simultaneous isolated solutions despite extra zeros

Take each of the \(\prod_iD_i\) tuples \(\zeta\) of simultaneous
roots. Every monomial of \(F(\zeta+u)\) contains every \(u_i\).
Choose the **same** integer weights
\(w_i=(1+\deg F)^{i-1}\) for all tuples. Distinct monomials have
distinct weighted degrees by positional notation. For the least
weighted degree \(e\) at this tuple put

\[
       G_t(y)=t^{-e}F\bigl(\zeta+(t^{w_i}y_i)_i\bigr).
\]

This is polynomial in \(t,y\), and \(G_0=c y^\alpha\) with
\(c\ne0\) and every \(\alpha_i\ge1\). Both \(e\) and \(\alpha\)
can depend on the tuple. The system
\(\partial_iG_t-G_t=0\) has at \(t=0\) the solution \(y=\alpha\)
with \(G_0(\alpha)\ne0\). Its Jacobian there is diagonal with
entries \(-G_0(\alpha)/\alpha_i\). The implicit function theorem
gives nearby isolated solutions for all sufficiently small \(t\),
still with \(G_t\ne0\). There are finitely many tuples, so choose
one common nonzero \(t\) making all these solutions distinct in
the original coordinates, in disjoint neighborhoods of the tuples.

Consequently the **same** system in \(x\),

\[
        \partial_i F/F=t^{-w_i},\qquad 1\le i\le m,
\]

has at least \(\prod_iD_i\) isolated solutions in the open set.
This step allows arbitrary multiplicities and extra factors of
\(F\), even factors that vanish at every simultaneous root.

## Counting with two groups of variables

Use \(m+s\) primal variables \(z=(x,g)\) and \(s+h\) additional
variables, the multipliers \(\lambda_j\) and reciprocals \(u_\ell\).
Write \(a_i=t^{-w_i}\). Impose the \(s\) gate equations and

\[
  u_\ell L_\ell(z)=1,\qquad
  \sum_\ell b_\ell u_\ell\nabla_z L_\ell
       -\sum_j\lambda_j\nabla_z Q_j=(a,0).
\]

The \(g\) entries uniquely determine the multipliers because the
diagonal entries of the gate Jacobian are 1 or nonzero denominators.
Differentiation along the graph eliminates the \(Q_j\) terms and
gives precisely the logarithmic derivative equations. Conversely,
each of the isolated solutions has a unique lift, which is isolated
since all the inversions are valid in a neighborhood.

The first \(s\) equations have bidegree at most \((2,0)\). The
remaining \(m+s+h\) have bidegree at most \((1,1)\), including
the multiplier terms because the \(Q_j\) are at most quadratic.
Homogenize separately in the two groups. The multihomogeneous
Bézout bound on isolated solutions is

\[
 [U^{m+s}V^{s+h}]\,(2U)^s(U+V)^{m+s+h}
             = 2^s {m+s+h\choose m}.
\]

For the coefficient count one can specialize each equation to a
product of generic linear factors of the corresponding groups.
Each quadratic offers two choices of primal factor. Exactly \(m\)
of the remaining equations must contribute a primal factor and
all others a dual factor. Each choice gives a transverse point.
The projective product counts the generic intersection, which
bounds the isolated affine solutions even when the given system
has other positive-dimensional components.

## Size at the current quota

For the [five-variable plan](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold)
write \(E_i=C_i^{2^{21}}/(2W_i)\). The full sign test is
\((3^{E_i})^{W_i}=-1\) modulo the candidate. Replacing the witness
by a formal variable gives \(D_i=E_iW_i\). Even if the input
corresponds to a supplied \(3^{W_i}\), the remaining exponent
\(D_i=E_i\) satisfies \(\lfloor\log_2D_i\rfloor\ge332,192,429\)
on the priced grid. Use that smaller floor for all 1,591,069
primary tests. This gives \(B=528,541,075,816,601\) as a lower
bound on \(\sum_i\log_2 D_i\).

The left side of \(s+\log_2{m+s+h\choose m}\ge B\) increases in
\(s\) and \(h\). The [checker](gfn_discovery_batch_or.py) brackets
the first possible \(s\) at each probe ceiling with 192-bit Arb.
The margins are in bits at the preceding and chosen integer.

| Probe ceiling including denominators | Minimum \(s\) from the bound | Previous margin | Chosen margin | \((B-s)/m\) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 528,541,028,482,089 | −.930891 | +.069109 | 29.7501 |
| \(2^{64}\) | 528,541,004,471,215 | −.880393 | +.119607 | 44.8412 |

An independent 78-digit Decimal calculation used
\(\log(r!)=(r+1/2)\log r-r+\log(2\pi)/2+\epsilon_r\),
\(0<\epsilon_r<1/(12r)\), bounding \(2\pi\) between 6.28 and
6.29 after cancellation. For one probe the adjacent margins lay
in (−.932,−.930) and (.068,.070). With \(2^{64}\) probes they
lay in (−.882,−.880) and (.118,.121). Both crossings agreed.

These are necessary counts in the model. The floor \(B\) counts
binary squarings after the leading bit, with no price for extra multiplications,
data movement, screening, or independent verification. The bound
does not assign a runtime to a scalar gate.

## Limits and controls

* On a common input \(x_i=x\) the required union is the zero set
  of \(\operatorname{lcm}_i(x^{D_i}+1)\) in one variable. Equal
  exponents can share everything. Even \(x^3+1\) divides \(x^9+1\).
  The independent Cartesian grid in the proof disappears.
* A product-ring operation can perform many scalar operations at
  once. The argument gives no charge for a CRT operation, a
  modulus-specific identity, an equality on a finite list, or a
  check exploiting the fixed witness. The [earlier common exponent
  calculation](gfn_common_multiple.md#common-exponent-and-its-limits)
  treats a particular shared-modulus strategy.
* The proof uses characteristic zero. In characteristic 5,
  \(F=(x^2+1)^5\) has two distinct zeros and identically zero
  derivative. The logarithmic derivative system then has no
  solution for nonzero target, even though the original roots
  are simple in \(x^2+1\). A check required only on finite-field
  points also need not vanish on whole complex hyperplanes.

For a small replay use \(p=x^2+1,\ q=y^3+1\). Flag a zero of
\(p\), then \(q\), then \((p+q)/p\). The first check guards the
division. Weights \(2,1,1\) give \(F=pq(p+q)\). Over the 9,409
pairs modulo 97 there were 479 required flags, 110 extra flags
and 8,820 points in the open set. Dropping the extra denominator
factor missed 188 required flags. Omitting the denominator's
contribution in the adjoint equation failed at 8,726 open points.
The corrected equations matched direct differentiation everywhere
on that set.

At all six simultaneous roots the same weights \(w=(1,9)\) give
\(e=11\) and \(\alpha=(2,1)\). Lifting the translated system
through degree 20 made both original residuals vanish modulo
\(t^{32}\). This finite arithmetic checks the local identities
where the Jacobian is invertible. The complex proof supplies the
general result. Another 64 small cases matched explicit choices
of factors against the binomial coefficient.

Run `python -B gfn_discovery_batch_or.py` in the [pinned offline
environment](gfn_discovery_prefix42.md#reproduction). The local
single-threaded M4 run took .08 CPU seconds and .11 elapsed seconds
with 30,310,400 peak resident bytes. All checks use small degrees
or logarithms of counts.
