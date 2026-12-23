# A bound with a new small rational multiplier at every gate

## Model

Follow the [nonlinear parameter protocol](bank_parameter.md).
Work modulo a TF28 candidate \(N>2^{n-1}\), \(n=332192807\).
Permit initially \(r_0\) arbitrary long units, even fitted using
the whole problem. Each of \(M\) more units satisfies
\[
 z_j=c_j\prod_{a<j}z_a^{w_{ja}},\quad
 w_{ja}\in\mathbb Z,\qquad \sum_a|w_{ja}|\le2.
\]
Require \(t=32\) outputs \(s_i z_{a_i}\) whose squares are
\(d_i=\pm\ell_i\) at distinct unit primes \(\ell_i<2^{192}\).
Each \(c_j,s_i\) is a rational unit with numerator and denominator
of absolute value at most \(2^H\), both coprime to \(N\).
All choices can be fitted on the successful path. A constant-only
output is already impossible since its cleared square has
nonzero magnitude below \(N\). A long unit computed by some
other operation can be counted as another arbitrary initial unit.

## Relations and height

Make an integer matrix \(A\) with gate rows \(e_j-w_j\) and
output rows \(2e_{a_i}\). The gate columns are independent by
triangularity. Retain them and extend to a column basis by
\(r\le r_0\) source columns. This preserves every row relation.
Assume \(r<t\), and set \(d=t-r\). The kernel lattice
\(\Lambda=\ker(A^\mathsf{T})\cap\mathbb Z^{M+t}\) has rank \(d\).
Write a nonzero relation as \((v,u)\) for gates and outputs.
Necessarily \(u\ne0\). Reading the gate columns in reverse
shows each \(v_j\) is divisible by \(2\gcd_i u_i\).

The element
\[
        R=\prod_j c_j^{v_j}\prod_i(d_i/s_i^2)^{u_i}
\]
is one modulo \(N\). It cannot equal one in \(\mathbb Q\).
Take an output with odd \(u_i/\gcd u\). The valuation at
\(\ell_i\), divided by \(\gcd u\), is odd, including when
that prime occurs inside arbitrary fitted rational coefficients.
The cleared difference is thus a nonzero multiple of \(N\),
of magnitude at most
\[
          2^{1+H\|v\|_1+(192+2H)\|u\|_1}.
\]
This argument needs no primality assumption on \(N\).

Scale output coordinates of the lattice by \(b=2/\sqrt3\)
and write \(D=\operatorname{diag}(I,bI)\) for this scaling.
With \(g\) the gcd of the maximal minors of the retained
matrix, the \(d\)-dimensional covolume satisfies
\[
 \operatorname{vol}(D\Lambda)=
 b^t\sqrt{\det(A^\mathsf{T}D^{-2}A)}/g,\qquad 2^r\mid g.
\]
For the formula, the complementary signed maximal minors
of a primitive integer kernel basis are the minors of \(A\)
divided by their gcd, up to overall sign. Indeed these two
lists are proportional by orthogonality and the complementary
minor identity, and the kernel is saturated so its own minors
have gcd one by Smith form. Scaling the kernel rows by \(D\)
multiplies each minor by \(b^t\) divided by the scale on its
complement. Sum the squares by Cauchy–Binet. Each maximal
minor of \(A\) needs at least \(r\) even output rows.

## Exact determinant bound by reverse elimination

Set \(G=A^\mathsf{T}D^{-2}A\). Its determinant is a sum of
squares of minors, separately convex in each \(w_j\) since
a minor is affine in the row. For an upper bound replace
one row at a time by a maximizer on the radius-two cross
polytope of earlier retained coordinates. Each nonconstant
gate now has just one parent with coefficient \(\pm2\).
A row with no available parent is constant. Dropped source
columns may also produce a zero output row, which only
reduces the number of active hits. All matrices here have
the same retained columns, even if a replacement loses rank.

The resulting dependencies form a forest. Each output
contributes 3 to the diagonal of its chosen node. Eliminate
gates in reverse order. With incoming total \(p\) the pivot
is \(1+p\), and the sole parent receives
\(h(p)=4p/(1+p)\) by the Schur complement. A source
contributes its final \(p\) directly to the determinant.
A zero source makes the determinant zero. Every positive
message is at least three.

For an active gate divide the pivot by four, leaving
\(p/h(p)\). If \(k\) incoming messages \(x_i\ge3\) meet
at a node, their sum \(p\) satisfies
\[
 \frac{p}{\prod x_i}=\sum_i\frac1{\prod_{j\ne i}x_j}
            \le k/3^{k-1}\le(2/3)^{k-1}.
\]
There are \(t'\le t\) nonzero hits and \(c\) active components
terminating at \(r\) sources and \(c-r\) gates without parents.
Summing \(k-1\) over active nodes gives \(t'-c\).
Multiplying the bounds cancels every internal message.
Each terminal gate still divides by \(h(p)\ge3\), and
inactive gates cost one each. Thus
\[
 \det G\le4^M3^{t'}(2/3)^{t'-c}3^{-(c-r)}
     \le4^M3^r2^{t-r},\qquad
 \operatorname{vol}(D\Lambda)\le 2^M(8/3)^{d/2}.
\]
The prime-researcher agent found this exact telescoping
bound and the common divisor after independently checking
the initial convexity and lattice argument.

## Short relation

For minimum spacing \(L\) on a \(d\)-dimensional lattice,
the sum of \(\max(0,1-2\|x\|^2/L^2)\) over a translate
is at most one. For \(k\) terms in its support, the sum
of pairwise squared distances is at least
\(k(k-1)L^2/2\) and at most \(k\sum_i\|x_i\|^2\).
Integrating over a fundamental cell gives Blichfeldt's
bound \(L\le\sqrt{2/\pi}\,\Gamma(d/2+2)^{1/d}
\operatorname{vol}(D\Lambda)^{1/d}\).
Cauchy–Schwarz now bounds the height exponent before
the extra sign bit by
\[
 B=\sqrt{\frac{16}{3\pi}}\,
 \Gamma(d/2+2)^{1/d}\,2^{M/d}
 \sqrt{M H^2+3t(192+2H)^2/4}.
\]
If \(B<n-2\) the nonzero multiple is too small.
For each fixed \(r\) the bound increases with the
gate count. All intervening ranks are checked separately.

| Maximum gates | Minimum free units at \(H=128\) | At \(H=192\) |
| ---: | ---: | ---: |
| 395 | 6 | 5 |
| 363 | 8 | 7 |
| 300 | 13 | 12 |
| 196 | 20 | 19 |
| 100 | 26 | 26 |
| 0 | 32 | 32 |

For one arbitrary parameter the first gate count left
open is 455 or 440 respectively. With no free units it
is 469 or 453. The nominal 395 slots already allocate
the entire selection price at the historical T4 rate.
A separate final squaring for each of 32 outputs leaves
363. The argument says nothing about how often a
composite exits early. A solver may also spend extra
time on rare primes. These bounds apply to the stated
representation of successful full banks, and give no
improvement to the direct median.

## Controls

Run `/usr/bin/time -l nice -n 15 python3 -B bank_forest.py`.
Raising to power \(2d\), bounding \(\pi\) by \(333/106\)
and \(355/113\), and using factorials for the gamma
factor permits rational comparisons. At 395 gates and
the last excluded ranks the upper exponents are
296,519,086 and 295,567,921 bits, respectively.
All 7,150 exact Gram determinants of two-gate systems
with one or two sources and three hits obeyed the bound.
There were 2,748 singular matrices and 72 equalities.
All 850 forests matched independent reverse elimination.
A planted square and division modulo 127 with gate
scales 2 and 5 and output scales 22, 44 and 63 gave 48
nontrivial rational relations, each one modulo 127.
