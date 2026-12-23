# Exact linear compression of a signed progression word

## Protocol · 2026-12-18

Test whether a common linear recurrence in the start or
a short separated sum of start and step functions can
acquire the [three geometric words](quadratic_line_radius_strip_direct.md).
Use the original modulus, both signs and the exact
positive label cutoff. Try to force a triangular
submatrix of the unweighted cyclic shifts from one
marked argument. Carry its rank through the geometric
mask on **every** step, and through the full two-input
matrix even for one binary linear projection. Require
a bound for the final response, after summing the taps.

* Use \(m=2837000\) primes seven modulo eight between
  \(2^{24}\) and \(2^{28}\) outside \(A\). Try first
  powers and equal-weight bit vectors with one lift
  per vector. Charge every possible simultaneous
  exceptional lift in both directions. Price explicit
  use of all the terms even at one bit each.
* At \(a=53,59,61\), \(L=1\) and primes 7, 23, 31, 47
  choose the first positive odd argument giving a prime,
  then take its negative representative. Test all six
  weight-two vertices and all sixteen lift choices for
  each ordered pair. Check the residue law, the mean
  bad-neighbor estimate and a direct selection. Require
  examples where divisibility at first power alone
  leaves a higher lift and no valuation-one witness.
* In the order-five group over the field of 16 elements
  test all signed symmetric masks with empty center for
  periods 7 and 11. Also use direct positive-point tapes
  at \((a,L,Q)=(7,1,13),(9,1,23),(11,7,7)\).
  Check lengths two and four at every stride by cyclic
  ranks and the full response matrix by direct elimination.
  Try all 15 nonzero binary projections with at least one
  active nonconstant position. Test a bad period divisible
  by five and an unweighted even mask as controls.
  No production powers or accelerators. Use one low-priority
  thread and small exact matrices.

## A large family of linearly independent shifts

Use \(X=2^{166096417}\), \(A=X-1\), the 755,450-bit
wheel \(L\) and the original signed
[strip period](quadratic_line_radius_strip.md) \(Q\).
Put \(Y=A/(L\sqrt X)\), \(Y_c=(1-2^{-27})Y\), and
\(N_y=A^2-XL^2y^2\). Write \(c(j)\) for the coefficient
of \(\Delta^9\) or \(\Delta^{17}\) at \(N_y\) for
\(y=1+2j\bmod2Q\) represented in \([-Q,Q)\), zero
outside \(|y|<Y\). The [two forms](quadratic_line_radius_euler_sources.md)
give identical binary values, every prime gives one,
and \(c(j)=c(-1-j)\). The argument below also works
for the true core-prime indicator. It uses no
conjecture about the distribution of primes.

Let \(r\) denote the rank of \((c(i-j))_{i,j\bmod Q}\)
in characteristic two. If the tape is nonzero then
\[
                         r>2^{2835976}.
\]
In particular the assumed prime mean is more than
enough. If the tape vanishes, there are no core primes.

### A local zero with a charged exception

Take \(m=2837000\) distinct primes \(p_i=7\bmod8\)
between \(2^{24}\) and \(2^{28}\) and outside \(A\).
The [Chebyshev bound](quadratic_line_radius_euler_minor.md)
gives more than
\[
 \frac{(2^{28}-2^{24})/4-2.072(2^{14}+2^{12})}
      {28\cdot .693148}>3239471 .
\]
Fewer than 9,970 divide \(A\) by the
[reciprocal sum bound](quadratic_line_proth_density.md)
\(\sum_{p\mid A}1/p<.00003714\). All are outside the
wheel. The polynomial \(N_y\) has two distinct simple
roots at each chosen prime since \(X\) is a square
modulo it. At valuation one both positive counts
vanish. Indeed \(-1\) and \(-2\) are nonsquares there,
so either represented norm divisible by \(p_i\) would
have both coordinates divisible by \(p_i\).
A prime label in the positive interval exceeds \(5X\)
and cannot have such a divisor either.

Take any marked \(y_0<0\) by sign symmetry and
\(j_0=(y_0-1)/2\). For each \(p_i\) choose a root
\(r_i\ne y_0\bmod p_i\). Write \(P=\prod_i p_i\).
For every binary vector \(v\) of weight \(m/2\), let
\[
 H_v\bmod p_i=v_i(r_i-y_0)/2,\qquad 0\le H_v<P,
 \qquad h_v=H_v+P t_v ,
\]
where the \(t_v\)'s are independent uniform integers
in \([0,2^m)\) for an existence proof. The \(H_v\)'s
are distinct. The total displacement in \(y\) between
any two vertices is bounded by
\[
 2|h_v-h_w|<2^{29m+1}=2^{82273001}
                 <2^{-27}Y.
\]

For the ordered pair \(v,w\), let \(I\) be the set
where \(v_i=1,w_i=0\), of size \(k\ge1\). Every such
prime divides \(N_{y_0+2(h_v-h_w)}\). If even one
has valuation one it forces a zero whenever the
argument is represented without cyclic wrap. For
fixed \(t_w\), lifting the root at \(p_i\) to \(p_i^2\)
fixes exactly one residue of \(t_v\bmod p_i\).
Indeed the change in the argument is \(2P\) per unit,
and the derivative at the root times \(2P/p_i\)
is a unit. By CRT the chance of simultaneous exceptional
lifts at all \(k\) positions is at most
\[
                 1/\prod_{i\in I}p_i+2^{-m}
                    \le2^{-24k}+2^{-m}.
\]
The last term charges the finite endpoint, even for
a system with modulus larger than the lift interval.

### Retaining the main diagonal

Join two vertices if either direction is exceptional.
For fixed \(v\) there are \(\binom{m/2}{k}^2\) choices
at a given \(k\). The expected degree is at most
\[
 2\left(\sum_{k\ge1}\binom{m/2}{k}^{\!2}2^{-24k}+1\right)
 \ \le\ 2\left((1+2^{-12})^m+1\right).
\]
The last comparison takes the square of the sum at
\(2^{-12}\). Since \(m/4096<1000\log2\), some
realization has average degree plus one below
\(2^{1002}\). Randomly ordering its vertices and
keeping each vertex earlier than all its neighbors
gives an independent set of size at least the sum
of the reciprocal closed degrees. By convexity this
is at least the number of vertices divided by one
plus the average degree. There are at least
\(2^m/(m+1)>2^{m-22}\) vertices, leaving more than
\(2^{m-1024}\).

Restrict the cyclic matrix to rows \(j_0+h_v\) and
columns \(h_w\) on that set. The diagonal is one.
For \(h_v>h_w\), the argument
\(y_0+2(h_v-h_w)\) lies strictly between \(-Y\)
and \(Y\). Its bit is zero by the valuation witness.
Ordering by \(h_v\) gives a triangular matrix of
the claimed size. For a core mark both directions
are inside the full signed interval, giving an
identity matrix. The lift choices and this vast
matrix are never constructed at production scale.

An independent prime-researcher checked the lift
probabilities, signs, degree inequality and no-wrap
argument. For a **core** mark the same reasoning even
permits all \(2^m\) vectors ordered by weight, breaking
ties lexicographically. Require a zero only from the
later vector toward the earlier one. At Hamming
distance \(d\) the later vector has \(k\ge d/2\)
positive switches. The mean degree plus one is at
most \((1+2^{-12})^m+2<2^{1001}\). Both directions
are in range, so this ordering gives triangular
rank \(>2^{m-1001}\) without using the weight layer.

## After the final sum

For \(T=2^{20},2^{21},2^{22}\) take the fixed
64-bit tag of order \(2^{32}+1\). The complete
answer at intercept \(a\) and step \(b\) is
\[
              M(a,b)=\sum_{k=0}^{T-1}\alpha^k c(a+kb).
\]
There are two distinct linear restrictions on a
possible evaluator.

**Recurrence in the start.** For every \(b\), the
mask \(G_T(\alpha S_b)\), \(S_b c(a)=c(a+b)\),
is an invertible cyclic operator. Indeed in characteristic
two \(G_T(z)=(1+z)^{T-1}\), and the order of every
eigenvalue of \(S_b\) divides \(Q\), coprime to the
order of \(\alpha\). The mask commutes with every
translation. Hence the cyclic shifts of \(M(\cdot,b)\)
span a space of exactly dimension \(r\). A homogeneous
constant-coefficient linear recurrence across the
entire cyclic sequence of starts must have order
at least \(r\), even if the coefficients depend on
the fixed stride. A relation of smaller order would
express all successive shifts in that smaller span.

**Separation across start and step.** Enlarge the
field to include a primitive \(Q\)-th root \(\zeta\).
This preserves rank since \(Q\) is odd and the
Fourier change of basis is invertible. Let
\(c(j)=\sum_u c_u\zeta^{uj}\). The support \(S\)
of \(c_u\) has size \(r\) by diagonalizing the
circulant. The zero frequency vanishes because the
two signs pair off and the self-opposite site is
empty. For any fixed weights \(w_k\) the transformed
matrix has entries
\[
             \widehat M_{u,v}=c_u\sum_{k:\,ku=v\bmod Q}w_k.
\]
For \(u\in S\) every \(ku\) in the sum is distinct
as \(k\) varies. Indeed all nonzero differences of
positions are units, even if \(u\) itself is a
nonunit. Delete column zero. If \(s\) of the
weights at \(1\le k<T\) are nonzero, every row has
at most \(s\) active columns. Any single such \(k\)
is a unit and gives \(r\) distinct active columns as
\(u\) varies. A row basis must cover all these columns.
Thus for \(s>0\)
\[
                \operatorname{rank} M\ge r/s
                 \ge r/(T-1)>2^{2835954}.
\]
This applies to the full word and to every nonzero
binary linear projection of that word. For the latter
take \(w_k\) to be the projection of \(\alpha^k\).
The order \(2^{32}+1\) cannot divide \(2^d-1\)
for any proper divisor \(d\) of 64, all at most 32.
Thus the first 64 positive powers form a binary
basis, guaranteeing \(s>0\). With a core mark the
stronger rank above gives \(>2^{2835977}\) here.

An exact representation as \(\sum_{i=1}^R f_i(a)g_i(b)\)
over the field requires at least this many terms.
Explicitly reading even one bit per term at 320 decimal
GB/s would take more than \(2^{2835887}\) years.
This excludes explicit short separated sums and
the specified linear recurrence. It leaves open
nonlinear evaluation, structured summation that
avoids visiting every term, a restriction to a subset
of draws, and approximations with a charged error rate.

## Checks

The [replay](quadratic_line_radius_strip_rank.py)
used .67 user and .07 system seconds, .81 wall
seconds and 59,457,536 bytes peak RSS on the M4.
The small centers were \(-7,-1,-17\). Of 23,040
ordered crossings, 1,064 had only exceptional lifts
at the specified positive switches. All 1,440
conditional CRT checks passed. With the fixed lift
equal to vertex number, greedy selection retained
four, four and six of the six vertices respectively.

All 86 response matrices, 902 individual cyclic ranks
and 946 projected matrices passed. In 80 nonempty
cases dropping the weight annihilated the zero-step
sequence. At the bad period five the length-two mask
at step one lost rank. The trials use actual small
prime diagonals and direct positive counts or synthetic
symmetric inputs. They supply no density estimate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_rank.py
~~~
