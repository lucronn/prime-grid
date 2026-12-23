# Many prime factors force the full dyadic rows to vanish

## Protocol · 2026-12-19

Consider the [fixed 31 construction](quadratic_line_radius_strip_singular_grid_ray.md)
and all primitive row answers on classes modulo \(2^s\),
including the one with \(N=-1\). Test whether many
distinct prime divisors of \(b\) equal to two modulo
three annihilate **all** unrestricted rows at once.
If so, compute the primitive answers from the much
smaller correction \(x^2+31y^2=8b\), tracking an
ideal class and an odd unit modulo sign. Check any
permutation caused by multiplication by \(31^2\).
Prove an explicit sufficient count, including the
losses for divided derivatives and for Hecke descent.
No exclusion of an unknown label by a heuristic.

* Test Hecke lowering for \(1\le d\le32,\ 3\nmid d\)
  on primes greater than three equal to two modulo
  three through 47, then fresh ones through 101.
  Compare exact coefficients through degree 128
  with lower powers divisible by the same exact
  power of two. Reject at one mismatch. Include
  split-prime controls on the same support.
* Compare the correction calculation at depths
  four through ten to direct positive representations
  for all eligible two- and three-factor products
  below 50,000 in the earlier sign test, at heights
  one and two. Include four-factor products below
  500,000 as a fresh check. Test the failure of
  dropping the height permutation. Compare with
  actual divisor parity on the eight earlier
  height-one rows and the two height-two controls,
  charging every visit. Small centers can lie below
  the proposed sufficient threshold.
* At limits 1,024, 4,096 and 16,384 first use the
  three existing centers. Record the depth certified,
  the count of odd classes and the answer at minus
  one at each depth. For the largest wheel also
  try the first 64 binary choices in the kernel of
  its sign matrix, using up to 64 spare columns.
  Select the first center meeting the count and
  giving an odd answer at minus one through depth
  seven, or report exhaustion. Count all attempts.
  Determine the achievable depth on a full TF25
  construction with known anchor costs. Bound
  storage and the growth of this particular method.
  One low-priority local thread, no target powers.

## An exact method for all dyadic children

Let \(b=1\bmod3\) be squarefree with the prime
representations in the [ray identity](quadratic_line_radius_strip_singular_grid_ray.md).
Set \(A_j=8b\,31^{2j}\) for \(j\ge1\).
At any depth \(s\ge4\) let
\[
 \begin{aligned}
 R&=2^{s-3},\quad d=R-1,\quad h=1+\lfloor d/2\rfloor,\\
 H&=\lfloor(h+5)/6\rfloor+\lfloor(h+1)/6\rfloor,\\
 M&=1+3d+v_2(d!)+d\lfloor\log_2(2d+3)\rfloor .
 \end{aligned}
\]
Suppose at least \(HM\) of the prime factors of
\(b\) equal two modulo three. For each residue
\(a\bmod2^s\), we have
\[
 \boxed{\displaystyle
 \bigoplus_{\substack{0<w<\sqrt{A_j},\ (w,186)=1\\
              A_j-w^2=a\bmod2^s}} f(A_j-w^2)
 =
 \#\{x,y>0:x^2+31y^2=8b,\
              31^{2j+1}y^2=a\bmod2^s\}\pmod2 .}
\]
Here \(f(N)=\tau(N)/2\bmod2\) on the positive
nonsquare class \(N=7\bmod24\). This bound on
the number of factors is sufficient. At depths
four and five the [sign](quadratic_line_radius_strip_singular_grid_ray.md)
and [cubic moment](quadratic_line_radius_strip_singular_grid_jet.md)
calculations give stronger results with few factors.

### From an individual residue to derivatives

First include \(31\mid w\). Put \(c=A/8\), with
\(A=8b\,31^{2j}\) or \(8b\,31^{2j-2}\), and
\(Q=e^{2\pi i\tau},\ \tau=3z,\ q=e^{2\pi iz}\).
Set \(e=\eta(\tau),\ D=24Q\,d/dQ\).
The [Euler marker](quadratic_line_radius_strip_singular_grid_telescope.md)
is \(e^7\bmod2\), with exponent \(N/8\) in \(q\).
The terms of \(e\) are signed \(Q^{w^2/24}\)
for \(w>0,\ (w,6)=1\), with one occurrence each.
A compatible condition on \(A-w^2\bmod2^s\)
is exactly \(t=(w^2-1)/24=a'\bmod R\) for one
\(0\le a'<R\). Incompatible residues give zero.
By Lucas, the required unrestricted row is the
coefficient at \(q^c\) of
\[
 e^7 \binom{(D-1)/24+R-1-a'}{d}e\pmod2.
\]
This binomial is odd exactly when the lowest
\(\log_2 R\) bits of its argument are all ones.

Expand the polynomial in \(D\). Its denominator
at two costs at most \(3d+v_2(d!)\) bits.
Let \(E_i=E_i(\tau)\) be the normalized Eisenstein
series. The derivative rules are
\[
 De=eE_2,\quad DE_2=2(E_2^2-E_4),\quad
 DE_4=8(E_2E_4-E_6),\quad DE_6=12(E_2E_6-E_4^2).
\]
Thus the remaining monomials are
\(E_2^a P\) with \(P=e^8 E_4^i E_6^l\) of
weight \(k=4+4i+6l\), and \(k+2a\le4+2d\).
To remove one \(E_2\), expand
\((D/2)(E_2^{a-1}P)\). Its leading term
is \((k+a-1)E_2^aP\). All other terms have
smaller \(E_2\)-degree and integral multipliers.
The divisor \(k+a-1\le2d+3\) for \(a\ge1\)
costs at most \(\lfloor\log_2(2d+3)\rfloor\)
bits per step along any branch. Derivatives
\(D/2\) on the resulting integral powers of
\(q\) multiply coefficients by \(4c\).
After at most \(d\) steps a common 2-adic
denominator \(2^{M-1}\) suffices. It is enough
that every \(P\) have coefficient at \(c\)
divisible by \(2^M\).

### A strictly decreasing filtration

Write \(U=\eta(\tau)^8\).
It has weight four and character \(\psi\)
on the full modular group with
\(\psi(S)=1,\ \psi(T)=\exp(2\pi i/3)\).
This factors through reduction modulo three.
Indeed the quotient of the projective modular
group by \(T^3=1\) is the \((2,3,3)\) triangle
group of order twelve and surjects onto
\(\mathrm{PSL}_2(\mathbb F_3)\) of the same
order. For \(r=1,2\) let \(V_{k,r}\) be the
holomorphic forms of weight \(k\) with multiplier
\(\psi^r\), using the coordinate \(\tau\).
Division by \(U^r\) gives the ordinary full-level
space of weight \(k-4r\), since the first possible
exponent at infinity is \(r/3\) and eta has no
zeros inside. A basis in integral \(q\)-expansions
has one entry
\[
             U^{r+3i} E_4^a E_6^b
 \quad (a\ge0,\ b=0\text{ or }1,\ 4(r+3i)+4a+6b=k)
\]
for each allowable \(i\ge0\). This follows from
the full-level basis using \(\Delta=U^3\), or
successively removing the constant term and
dividing by \(\Delta\). Distinct first exponents
\(r+3i\) and leading ones ensure any integral
form has integral coordinates. Modulo two the
basis reduces to the powers \(U^{r+3i}\).

At a prime \(l>3\), use the operator
\[
 T_l F(\tau)=l^{k-1}F(l\tau)+
      l^{-1}\sum_{i=0}^{l-1}F((\tau+3i)/l).
\]
On \(q\)-coefficients it takes \(a_n\) to
\(a_{ln}+[l\mid n]l^{k-1}a_{n/l}\).
It sends \(V_{k,r}\) into \(V_{k,lr\bmod3}\).
For details, the upper triangular representatives
of determinant \(l\) above give the usual right
permutation by any \(\gamma\in\mathrm{SL}_2(\mathbb Z)\),
with integral left factors of determinant one.
Modulo three all representatives are projectively
the same diagonal \(\operatorname{diag}(l,1)\).
Conjugation by it sends \(T\) to \(T^l\)
and \(S\) to \(\pm S\) modulo three. Thus every
left factor has character \(\psi(\gamma)^l\).
Holomorphy at the sole cusp follows from the
coefficient formula. This also gives preservation
of the integral lattice, including after division
of an even form by two.

For \(l=2\bmod3\), evaluate \(T_l U^e\bmod2\)
**at weight \(4e\)**. The coefficient formula
modulo two is independent of the positive weight
here. Exponents in the reduced basis are at most
\(e\) and congruent to \(le\bmod3\), which is
different from \(e\bmod3\). So each term has
strictly smaller degree. Also
\(U=qE(q^{24})\bmod2\), supported on one modulo
24. If \(e\) is odd the result has odd support,
and for even \(e\) the operator commutes modulo
two with squaring by the coefficient formula.
Thus each remaining power has exactly \(v_2(e)\)
factors of two in its exponent.

In a chain of reductions \(e\le h\), the odd
part visits only positive integers prime to six,
in strictly decreasing order. There are \(H\)
such integers through \(h\). Every block of \(H\)
operators sends the integral lattice into twice
the integral lattice. Repeating \(M\) times gives
divisibility by \(2^M\). All the chosen primes
divide \(c\) exactly once, so at the complementary
index \(c/\prod l\) their operator product gives
precisely the desired coefficient at \(c\).
This proves vanishing of **every** unrestricted
residue parity at each of the two heights.

### Removing multiples of 31

For \(w=31t\) write \(L=A_{j-1}-t^2\). The
divisor formula gives
\(f(31^2L)=f(L)+[L=31z^2]\) modulo two.
The lower unrestricted term vanishes on the
residue \(31^{-2}a\). In the correction equation
\(t^2+31z^2=8b\,31^{2(j-1)}\), both coordinates
are divisible by 31 at each remaining positive
height. Descent leaves \(x^2+31y^2=8b\) with
original label \(31^{2j+1}y^2\), proving the
boxed formula. Since \(v_2(31^2-1)=6\), dropping
the height multiplier can fail from depth seven.

### Computing the correction

Use the [ideal orientation](quadratic_line_radius_strip_singular_grid_ray.md)
at two. Modulo \(m=2^{s-1}\) take the unique
odd root \(r\) of \(r^2-r+8=0\) lifting one
modulo two and the unique odd cube root \(z\)
of \(r\). Cubing is invertible on the unit
group. For an ideal \(I\) coprime to the odd
embedding's prime, take the signed residue of
the cube root of a generator of \(I^3\). It is
multiplicative modulo sign. Its value on the
chosen prime above two is \(z\). For the two
orientations over \(q=2u^2+uv+4v^2\) use
\[
       t_q=z(u+4v/r),\qquad q/t_q\bmod m .
\]
These follow from \((2u+v(1-r))^3r/8\)
and its norm \(q^3\).

Start with class one and value \(z\), then add
class \(+1\) or \(-1\) and multiply by the
corresponding value for each factor. Count
modulo two. For final class zero and value \(B\),
the positive trace is \(x=\pm(B+2b/B)\bmod m\).
Its square is well-defined modulo \(2^s\).
Return the parity set of
\(31^{2j}(8b-x^2)\bmod2^s\). The group of units
modulo sign is cyclic of order \(R\), generated
by five. Three packed binary rows of length \(R\)
therefore suffice, with two rotated inputs per
row per factor. The signed logarithm table and
the factor list are additional.

## Checks and a seven-bit center

The [replay](quadratic_line_radius_strip_singular_grid_tower.py)
gave these sufficient counts.

| \(s\) | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(HM\) | 6 | 20 | 54 | 396 | 1,530 | 7,568 | 31,878 | 142,244 | 607,410 | 2,622,456 | 11,165,022 |

All 286 inert and 242 split-prime finite Hecke
checks passed. The split checks are additional
controls. The proof uses only the inert ones.
For 72 two-factor, 49 three-factor and 42 fresh
four-factor products, all 2,282 norm checks
agreed. Omitting the height permutation would
change 1,141. On the ten earlier miniature rows,
27,115 visits across both coarse classes gave
3,601 primes and 413 other marks. Applying the
correction alone below the proved factor count
failed on zero, zero, five and ten full support
comparisons at depths four through seven and
on every comparison at depths eight through ten.

Use the original stock, anchors and highest-bit
basis from the [sign replay](quadratic_line_radius_strip_singular_grid_ray.py).
A pair below gives the number of classes with
odd parity followed by whether minus one is
among them. All heights satisfy the symbolic
\(2X<A_j<2^{12}X\) bounds.

| Wheel limit | Factors equal to two modulo three | \(s=4\) | \(s=5\) | \(s=6\) | \(s=7\) |
| ---: | ---: | --- | --- | --- | --- |
| 1,024 | 38 | 1 yes | 1 yes | | |
| 4,096 | 150 | 1 yes | 1 no | 5 yes | |
| 16,384 | 514 | 1 yes | 1 no | 5 no | 11 yes |
| 16,384, ninth choice | 464 | 1 yes | 1 yes | 7 yes | 7 yes |

At 16,384 the basis completes after 1,908 stock
positions. Set the next six free bits in binary
order, starting with zero, and solve the same
system after subtracting their contributions.
The first success through seven bits has only
zero-based index 1,911 forced among those six.
There are 938 factors, 23,598 bits in \(b\),
\(b\bmod10^{12}=735468247691,\ j=33524026\).
The exact odd residues of \(N\bmod128\) are
\(7,39,47,79,87,119,127\).

The [independent replay](quadratic_line_radius_strip_singular_grid_tower_check.py)
checked both 16,384 solutions by direct multiplication
of the cube generators, tracking both quadratic
coordinates modulo 64. It exhausts the possible
cube roots of the required norm, avoiding signed
logarithms. It confirmed both parity sets, all
1,897 negative wheel symbols, the factor counts
and \(4.83702734<\log_2(A_j/X)<5.83702735\)
on the ninth choice. This independently checks
the correction and inputs. The proof above is
needed to transfer it to the primitive row.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_tower.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_tower_check.py
~~~

The main run used 1.00 M4 CPU seconds, 1.06 wall
seconds and 51,249,152 bytes peak RSS. The independent
check used .58 CPU seconds, .62 wall seconds and
36,814,848 bytes peak RSS.

### A limit on polynomial masks

A prime-researcher supplied the following check
against simply lowering the differentiation order.
For \(0\le i<R\), pick \(w_i\) prime to 186 with
\(t_i=(w_i^2-1)/24=i\bmod R\). The unit square
condition at two and CRT at three and 31 give
such representatives. One may choose \(w_i\)
below \(744R\). For each fixed \(i\),
\[
 v_2\left(\prod_{j\ne i}(t_i-t_j)\right)
 =\sum_{k=1}^{\log_2 R}(R/2^k-1)=R-1-\log_2 R.
\]
If an ordinary polynomial in this **integral**
variable has integral values here and selects
one class modulo two, reduce it by the monic
polynomial with these roots. Lagrange interpolation
gives the top remainder coefficient as a sum of
the \(R\) values divided by their respective
products above. Exactly one numerator is odd,
so its valuation is \(-(R-1-\log_2 R)\).
This forces degree at least \(R-1\) and that
much denominator exponent even at higher degree.
Adding a coarser mask changes an even number of
values, preserving the bound. The binomial attains
both bounds in \(t\). This limits termwise
polynomial masks, leaving identities for a
particular coefficient open.

At the required \(s=117510945\) the sufficient
factor count and the packed rows are infeasible.
Even the filter's \(R=2^{117510942}\) exceeds
the bit capacity of a target-sized \(b\).
At \(s=14\) the stated count alone takes more
than 279 million bits with all factors above TF25.
The next construction prices the smaller depth
obtainable together with the full sieve.
