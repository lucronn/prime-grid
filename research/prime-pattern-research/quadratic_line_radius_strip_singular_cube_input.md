# The binary Euler answer across a cut in the start bits

## Protocol · 2026-12-19

Use the [independent starts](quadratic_line_radius_strip_singular_homogeneous_iid.md)
with \(J=2^{166098000},\ B=2^{166097000}\), the same
wheel, and underlying offsets through \(2^{46}-1\).
Consider one arm at every stride \(RS\) with \(R=2^k\),
\(0\le k\le24\), offset \(aS\) with \(0\le a<R\),
and each legal length \(1\le n\le2^{22}\).
Split the start integer after its 1,000 low bits.
Seek an exact rank obstruction on the **final binary
coefficient** over fully legal draws, including all
off-diagonal cancellations.

* Predict that more than .8399 of uniform strides
  have a prime \(2^{80}<p\le2^{500}\) dividing
  \(S/m\) exactly once. Use the finite Mertens product
  and Bonferroni through even degree 20. At each such
  stride predict rank at least \(p-n+1\) under
  Dirichlet GRH. Allow every prime residue modulo 24.
  Check the square exceptions, loss of start bits,
  reduced moduli and endpoint errors explicitly.
* Test the common gcd screen. Seek a separate proof
  that for **every stride** the larger rank of two
  adjacent length answers exceeds \(2^{498}\), even
  after this screen. Check the cost of explicitly
  realizing either rank and the effect of removing
  composite markers on the obstruction.
* At toy heights 17, 18, then fresh 19, 20 use
  \(m=3\cdot2^h,\ J=2^{22}\), seven low start bits,
  \(p=7\) in the stride and 11 absent. Test \(R=1,2,4\),
  all offsets, the lengths one through four for the
  stride-divisor witness, and the lengths three and
  four after the gcd screen. Check every entry of
  the selected minors by divisor parity, use exact
  prime quotients, and confirm ranks by binary
  elimination. Seek a counterexample to automatic
  vanishing at valuation one. Check the geometric
  coefficient against direct pentagonal Euler products
  at heights 4, 5 and fresh 6, 7 on the same wheel.
  Reject on any failed identity. One low-priority
  thread, toy labels and small bounds only.

## What the start sections must represent

For at least **.839973305403** of the uniform strides,
the exact final binary answer has rank greater than
\(2^{80}-2^{22}\) across the cut, simultaneously for
all the lengths and offsets above, under Dirichlet GRH.
This is an obstruction for an explicit representation
of the whole input table. A common gcd screen removes
all the witnesses for this first bound. After that
screen, **at every stride** at least one of any two
adjacent length answers has rank greater than \(2^{498}\).
The second statement uses individual composite marks
that pass the common gcd screen. Both statements concern
exact answers, including the rare marked composites.

Write
\[
 \begin{gathered}
 L=332192807,\quad U=L+47,\quad X=2^L,\quad D=2^{117510945},
 \quad m=3DP_{25}<2^{166085108},\\
 J=2^{166098000},\quad B=2^{166097000},\quad K=2^{1000}.
 \end{gathered}
\]
Here \(P_{25}\) is the product of primes from five
through \(2^{25}\). Take \(C\) the first integer above
\(X\) congruent to \(-1\bmod D,\ 1\bmod3P_{25}\).
Take \(T\) the first multiple of \(m\) above \(2X\),
\(S=T+mb\) with \(0\le b<B\), and \(s=S/24\).
At fixed \(S,a,R\) set
\[
 N_i(u)=C+mu+(a+iR)S,\qquad 0\le u<J,\quad 0\le i<n.
\]
The labels pass the same trial sieve and are seven
modulo 24. The [wheel bound](quadratic_line_radius_strip_singular_homogeneous_margin.md)
gives \(C+mu<S\) and
\[
    X<N_i(u)<(1+2(a+iR))X(1+2^{-300})<2^U<D^3/4 .
\]
In particular \(N_0(u)<RS\). With \(A=(N_{n-1}(u)-7)/24\),
the [marker identity](quadratic_line_radius_strip_singular_riesel_window.md)
gives the exact binary coefficient
\[
 F_n(u)=[z^A]\frac{E(z)^7}{1+z^{Rs}}
       =\bigoplus_{i=0}^{n-1} f(N_i(u)),\qquad
 E(z)=\prod_{j\ge1}(1+z^j),\qquad
 f(N)=\frac{\tau(N)}2\bmod2.
\]
Set \(F_0=0\). The matrix of a function \(F\) has
entries \(F(l+Kh)\) for \(0\le l<K,\ 0\le h<J/K\).
A sum of \(d\) products of a function of \(l\) and
a function of \(h\) has rank at most \(d\). The
factors may depend on the complete stride, length
and offset. The lower bounds below use triangular
minors over the binary field and survive field
extension.

The same conclusion up to a factor of two holds for
binary sections after the full wheel projection.
Indeed put \(W=m/24,\ c=(C-7)/24\bmod W\) and
\(G(z)=\sum_{j\ge0}[x^{c+Wj}]E(x)^7 z^j\).
The answer is the coefficient of
\(G(z)/(1+z^{RS/m})\) at
\[
     v=\lfloor(C-7)/m\rfloor+(a+(n-1)R)S/m+u.
\]
This is a fixed translate of \(u\). Split the low
rows at the single carry into the high word of \(v\).
On each part the low residues are permuted and each
high column has a fixed translation. At least one
part has at least half the original rank, since
stacking two matrices adds at most their rank sum.
For a screened answer apply the same translation
to its zeroed entries.

## A triangular minor for a fixed prefix

Suppose \(2^{80}<p\le2^{500}\) divides \(S/m\)
exactly once. In particular \(p\nmid mR\). Let
\(w=RS/(mp)\bmod p\), which is nonzero. Use
\[
 l_* = -(C+aS)m^{-1}\bmod p,\qquad
 l_t=l_*+p(wt\bmod p),\quad 0\le t\le p-n .
\]
All least residues are nonnegative. The \(l_t\)
are distinct and less than \(p^2\le K\).
For column \(t\) choose a high word \(h_t\) with
\(p^2\mid N_0(l_t+Kh_t)\) and prime quotient
strictly exceeding \(p\). The prime count and
remaining exclusions are justified below.

At row \(r\ge t\) of this column,
\[
 N_i(l_r+Kh_t)\equiv mpw(r-t+i)\pmod{p^2}.
\]
Except for \(r=t,\ i=0\) the last multiplier lies
in \([1,p-1]\), so the valuation is exactly one.
For \(f(N)=1\) the only prime with odd valuation
has exponent one modulo four, since \(\tau(N)\)
is twice an odd integer. Thus at valuation one
the only possible mark is \(N=pv^2\). This exception
can occur, for example \(175=7\cdot5^2\) is marked.
Exclude all such labels in the prescribed lower
triangle. The diagonal \(N_0\) is \(p^2\) times
a different prime, so it is marked. The columns
have distinct high words since their required
residues modulo \(p^2\) differ. This gives a unit
upper triangular minor of order \(p-n+1\), after
all the other terms have been summed.

### Room for the columns

For any chosen low word and target \(j\), the condition
\(p^2\mid N_j(l+Kh)\) fixes one class of \(h\bmod p^2\).
There are at least \(J/(2Kp^2)\) such high words.
The quotients form a reduced progression of step \(mK\)
because every prime dividing \(mK\) already divides
\(m\), and \(p\) is external to the wheel. Its
predecessor and last term lie between \(2^{L-1001}\)
and \(2^U/p^2\). The step is below \(2^{L-1001}\).
Use the [explicit cyclotomic GRH estimate](quadratic_line_radius_strip_grh.md).
Since \(U\log2<2^{28}\), the log integral main term
for this progression exceeds \(J/(2^{29}Kp^2)\).
The combined error is below \(2^{166096427+30}/p\),
less than \(2^{-14}\) of that lower bound. Thus more
than \(2^{166095970}\) high words give prime quotients.

For a fixed constrained entry \(N_i=pv^2\) one must
have \(v^2=-p^{-1}\bmod D\). There are at most four
roots at this power of two, and \(v<2^{166096427}\).
Each possible positive \(v\) determines at most one
high word. Even charging \(p n\) entries, fewer than
\[
   2^{500+22}\,4(1+2^{166096427}/D)<2^{48586007}
\]
high words are excluded. This accounts for all residues
of \(p\bmod24\), including seven. The choices for distinct
columns are independent existence arguments. The
calculation uses all the allowed high start bits with
the chosen low word, and makes no claim for smaller
conditioned input sets.

### Fraction of strides

The integer \(S/m\) ranges over \(B\) consecutive values.
For \(\mathcal P=\{p:2^{80}<p\le 2^{500}\}\) put
\(\rho=\prod_{\mathcal P}(1-1/p)\) and
\(\delta_t=1/(2(.693t)^2)\). The
[Rosser–Schoenfeld product bounds, Theorem 8](https://doi.org/10.1215/ijm/1255631807)
give
\[
   \rho\le\frac{80(1+\delta_{80})}{500(1-\delta_{500})}
          <.160026694597,\qquad
   1/\rho\le\frac{500(1+\delta_{500})}{80(1-\delta_{80})}<7.
\]
Thus \(\sum_{\mathcal P}1/p\le\log(1/\rho)<2\).
Use the even Bonferroni upper bound through degree
20 for avoiding these primes. Its ideal excess over
\(\rho\) is at most \(2^{21}/21!\). Each intersection
has endpoint error at most \(1/B\), costing at most
\(21\cdot 2^{10000}/B<2^{-200}\) in total. Also
charge all repeated prime factors in \(\mathcal P\)
by \(\sum_{\mathcal P}(1/p^2+1/B)\le2^{-80}+2^{500}/B\).
Subtracting from one gives the stated **.839973305403**
floor. This part is unconditional.

## The common gcd screen and adjacent lengths

If \(\gcd(C+mu,S)>1\), every label in the arm has
a common prime divisor dividing \(S/m<X\), since
they are units modulo \(m\). Thus this entire arm
can be skipped safely for prime discovery. This
check can be performed once per start, including
all its decimations. It removes every row-column
combination in the first minor because each label
there is divisible by \(p\). In fact, at fixed
stride the chance of \(p\mid C+mu\) for that
chosen \(p\) is at most \(1/p+1/J\).

Write \(H_n(u)=[\gcd(C+mu,S)=1]F_n(u)\).
For every fixed stride choose a prime
\(2^{499}<p\le2^{500}\) **absent** from \(S\).
The [prime-count bounds](https://doi.org/10.1215/ijm/1255631807)
\(\pi(x)>x/\log x\) and \(\pi(x)<1.25506x/\log x\)
at these endpoints leave more than \(2^{488}\)
primes, while \(S<2^U\) has fewer than \(U\)
distinct prime divisors.

For \(j=n-1\), consider the single terminal bit
\[
 H_n(u)+H_{n-1}(u)=[\gcd(C+mu,S)=1] f(N_j(u)).
\]
Use \(l_*=-(C+(a+jR)S)m^{-1}\bmod p,\ l_t=l_*+pt\)
for \(0\le t<p\). Choose the high words by exactly
the count above with target \(j\). Below the diagonal
the terminal valuation is one and all \(pv^2\)
exceptions can again be excluded. On the diagonal
the quotient prime exceeds \(2^{L-1000}>S/m\).
Since \(p\nmid S\), the diagonal passes the gcd
screen. The difference therefore has rank at least
\(p>2^{499}\). Subadditivity proves
\[
    \max\{\operatorname{rank}H_n,\operatorname{rank}H_{n-1}\}
             >2^{498}.
\]
Any shared low-word basis spanning both must have
dimension greater than \(2^{499}\). The second
proof needs the two exact adjacent queries or the
single terminal bit. It leaves open one specific
screened prefix, including a schedule requiring
only dyadic lengths. Removing all marked composites
would invalidate both diagonal constructions.

## Checks and scope

The [replay](quadratic_line_radius_strip_singular_cube_input.py)
sets \(X=2mJ,\ C=X+D(2D^{-1}\bmod3)-1\) and chooses
the first \(S/m>4J\) divisible by 7 exactly once
and coprime to 11. For \(p=7\) use the common four
rows and four columns at all four prefix lengths.
Every selected input fails the common gcd screen.
For 11 use the full eleven-row terminal construction
at index three. Every terminal diagonal passes the
screen, and the minimum over the larger of the two
tested ranks was ten.

| Heights | Columns | Label visits | Triangular minors |
| --- | ---: | ---: | ---: |
| 17, 18 | 210 | 7,672 | 70 |
| 19, 20 | 210 | 7,672 | 70 |

All 140 triangular minors agreed with binary
elimination. Separately, with \(X=8m,\ S=35m\),
four consecutive starts at each literal height,
the same offsets and the same wheel, all 448
geometric coefficients agreed with divisor parity.
These exhaustive minor checks and the prescribed
height split test the identities. There is no
learning, ranking or estimated prime-yield gain.

Even one bit explicitly transferred per dimension
at 320 GB/s would take at least **14,974 whole years**
for the first lower bound and over \(2^{431}\) years
for the second. The bound applies to explicit
dimension-by-dimension evaluation. A factored or
input-specific algorithm can avoid that traffic.
The [iid comparison](quadratic_line_radius_strip_singular_homogeneous_iid.md)
allows 15,660,524–17,730,512 seconds for the original
arm pair after visits, reserves, deterministic proof
and independent replay. A larger endpoint requires
its own proof costs. The scalar input acquisition
remains unpriced. Independent confirmation of these
new rank bounds is pending. The next test is a
contraction for a single gcd-screened dyadic length
that can ignore composite marks within a proved
discovery budget.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cube_input.py
~~~

One low-priority M4 run took .13 CPU seconds, .22
wall seconds and 29,769,728 bytes peak RSS. No
production powers, GPU, cloud or fitting.
