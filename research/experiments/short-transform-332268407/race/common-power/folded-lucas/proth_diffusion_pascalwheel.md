# A randomized grid needs only 24 even-coordinate levels

I changed the grid so that we can bound the risk of ignoring every
even-coordinate valuation above 25. Two independent draws need one
44-bit answer apiece. Given both exact answers, the probability of
selecting at least one prime exceeds **55.4299%** under Dirichlet GRH.
This uses a random starting point and step with a common product of
2,063,687 primes. The probability is over actual finite draws.
The bound allows dependence between prime locations on a grid.

The two coefficients are still unknown at prize size. On reduced
grids both formulas matched all **848** bits. Direct primality tests
were faster. The old fixed grid has [83,048,197 incompletely
evaluated levels](proth_diffusion_pascaltrace.md). The new cutoff
depends on changing grids. For instance the old first label already
has an explicit point at valuation 55,365,469. Put \(z=2^{55365468}\)
and expand \((1-2z^2)^2+(2z-z^3)^2=1+z^6\).

[Reproducible calculation](proth_diffusion_pascalwheel.py) ·
[Earlier 44-bit decoder](proth_diffusion_pascalcubic.md) ·
[Independent approach to random starts and slopes](<../../../../../prime-pattern-research/prime_norm_half_lottery_runs.md>)

## Draw two parameters for an entire grid

Take
\[
 \begin{gathered}
 m=332192807,\quad s=117000001,\quad Z=2^{25},\quad T=2^{22},\\
 W=\prod_{5\le p\le Z}p,\quad F=2^s W,\quad
 L=2^{166789890},\quad J=L/1024,\quad h=4L+1.
 \end{gathered}
\]
Here and below products indexed by \(p\) run over primes.
Independently choose \(u\) uniform in \(0,\ldots,L-1\) and \(v\)
uniform in \(0,\ldots,J-1\). At \(0\le t<T\), let
\[
 R_t=W(h+3u+3t(L+v)),\qquad N_t=1+2^s R_t.                    \tag{1}
\]
There are 4,194,304 distinct numbers per draw. The wheel \(W\)
has 48,402,918 bits and \(W=1\bmod3\), verified by building it.
Thus \(Fh=1\bmod3\), \(N_t=17\bmod24\), and each number is
coprime to every prime through \(Z\). Also
\[
 \tfrac{17}{16}2^{m+1}< FL <2^{m+2},\quad
 10^{100000000}<2^{m+3}<N_t<B^2=FL\,b<2^{m+26},\qquad
 b=5+3T(1+1/1024).
\]
The lower bound also puts this grid beyond 100 million digits.
Assume fresh independent parameter draws, uniform random choices
between two decoded labels, exact arithmetic, and availability of
the award. If the two grids overlap, their random inputs and hence
their success events remain independent. A fixed pre-existing list
of \(M\) disallowed numbers costs at most \(M/L\) per draw, since
for fixed \(v\) each integer arises at most once over \((t,u)\).

### Certificate for this family

For any decoded \(N\), test \(3^{(N-1)/2}=-1\bmod N\). Every
prime passes by quadratic reciprocity. If the test passes, each
prime divisor is \(1\bmod D\), \(D=2^s\), since the order of three
modulo the divisor contains the entire two-part of \(N-1\).
This family uses the cubic size bound \(N<D^3/2\). For a composite
pass, a grouping of its prime factors gives
\(N=(1+aD)(1+cD)\) with \(a,c>0\). Then
\(a+c\le ac+1<D\). Divide
\[
                (N-1)/D=x+yD,\qquad 0\le x<D.
\]
A composite pass requires \(y>0\) and \(x^2-4y\) a nonnegative
square, since \(x=a+c,\ y=ac\). Conversely these conditions give
positive integral roots and hence a composite. The replay rejects
51,540,459,521, which passes the modular test at \(s=13\)
and has discriminant \(88^2\). This proof of a particular candidate
is unconditional. Repeat it independently on any discovery.

## Losing the high levels in a controlled way

Write \(a_t\) for the parity of all positive solutions
\(X^2+Y^2=N_t\) with \(Y\) even. Here \(4\mid Y\).
The [two-square theorem](proth_eta.md) gives one representation
at a prime. A composite with \(a_t=1\) must be \(p w^2\)
for some prime \(p\) and \(w>1\). Let \(c_t\) be the parity keeping
only \(2\le \nu_2(Y)<H+2\), and set \(H=24\). Use
\[
                   C=\sum_{t=0}^{T-1}\alpha^t c_t,               \tag{2}
\]
where \(\alpha\) has order \(2^{22}+1\) and minimal polynomial
with exponents \(0,11,16,22,28,33,44\). The [field code](proth_diffusion_pascalcode.py)
checks both facts. Put \(\bar x=x^{2^{22}}\).
For one occupied position \(C\bar C=1\).
For two distinct tags \(a,b\) the norm is \(a/b+b/a\), different
from one since the order is prime to three. Recover the pair as
the roots of \(X^2+CX+C/\bar C\). The tags are distinct throughout
the entire grid. Require a valid singleton or pair in range, choose
one member uniformly, and make at most one proof attempt per grid.
Zero or invalid answers give no attempt.

Larger hit counts can decode incorrectly. Write \(z\) for the
number of primes, \(m_0\) for the number of primes with a missing
mark, and \(f\) for the number of composite marked labels in the
truncated grid. For each draw, the conditional probability of a
correct choice satisfies
\[
       P_{\rm win}\ \ge\ z-\tfrac12 z(z-1)-m_0-\tfrac12 zf.       \tag{3}
\]
For \(z=0\) or \(z\ge3\) the right side is nonpositive.
For one or two primes a missed prime already costs one. Otherwise
two primes and any extra mark, or one prime and two extra marks,
also cost at least one. With one prime and one extra mark, the
choice succeeds with probability one half.

### Wheel arithmetic

The [replay](proth_diffusion_pascalwheel.py) bounds
\[
 .032396 < V=\varphi(3F)/(3F)<.032401,\qquad
 .954 < \rho=\prod_{p\mid W}(1-\chi_4(p)/p)<.955 ,
\]
where \(\chi_4(p)=1\) for \(1\bmod4\) and \(-1\) for \(3\bmod4\).
It uses an odd sieve separate from the primorial computation.
For \(p<8192\) use directed ball arithmetic on the exact factors.
For larger primes use \(2^{-40}\lfloor2^{40}/p\rfloor\), paying
one unit per term for rounding. For either sign the logarithm
of \(1\pm1/p\) lies between \(\pm1/p-1/(p(p-1))\) and
\(\pm1/p\). The summed remainder is at most \(1/8191\).

### Prime and pair probabilities

Assume GRH for Dirichlet \(L\)-functions. We use the explicit
Grenié–Molteni Chebotarev bound as given by Lee, Appendix A,
equation (39). For a unit class modulo \(q\), the cyclotomic
field has degree \(\varphi(q)\), and log discriminant divided by
degree at most \(\log q\). The resulting error for the prime
count through \(y\) from \({\rm Li}(y)/\varphi(q)\) is at most
\[
 \sqrt y\left(\frac{\log y}{8\pi}+\frac1{4\pi}+\frac6{\log y}
 +\left(\frac1{2\pi}+\frac3{\log y}\right)\log q\right).
\]
This applies to all endpoints used below. They are between
\(2^{m+3-100}\) and \(2^{m+26}\), with \(q\le3FT\).
The two-endpoint error is below \(E_*=2^{166096417+30}\).
For \(k\) terms
of step \(q\), take the interval ending at the last term and
starting just after the value one step before the first term.
Its length is \(kq\).
[Explicit estimate](https://arxiv.org/pdf/2301.13457v2#page=24) ·
[Earlier specialization](<../../../../../prime-pattern-research/quadratic_line_radius_strip_grh.md>)

For any label \(i\), fix \(v\) and vary \(u\). Its interval has
step \(3F\). Both endpoints including the preceding term are in
the stated range, since \(4FL-3FT>2^{m+3}\) by the verified
leading bits of the wheel, which give \(4(FL-2^{m+1})>3FT\).
With \(\epsilon=2^{-1000}\), a prime indicator \(P_i\) satisfies
\[
 p_-=\frac1{.032401(m+26)\log 2}-\epsilon
 \ \le\ \mathbb E P_i\ \le\
 p_+=\frac1{.032396(m+3)\log 2}+\epsilon .
\]

A stronger estimate is needed for the noise terms. For \(i\ne j\)
and **any** function \(0\le A_i(N_i)\le1\),
\[
            \mathbb E[A_i P_j]\le p_+\mathbb E A_i+\eta,\qquad
            \eta=(1024+T)E_*/L .                               \tag{4}
\]
Indeed condition on \(w=u+i v\). This fixes \(N_i\) and leaves one
interval of \(v\)'s. The values of \(N_j\) form a progression of
step \(3F|j-i|\), possibly read backwards. Every prime in the gap
already divides \(3F\), so the class stays reduced with the same
totient ratio. The count on a fiber of length \(k\) is bounded by
\(k p_++E_*\). There are at most \(L+iJ\) nonempty fibers.
Sum the errors *before* dividing by \(LJ\). In particular the
joint probability for two specified distinct labels is at most
\(p_+^2+\epsilon\). Even \(T^2\eta<2^{-2000}\). The first two
terms of (3) therefore have expectation at least **0.4041139375**.

### Full composite marks

Every \(w>1\) with \(N_t=p w^2\) exceeds \(Z\) and is coprime to
\(3F\). For fixed \(v,t,w\) with \(w\le2^{50}\), the \(p\)'s
occupy one reduced class modulo \(3F\), in an interval of length
\(3FL/w^2\). Use the endpoints of the original \(u\)-interval
divided by \(w^2\) and the same estimate. For larger \(w\le B\)
there are at most \(L/w^2+1\) admissible starts. Using
\(\sum_{j>x}j^{-2}\le1/x\) for integral \(x\), the expected
number of full composite marks per grid is at most
\[
 C_*=T\left(\frac{1}{.032396(m+3-100)\log 2\ Z}+2^{-50}\right)
             +\epsilon <2.049\cdot10^{-8}.
\]
The slack covers \(T(2^{50}E_*+B)/L\).

## Bounding the effect of every omitted level at once

Let \(A=2^{H+2}\), \(Q=2^{s-1}\). Fix \(v\).
A point with \(Y>0,\ A\mid Y\) belongs to at most one \((t,u)\)
by the block spacing in (1). Orient \(X\) by its sign to be
\(1\bmod4\). Use the upper half disk of radius \(B\) as an
enlargement of the union of the possible norm intervals.

* For each \(Y\bmod Q\) divisible by \(A\) there is exactly one
  such \(X\bmod Q\) satisfying \(X^2+Y^2=1\bmod 2^s\).
  The right side \(1-Y^2\) is one modulo eight. Its four odd
  square roots modulo \(2^s\) are paired by adding \(Q\), and
  choosing the sign leaves one class modulo \(Q\).
* The two coordinates must be units modulo three, giving four
  residue pairs. For \(p\mid W\), the circle of norm one contains
  \(p-\chi_4(p)\) pairs. Indeed a nonzero norm has this many
  solutions by the split product or the norm from the quadratic
  field, respectively. Hence the wheel allows \(W\rho\) pairs.

There are \((Q/A)4W\rho\) residue pairs modulo \(3WQ\). Dividing
the area by the square of that modulus and then by \(L\) gives
an upper bound including a small boundary allowance on the expected
number of omitted points,
\[
                 U_H=\frac{\pi b\cdot .955}{9\cdot2^H}
                               +\epsilon .                     \tag{5}
\]
For a specified label its norm interval has squared radial width
\(3FL\). On that half annulus the corresponding main term is
\(u_H=\pi\cdot .955/(3\cdot 2^H)\). These bounds count all omitted
points, even those that cancel.

### Omitted prime points are rarer

A prime norm also avoids all primes \(Z<p\le Y_*=2^{8192}\).
We use this fact only for the estimate. The excluded fraction in
the plane at each such prime is
\[
        g_p=1-(1-1/p)(1-\chi_4(p)/p).
\]
This follows by counting all pairs with nonzero norm.
Take the even Bonferroni upper bound through order 80 on the
enlarged half disk, or on the half annulus for one specified label.
For a product \(n\) of at most 80 distinct extra primes, the main
term for the intersection is multiplied by \(\prod_{p\mid n}g_p\)
by CRT. This argument uses no random distribution of the points.

Here are explicit bounds on the errors for both regions.
Tile each residue pair by squares of side \(D_n=3WQn\).
Centering the tiles at the grid points gives count times tile area
within \(128 B D_n\) of the true area. Indeed the symmetric difference
is contained in width \(2D_n\) along at most two circular arcs
and the horizontal edge. Since \(n\le2^{655360}\),
\(\log_2 D_n<165402922+655360\), while
\(\log_2 B>166096405\). The smaller area is
\(3\pi FL/2=3\pi B^2/(2b)\). Thus even after the factor \(b<2^{24}\)
the relative error is below \(2^{-30000}\) per residue class.
The sum of all main fractions is bounded by \(\exp(M)\), where
\[
 M=\sum_{Z<p\le Y_*}g_p\le4(1/25+\log(8192/25))<24.
\]
Indeed in \((2^j,2^{j+1}]\) there are at most \(2^{j+1}/j\)
primes by the central binomial coefficient, and \(g_p\le2/p\).
The summed boundary term therefore fits well inside \(\epsilon\).
The same reasoning with \(n=1\) justifies (5).

The truncated inclusion-exclusion main term exceeds the full
product by at most \(M^{81}/81!\). To bound the latter product
from above, the reciprocal of \(\prod_{p\le Y_*}(1-g_p)\),
including the usual factors \(1-g_2=1/2,\ 1-g_3=8/9\),
contains the reciprocal norms of every Gaussian ideal of
norm at most \(Y_*\). Their sum is at least
\(\pi(\log Y_*-4)/4\). Unit squares centered at lattice points
in a disk of radius \(\sqrt t\) cover the disk of radius
\(\sqrt t-1/\sqrt2\). Remove the origin, divide by four for
units, and integrate the lower bound
\(\pi(t-\sqrt{2t})/4\) against \(dt/t^2\).
The product through \(Z\) equals \((4/9)3V\rho\).
Consequently the extra survival factor is at most
\[
       \sigma=\frac{4}{\pi(8192\log2-4)(4/9)3(.032396)(.954)}
                +\frac{[4(1/25+\log(8192/25))]^{81}}{81!}
                +\epsilon < .005446 .
\]
This is the [Gaussian ideal bound](grid_affine_sectors.md)
applied to the finite cutoff. It gives
\(\mathbb E m_0\le U_H\sigma+\epsilon\).
For a specified label the bound is \(u_H\sigma+\epsilon\).

### Combining the counts

A composite marked after truncation either had a full mark or has
at least one omitted point. Its indicator \(F_i\) depends on the
integer \(N_i\) alone and is bounded by one. Thus
\(\sum_i\mathbb E F_i\le C_*+U_H\). Use (4) separately for each
ordered pair \(i\ne j\), noting \(P_i F_i=0\). This charges
\[
 \tfrac12\mathbb E[zf]\le
             (T-1)p_+(C_*+U_H)/2+\epsilon .
\]
The bounded indicator matters here, since point multiplicities
could amplify a conditional error. Substituting in (3) gives
the following floors, rounded down. The final column uses
\(1-(1-P_{\rm win})^2\) for two independent draws.

| Levels kept | All omitted points, mean upper bound | Missed primes, upper bound | Mixed loss, upper bound | One draw | Two draws |
|---:|---:|---:|---:|---:|---:|
| 23 | .500526 | .002726 | .140718 | .260670 | .453392 |
| 24 | .250263 | .001363 | .070359 | .332392 | **.554299** |
| 25 | .125132 | .000682 | .035180 | .368253 | .600895 |
| 26 | .062566 | .000341 | .017590 | .386183 | .623229 |

There is a constraint on further compression. For any fixed
position \(i\), the probability that its mark is the only mark
and it is the only prime is at least
\[
 p_--(T-1)(p_+^2+\epsilon)-u_H\sigma
       -p_+(C_*+U_H)-\epsilon > 2.47\cdot10^{-8}
\]
at \(H=24\). Apply (4) with the other position's composite
indicator fixed and subtract the chance of an omitted prime at
\(i\). The endpoint and tile errors are below the displayed
slack. Thus, under GRH, all 4,194,304 unit vectors occur as
actual truncated rows. Any constant-coefficient identity between
the positions that holds for every draw is trivial. A method
exploiting the specific starting point and step could still work.

## A common calculation for the retained levels

Write \(E(z)=\prod_{n\ge1}(1+z^n)\),
\(\Delta(z)=z E(z)^{24}=\sum_{x>0\ {\rm odd}}z^{x^2}\),
\(e_a=2(4^a-1)/3\). Work over the binary field extended by \(\alpha\).
Two exact representations of the required word follow. The first
uses the [pentagonal representation](proth_diffusion_pascaltrace.md)
\[
              D_H(z)=E(z)^{17}\sum_{a<H}\Delta(z)^{e_a}
                    =\sum_{a<H}z^{e_a} E(z)^{1+16\cdot4^a}.
\]
In \(q\) with \(z=q^{24}\), restoring \(q^{17}\) gives the sum of
products of the odd square series restricted to coordinates prime
to three. This restriction holds automatically at the selected
norms. Set \(n_t=(N_t-17)/24\) and \(M=F(L+v)/8\).
Then
\[
 C=\alpha^{T-1}[z^{n_{T-1}}]D_H(z)
                       (1+\alpha^{-1}z^M)^{T-1}.               \tag{6}
\]
The binomial gives exactly the finite geometric sum since \(T\)
is a power of two. A bare geometric denominator could include
positions preceding the first label.

For the second formula, use the odd square series directly, with
no restriction at three. Define the common input \(g\) by
\[
 g(\Delta(q))=E(q)^3,\qquad
 g(\Delta(q))^8=\Delta(q)/q .
\]
The coefficient of \(q^{N_t-1}\) in
\[
     \left(g(\Delta(q))\sum_{a<H}\Delta(q)^{2\cdot4^a}\right)^8
\]
is the truncated parity by direct expansion.
Define \(\Lambda_b\sum f_i x^i=\sum f_{2i+b}x^i\) and \(p=s-3\).
Even section commutes with substitution of \(\Delta\), since its
odd powers have only odd degrees and even powers are squares.
Consequently
\[
  B_H=\Lambda_0^p\left(g(X)\sum_{a<H}X^{2\cdot4^a}\right),
       \qquad c_t=[q^{R_t}]B_H(\Delta(q)).                       \tag{7}
\]
The same finite kernel as (6) uses terminal index \(R_{T-1}\)
and step \(3W(L+v)\) here. This specialization of the
[scalar theta calculation](proth_diffusion_scalar.md) shares
the entire section \(B_H\) across the two draws.

In fact put \(g_i=\Lambda_0^i g\). Start at \(R^{*}_0=0\) and use
\[
       R^{*}_{a+1}=\Lambda_1^2 R^{*}_a+\Lambda_1 g_{2a+1},\qquad
       B_H=X\Lambda_1^{p-2H} R^{*}_H .                             \tag{8}
\]
The term with shift \(2^i\), \(i=2a+1\), reaches \(Xg_i\)
after \(i\) even sections, and
\(\Lambda_0(Xf)=X\Lambda_1 f\). Thus all 24 levels join after
48 initial sections. The remaining **116,999,950** odd sections
are common. The expression no longer visits tens of millions of
levels. The cost of one such section on the evolving series is
still unknown, and the final indices \(R_t\) themselves exceed
\(2^{215192809}\).

### Why a fixed finite automaton for the entire row fails

Write \(t=\Delta(q)\) and \(D=2^s\). Let \(\Pi\) keep the
exponents \(1\bmod D\), with powers unchanged. Equation (7) gives
\[
 q B_H(t)^D=\Pi\sum_{a<H}t^{1+16\cdot4^a}.
\]
By the [cyclic theta tower](proth_eta_field.md) the right hand
side is algebraic over \(\overline{\mathbf F}_2(t)\).
Indeed split both odd square factors by residue. Multiplying
all theta indices by the same odd unit takes the projection
to the corresponding odd square class. These classes sweep all
residues \(1\bmod8\). Their sum is the entire displayed nonzero
polynomial in \(t\), so the projection is nonzero.
If \(B_H\) were algebraic, \(q\) would be algebraic over the same
field, contradicting the [transcendence of the odd-square series](proth_eta_field.md).
By Christol's theorem the coefficients of \(B_H\) cannot be
produced by a fixed finite binary automaton. This concerns the
infinite row. The next experiment should target just the weighted
arithmetic progression in (7), for example by combining its finite
kernel with the common odd sections before expanding the series.

## Tests and resource accounting

The replay used a 32,768-coefficient reversion of the triangular
series and separate pentagonal products. At \(s=7,9,11\)
it tested all the small intercepts and slopes in the script.
The two formulas and direct positive square counts agreed
on **148** weighted answers and all **848** individual bits.
All 352 certificate decisions matched FLINT primality. The
checks included 72 cases with a hit immediately before the
first label, 87 missed prime occurrences and 89 extra composite
marks across heights. On 55 small grids with a prime the chosen
decoder had zero chance of success. The small grids were designed
to exercise the error inequality, with no use of their hit rates
in the large-grid bound. All 1,727 local circle and signed-root
checks passed. An independent derivation checked the common section
and the probability calculation.

A low-priority single-thread M4 run used **1.01210 Python CPU
seconds**, 1.36 elapsed and 176,619,520 bytes peak Python memory.
Constructing the full wheel took 0.45638 CPU seconds and the
wheel plus product bounds took 0.49171. Matching five supplied
zero, singleton and pair answers at the full tag width took
0.20488 seconds. The small reversion and chain took 0.25033
seconds including field setup. The pentagonal rows, direct square
enumeration and direct modular certificates took 2.801, 1.593 and
0.243 milliseconds respectively. These timings cover the tested
stages. The small grid used several different cutoffs on the same
numbers. Pilot runs and reviews were additional. No GPU or cloud
compute was used.

The new candidates have a large irregular multiplier. To display
sensitivity to proof costs, take the earlier **2,256,001 T4 seconds**
as a reference and allow either three or four times this for each
of two attempts plus one independent confirmation. Neither rate
has been measured for the new family. With 1,000 setup seconds
the two scenarios leave **11,230,991** or **4,462,988 seconds** in
365 days for the common section, both extractions, decoding, data
movement, random generation and retries. There is no measured
acquisition time or verified discovery speedup. The direct
[Mersenne reference](grid_inspector.md) is 165,480 T4 GPU-years
for 50% before confirmation.

EFF lists the $150,000 award for the first qualifying discovery
at 100 million digits. Its rules require an explicit prime, an
accepted proof, public disclosure and publication in an approved
refereed journal. The numerical floor addresses prime selection.
Priority, verification, publication and award adjudication still
have to follow. [Prize listing](https://www.eff.org/awards/coop) ·
[Rules](https://www.eff.org/awards/coop/rules)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascalwheel.py
~~~
