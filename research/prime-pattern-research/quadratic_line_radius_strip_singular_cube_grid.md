# One fixed deletion with two long inputs

## Protocol · 2026-12-19

Take the [shared-stride wheel](quadratic_line_radius_strip_singular_homogeneous_margin.md).
Use one random translation \(u\), one random stride
parameter \(b\), and \(r\) small independent residues
\(a_j<R=2^k\). The reference labels are \(N_i=C+mu+iS\),
\(S=T+mb\) with \(T\) the first multiple of \(m\)
above \(2X\). At stage \(j=1,\ldots,r\), take the
first \(n_j=2^{23-j}\) labels of residue \(a_j\).
Try to locate a prime using only 23 coefficients
of the **same binary Euler product with one factor
deleted**, with one proof and independent replay.

* Predict more than .5 conditional on acquisition
  under Dirichlet GRH at \(k=20,r=8\). Compare
  \(r=4,5,6,7,8,12\), \(k=8,12,16,20,24\).
  Compare independent starts at a common stride,
  the crude square-root debit and a sharper
  prefix-covariance debit suggested by a second
  prime-researcher. Search for the first passing
  integer \(k\) for each schedule. Include every
  potentially queried composite, duplicate draws,
  hardware assumptions, all prefix visits and
  maximum proof length at the enlarged address.
* Conditional on the grid use the fraction \(P_j\)
  of classes with odd prime count. Bound its first
  moment from below by single and pair estimates.
  Use the total prime count divided by \(R\) in
  place of an almost sure upper bound on \(P_j\),
  with an explicit variance bound from the same
  pairs. Charge possible new primes in the gaps
  of the entire grid. Use a reverse telescoping
  identity for the product, checking on every binary
  support of a 4 by 4 grid, including repeated
  residues. Require a counterexample to substituting
  unconditional independence.
* Test the prefix descent with every binary support
  through length 16, checking visits, answers and
  reported index. For a miniature sieve through
  five use \(m=15D,\ C=8m+D(2D^{-1}\bmod15)-1\),
  heights \(7,9\) then fresh \(11,13\), \(u=0,1,2\)
  and \(S/m=17,18,19\). Use \(r=3,R=4,n_1=4\).
  Compare divisor parity, pentagonal expansion
  followed by geometric summation, and every
  residue tuple. Check both proof paths and gap
  test against trial division. On separate very
  short series compare literal deletion from one
  of seven copies with formal division, including
  wrong-factor controls. One low-priority thread.
  Give no evaluation saving for unmeasured work.

Before replay replace height seven by eight. The
last miniature label can exceed \(D^3/4\) at seven.
Use the same three strides and all 16 positions.

## A single product for every answer

At \(k=20,r=8\) the lower bound is **.511945348180**
under Dirichlet GRH, conditional on correct
acquisition, proof and independent replay. There
are at most **23 binary coefficients**, all of
\[
 \boxed{\displaystyle H(q)=\frac{E(q)^7}{1+q^{RS/24}},
             \qquad E(q)=\prod_{d\ge1}(1+q^d)}
\]
over the binary field. Only the requested index
changes. One copy of a single Euler factor has
been removed. The construction uses two long random
integers and 160 random bits for the offsets.
It reduces the variety of the queries. Their
evaluation at this scale remains unpriced.

Use
\[
 \begin{gathered}
 L=332192807,\ X=2^L,\ D=2^{117510945},
 \quad Y=2^{25},\quad m=3D\prod_{5\le p\le Y}p,\\
 J=2^{166098000},\quad B=2^{166097000},
 \quad R=2^k,\quad U=L+23+k .
 \end{gathered}
\]
The product ranges over primes. Let \(C>X\) be
least with \(C=-1\bmod D,\ C=1\bmod(m/D)\).
Draw independent uniform \(u<J,\ b<B\), starting
at zero. Take \(T,S,N_i\) as in the protocol.
Since \(m<2^{166085108}\), \(N_0<S\). For
\(0\le k\le24,\ 0\le i<R2^{22}\),
\[
 10^{99999999}<X\le(1+2i)X<N_i<
 (1+2i)X(1+2^{-300})<2^U<D^3/4.
\]
Every label is seven modulo 24 and passes the wheel.
A grid contains \(R2^{22}\) distinct positions,
and \(J\) different origins are possible. At the
primary setting the grid has \(2^{42}\) positions.
It is used for the proof of the probability estimate.
No full grid needs to be generated. The scheduled
rows together involve at most 8,355,840 positions,
at least 4,194,304 distinct even on repeated draws.

For each independently drawn residue \(a_j<R\),
the starting label is \(N_{a_j}<RS\). For a prefix
of length \(d\) its parity is exactly
\[
 [q^{(N_{a_j+(d-1)R}-7)/24}]H(q)
   =\bigoplus_{i=0}^{d-1} f(N_{a_j+iR}),\qquad
 f(N)=\tau(N)/2\bmod2.
\]
This follows from geometric expansion and the
[exact Euler marker](quadratic_line_radius_strip_singular_riesel_window.md).
Query full prefixes in order until one is odd.
On that row keep an interval whose left endpoint
has even preceding prefix and whose right endpoint
has odd prefix. One midpoint prefix preserves this
condition on one half. Continue to a single mark.
If all answers were even, return without a proposal.
Even with many marks the bound is
\(j+\log_2 n_j=23\) answers. Submit at most one
label for the deterministic proof and replay.

## Dependence on the same grid

Write \(\epsilon=2^{-120}\), and use
\(\ell,h\) from the [common-stride calculation](quadratic_line_radius_strip_singular_homogeneous_margin.md)
with the new upper log endpoint \(U\). These enclose
the per-position prime probability for every fixed
stride, averaging over the start. The same
per-position composite-mark bound \(e<2.569\cdot10^{-15}\)
applies, since \(2^{\lceil U/2\rceil}/J<\epsilon\).
All endpoints meet the [explicit GRH estimate](quadratic_line_radius_strip_grh.md)
with \(\lceil U/2\rceil+30+300<166097000\).

For \(i<i'\) use \(w=u+ib\) and enlarge the domain
to the rectangle \(0\le w<J+iB,\ 0\le b<B\).
The added fraction is below \(2^{-300}\).
The first label now varies along the \(w\) direction.
At fixed \(w\) the second varies by \(m(i'-i)\).
For positions in the same residue class the gap is
\(Rd\) with \(d<2^{22}\), so it adds no new primes.
For arbitrary grid positions the gap is below
\(2^{46}<Y^2\), so at most one prime above \(Y\)
can appear. A nonunit class contributes zero.
Counting the second prime first and then the first
prime gives the respective joint upper bounds
\[
 h^2+\epsilon,\qquad (1+1/Y)h^2+\epsilon .
\]
The estimates average over both long inputs.

Fix the grid and let \(P_j\) be the fraction of
the \(R\) residues whose first \(n_j\) labels
contain an odd number of **primes**. Let \(X_j\)
be the total prime count on the initial \(Rn_j\)
positions divided by \(R\). Then \(P_j\le X_j\).
The pointwise bound \([K\text{ odd}]\ge K-K(K-1)\)
on each residue class gives
\[
 \mathbb E P_j\ge g_j=n_j\ell-n_j(n_j-1)(h^2+\epsilon),
 \qquad n_j\ell\le\mathbb E X_j\le\mu_j=n_jh.
\]
Expand \(\mathbb E(X_j-\mu_j)^2\) using the
whole-grid pair upper bound. Keeping the diagonal
separate and rounding upwards yields
\[
 \operatorname{Var} X_j\le
 \sigma_j^2=\mu_j/R+n_j^2\left(h^2/Y+2h(h-\ell)+\epsilon\right).
\]

### Controlling the correlation between stages

Independence of the residue draws gives
\(F_j=1-\prod_{i\le j}(1-P_i)\) conditional on the
grid, even if the same residue is drawn twice.
Set \(F_0=0\). Exactly,
\[
 F_j=(1-\mu_j)F_{j-1}+P_j+F_{j-1}(\mu_j-P_j).
\]
In the last term use \(P_j\le X_j\). Its expectation
is at least \(-\sigma_j\operatorname{sd}(F_{j-1})\)
by Cauchy–Schwarz and \(\mathbb E X_j\le\mu_j\).
The first stage has no debit. A crude choice is
one full standard deviation thereafter.

For the sharper version put
\(U_j=1-\prod_{i\le j}(1-\mu_i)\). Clipping
\(F_j\) above \(U_j\) leaves standard deviation
at most \(U_j/2\). The removed part is at most
\(\sum_{i\le j}(X_i-\mu_i)_+\) by changing one
probability at a time. Its \(L^2\) norm is at most
\(\sum_{i\le j}\sigma_i\). The triangle inequality
and the original range \([0,1]\) prove the bound
proposed by a second prime-researcher,
\[
 d_j=\min\{1/2,\ U_j/2+\sum_{i\le j}\sigma_i\}
       \ \ge\ \operatorname{sd}(F_j).
\]
Use \(d_0=0,\ B_0=0\) and iterate
\[
 B_j=(1-\mu_j)B_{j-1}+g_j-\sigma_jd_{j-1}.
\]
Finally subtract \(e\sum_j n_j\) once for every
possible extra mark in the selected rows, including
any drawn more than once. Descending never leaves
these rows. On the event of no extra marks the
first odd row returns a genuine prime. All square
roots are rounded up on a \(10^{-24}\) grid.

With fresh independent long starts on disjoint
intervals instead, condition on the stride. The
same recursion needs no covariance charge, since
every conditional first moment is at most \(\mu_j\).
The comparison uses \(U=L+23\), since the longest
row has length \(2^{22}\). The same wheel and
\(mJ\) bound allow all 12 starts.

| Stages | Fresh starts | Grid \(k=12\) | Grid \(k=20\) | Grid \(k=24\) | First passing \(k\) in 0–24 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | .480506199226 | .474974211530 | .480167223488 | .480388530534 | none |
| 5 | .497525489377 | .491003793998 | .497129092734 | .497392945781 | none |
| 6 | .506044792220 | .498785190743 | .505605898049 | .505901618119 | 13 |
| 7 | .510306773244 | .502501994183 | .509836610219 | .510155878390 | 12 |
| 8 | .512438335925 | .504234645565 | .511945348180 | .512281823168 | 11 |
| 12 | .514437018949 | .505478954534 | .513900966723 | .514269877805 | 11 |

For eight stages the crude debit gives .510996312604
at \(k=20\) and .489897655558 at \(k=12\). It clears
half at the primary setting even without the sharper
comparison. All numbers are sufficient bounds.
No empirical independence across grid positions
or unconditional independence of stages is assumed.

## Charges and finite checks

The most expensive descent goes to the last position
of a row of length \(n=2^d\). Including the initial
prefix it visits
\(n+\sum_{h=1}^d(n-n/2^h)=dn+1\) terms. Add earlier
failed rows to get a maximum of **92,274,689** visits
on the first stage. This charges repeats in every
prefix. The primary draw takes **41,524,395 bytes**.
Proof and replay use \(2(2p+z)\) squares and at most
\(8p+3z\) linear operations at \(p=U-117510945-1\),
\(z=117510945-2\). The two trace paths share the
[centered deterministic criterion](quadratic_line_radius_strip_singular_riesel_window.md).

At 6.6899224 ms per square and 0–1 ms per linear
operation the proof pair takes 84.69–108.65 projected
T4-days. Reserve 75 days for setup, gap checks,
certification, retries and other overhead. At 1 ms
per visit this leaves **15,576,637–17,646,626 seconds**
for every remaining cost, or **677,245–767,244 seconds
per answer** if evenly split. The 12-stage \(k=24\)
alternative loses one second at the fused end.
The bound requires acquisition of all necessary
coefficients within that allowance.

The [replay](quadratic_line_radius_strip_singular_cube_grid.py)
checked 65,814 supports through length 16, attaining
the visit limit at each length. All 65,536 binary
grids passed the product identity and the comparison
with the full count. Mixing each grid equally with
the empty grid gave **64,800 overestimates** when
using unconditional independence. Literal deletion
matched formal division on all 226 short series.
Deleting the neighboring factor changed all 226.

| Heights | Grids | Label visits | Primes | Extra marks | Draws | Prefix answers | Prime selections |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8, 9 | 18 | 288 | 72 | 4 | 1,152 | 3,456 | 747 |
| 11, 13 | 18 | 288 | 71 | 6 | 1,152 | 3,456 | 838 |

All 1,440 repeated-residue draws were included.
Both proof paths agreed with trial division, and
the counts of marked selections were 807 and 918.
These finite identities supply no prime-rate
extrapolation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cube_grid.py
~~~

One low-priority M4 run used .77 CPU seconds,
1.10 wall seconds and 38,027,264 bytes peak RSS.
No target powers, GPU, cloud or training.

## Independent check and a fixed-residue countermodel

A second calculation using 65-digit decimal arithmetic,
direct \(\log 2\), and explicit products of the later
failure factors gave **.5119453481807028** for the
primary bound and .5109963126044709 for its crude
version. It reproduced all six first-crossing tests.
At the larger primary log endpoint the corresponding
fresh-start bound is .5124382898833316. The false
debit is \(2.14639227089\cdot10^{-8}\).
The independent count gives 546,874,751 squares per
path, 2,069,988,061 linear operations total, and the
same time ceilings. This used .02 M4 CPU seconds,
.04 wall seconds and 16,351,232 bytes peak RSS.

A prime-researcher gave the following limitation on
making the residues deterministic. Some fixed schedule
works for the actual distribution by averaging. But
for any specified schedule there is a probability law
matching pairwise independent slot probabilities for
which even the full dyadic scan succeeds with
probability below .491. This illustrates a limitation
of the available marginal and pair **upper** bounds.

Use marginal rates \(p_i\) between \(\ell\) and \(h\).
On a set of distinct slots of total mean \(\mu<1\),
give an unordered pair \(\{i,j\}\) mass \(p_i p_j\),
a singleton \(i\) mass \(p_i(1-\mu+p_i)\), and the
remaining mass to the empty set. These are valid
probabilities and the first two moments are exact.
If the first two residues differ, apply this law on
their union with row means \(x,y\) near .56221 and
.28110. Take all other positions independently.
The chance \(w\) that either first row is odd is
\[
 w=x+y-x^2-y^2-xy+\sum_i p_i^2 <.291.
\]
On failure, any repeated slot \(i\) from these rows
can be active only in a same-row double. Its joint
probability with failure is at most
\(.563p_i<(1-w)p_i\). All later positions combined
have mean below .282 even counting repeats. Thus
the union bound yields \(w+(1-w).282<.491\).
If the first two residues coincide, the distinct
mean of the entire scan is at most .844. Apply the
two-point law on this union. The probability of
anything at all is at most
\(\mu-\mu^2/2+\sum_i p_i^2/2<.489\).
An adaptive choice based on earlier parity failures
has a fixed all-zero path and obeys the same comparison.
The example concerns abstract moment laws. It gives
no upper bound on actual prime discovery.
