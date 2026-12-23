# Several independent starts at one shared stride

## Protocol · 2026-12-19

Test whether the [one-word schedule](quadratic_line_radius_strip_singular_one_word.md)
can gain a positive constant margin above half while
retaining one geometric denominator. Use a common
random stride and independent starts on disjoint
intervals, all with the same wheel. Put the answers
in distinct coordinates of one field extension.
Charge the complete price of producing every input.
Enlarge the two-adic divisor by 6,780,000 bits, with
166,098,000 bits per start and 166,097,000 per stride.

* Predict success above .53 at widths \(2^{21},2^{22}\),
  above .52 at two widths of 3,100,000 and above .59
  at two widths of 4,973,600. Check lower bounds with
  conditional independence given the shared stride.
  Compare two separate strides, 2, 3, 4 and 8 equal
  widths and the mixed ratio 1 to 2. Find the first
  width certifying a half chance on each listed ray.
  Use the same debit for every selected slot. Compare
  the cost of the combined coefficient and all separate
  evaluations, proof and independent replay.
* Check a 44-bit base field and its norm-one tags at
  the ends of the dyadic support. At miniature heights
  7 and 9 and fresh 11 and 13, enumerate all starts
  and strides at widths (3,6), (5,5), (2,3,6) with
  wheel through five. Check the packed recurrence
  against divisor counts, the common section and the
  two proof ladders against trial division. Check
  conditional factorization exactly and seek a failure
  of unconditional independence. Reject any failed
  identity. No target powers or fitting.

## Two starts give a constant margin

With widths \(2^{21}\) and \(2^{22}\), **one 88-bit
coefficient** gives a **.532149702247** lower bound
on success with **at most one proof attempt** and
its independent replay, under Dirichlet GRH and
conditional on correct acquisition and verification
within budget.
Two equal widths of 4,973,600 give **.592592530917**
using 96 bits. The arms occupy distinct coordinates of
the answer. Coordinate projection recovers both separate
evaluations. Sharing a denominator identifies common
input work but gives no measured acquisition speedup.

### Geometry

Set
\[
\begin{gathered}
 L=332192807,\quad U=332192831,\quad X=2^L,\qquad
 a=117510945,\quad D=2^a,\quad Y=2^{25},\\
 P=\prod_{5\le p\le Y,\ p\ {\rm prime}}p,\qquad
 m=3DP,\quad J=2^{166098000},\quad B=2^{166097000}.
\end{gathered}
\]
Take \(C\) the first integer above \(X\) congruent
to \(-1\bmod D\) and \(1\bmod3P\), and \(T\) the first
multiple of \(m\) above \(2X\). For \(r\le8\) arms,
draw independent uniform \(u_j\in[0,J)\), \(0\le j<r\),
and a single independent uniform \(b\in[0,B)\). Use
\[
 S=T+mb,\qquad N_{ji}=C+m(jJ+u_j)+iS,\qquad 0\le i<n_j .
\]
The [wheel bound](quadratic_line_radius_strip_ternary_line.md)
gives \(\log_2m<166085108\), so \(8mJ<2^{-300}X\).
Each start lies below \(S\), comes from its own
interval of \(J\) distinct values, and all labels
within a draw are distinct. Every label is a wheel
unit, \(7\bmod24\), and for \(n_j<2^{23}\) satisfies
\[
 10^{99999999}<X\le(1+2i)X<N_{ji}<
             (1+2i)X(1+2^{-300})<2^U<D^3/4 .
\]
The two-arm plan consumes 62,286,625 random bytes.

### One geometric denominator

Write \(E(q)=\prod_{i\ge1}(1+q^i)\) over the binary
field. Put \(d_j=(N_{j0}-7)/24,\ M=S/24,\)
\(A_j=d_j+(n_j-1)M,\ A_*=\max_j A_j\).
For even \(k\) with \(n_j\le2^k\) choose \(\alpha\)
of order \(2^k+1\) in \(F=\mathbb F_{2^{2k}}\).
Use a basis \(1,\beta,\ldots,\beta^{r-1}\) of a
degree-\(r\) extension of \(F\), where \(\beta\)
has degree \(r\) over \(F\). Request
\[
 \boxed{\displaystyle
 [q^{A_*}]\frac{E(q)^7\sum_{j=0}^{r-1}\beta^j q^{A_*-A_j}}
                     {1+\alpha q^M}
   =\sum_{j=0}^{r-1}\beta^j
       \sum_{i=0}^{n_j-1}\alpha^{n_j-1-i}
                   \left(\frac{\tau(N_{ji})}{2}\bmod2\right).}
\]
Indeed \(0\le d_j<M\) and the
[Euler marker](quadratic_line_radius_strip_singular_riesel_window.md)
applies at every position. Multiplication by \(\alpha\)
is coordinatewise, so no extension multiplication table
is needed. At the primary widths there are two numerator
terms, and the geometric series can be replaced through
the requested coefficient by
\((1+\alpha q^M)^{2^{22}-1}\) by Frobenius.

For \(k=22\) the [replay](quadratic_line_radius_strip_singular_homogeneous_margin.py)
uses \(z^{44}+z^5+1\), tested by the full Frobenius
identity and the gcd tests at 4 and 22. The tag
generator is hexadecimal **fe622270c1c** in ascending
polynomial bit order. It has exact order
\(2^{22}+1=5\cdot397\cdot2113\). The
[one-word field](quadratic_line_radius_strip_singular_one_word.md)
at \(k=24\) covers the larger equal plan.

Inspect the arms in order. Select the first nonzero
coordinate and run the [norm-one pair decoder](quadratic_line_radius_code.md).
In brief, for distinct tags \(x,y\) with \(w=x+y\),
conjugation gives \(xy=w/\bar w\). The sum cannot
be norm one because the group has order coprime to
three. The sum and product determine the roots, and
the listed tag interval checks their addresses.
A singleton is its own tag. Verify the recovered
count and sum, then submit one address for proof.
Any failed decode or proof ends the run. Charge
every arm with three or more primes as a possible
false stop. This policy needs at most one proof.

### Why the stride may be shared

Let \(V=\varphi(m)/m,\ \epsilon=2^{-120}\).
The [independent harmonic sieve](quadratic_line_radius_strip_singular_one_word_check.py)
gives \(.03240017066179<V<.03240017180909\).
Let \(l,h\) be the outward bounds on \(1/(VU\log2)\)
and \(1/(VL\log2)\) respectively, rounded down and
up at \(10^{-24}\) and widened by \(\epsilon\).
Use
\[
 c_n=\binom n2(h^2+\epsilon),\qquad
 g_n=nl-c_n .
\]

For **every fixed stride** the number \(K_j\) of
primes in arm \(j\) satisfies
\(n_j l\le\mathbb E[K_j\mid b]\le n_j h\).
Indeed each position has \(J\) consecutive terms
in a reduced class modulo \(m\). Apply the
[explicit cyclotomic GRH bound](quadratic_line_radius_strip_grh.md)
at its translated endpoints. For two positions
\(i<i'\) within this arm the
[pair calculation](quadratic_line_radius_strip_singular_one_word.md)
uses \(w=u_j+ib\). Enlarge to the rectangle
\(0\le w<J+iB,\ 0\le b<B\). For fixed \(w\) the
second prime now varies with step \(m(i'-i)\),
of the same inverse totient ratio as \(m\) because
\(i'-i<Y\). Count the second primes, then the first
ones on the \(w\) progression. Their main terms per
slot are bounded by \(h\), with endpoint shifts below
\(2^{-300}X\). At either stage the sum of endpoint
errors is below \(2^{\lceil U/2\rceil+30}\) and
\(\lceil U/2\rceil+30+300<166097000\).
The enlargement factor is below \(1+2^{-300}\)
since \(B/J=2^{-1000}\).
This proves \(\mathbb E\binom{K_j}2\le c_{n_j}\)
**after averaging over the stride**.

The probability of any marked composite at a
specified position is at most
\[
 e=\frac{62}{(166098000-120)\log2}
       \left(\frac4{25Y}+\frac1{Y^2-1}\right)
     +2^{-60}+2\epsilon
     <2.569\cdot10^{-15}.
\]
The replay rounds the first term up at \(10^{-24}\).
This uses the [progression square tail](quadratic_line_radius_strip_riesel.md)
at the new start count. A marked composite has
the form \(p f^2,\ f>Y\) prime to \(m\). Up to \(Y^2\)
the cofactor \(f\) is prime. Through \(2^{60}\)
use interval Brun–Titchmarsh with \(2/V<62\).
The larger tail costs at most \(2^{-60}\) plus the
endpoint count \(2^{\lceil U/2\rceil}/J\).

First ignore all composite marks. Write
\(s_j(b)=\Pr(1\le K_j\le2\mid b)\) and
\(z_j(b)=\Pr(K_j=0\mid b)\).
Pointwise \([1\le K\le2]\ge K-\binom K2\),
so \(\mathbb E_b s_j(b)\ge g_{n_j}\).
Also \(z_j(b)\ge\max(0,1-n_jh)\) for **each** \(b\).
Given \(b\) the starts are independent. Success
includes the disjoint events of empty preceding
arms and a decodable current arm. Hence the floor is
\[
 \boxed{\displaystyle
 \mathbb E_b\sum_j s_j(b)\prod_{i<j}z_i(b)-e\sum_jn_j
 \ \ge\ \sum_j g_{n_j}\prod_{i<j}\max(0,1-n_ih)-e\sum_jn_j .}
\]
Every schedule evaluated below has \(n_i h<1\) on
every arm, so its factors simplify to \(1-n_i h\).
For two arms the credited event, before the composite
debit, is exactly
\[
 \{1\le K_0\le2\}\ \cup\
 \{K_0=0,\ 1\le K_1\le2\}.
\]
The first arm gets priority even if it reports a pair
and the second reports a singleton. Every case with
\(K_0\ge3\) gets zero credit, including an apparent
singleton, an apparent pair or a vanishing word.
If \(K_0=0\), every \(K_1\ge3\) also gets zero
credit. The debit covers a composite mark anywhere.
Thus a bogus report can consume the sole proof attempt
only outside the credited event after these exclusions.
At two equal widths the bound reduces to
\((2-nh)(nl-\binom n2(h^2+\epsilon))-2ne\).
At \(n=3100000\) the separate mixed-event loss from
the first arm possibly blocking the second is precisely
the subtraction \(nh\,g_n\) from \(2g_n\) in this bound.

For independent strides the stronger recursion starts
at \(v=0\) and updates backward by
\(v\gets g_n+(1-g_n-c_n/3)v\). Indeed
\(\Pr(K\ge3)\le c_n/3\), the current arm is independent
of the suffix, and the expression increases in the
current good probability. Subtract \(e\sum n_j\)
at the end. Each independent stride costs another
166,097,000 random bits. With two strides a common
denominator is the product of the two binomials,
generically four terms, and each numerator component
also carries the other binomial.

| Ordered widths | Shared stride | Independent strides |
| --- | ---: | ---: |
| 2,097,152 and 4,194,304 | .532149702247 | .542795443139 |
| 3,100,000 twice | .521601278995 | .540547824652 |
| 4,973,600 twice | .592592530917 | .658435837283 |
| 1,870,000 and 3,740,000 | .500737005148 | .508604309936 |
| 2,097,152 three times | .540134005310 | .555814630568 |
| 1,300,000, 1,500,000 and 2,750,000 | .506767473719 | .514415927426 |

### How many positions can extra arms save?

For intuition, suppress the small errors and diagonal
and let \(\lambda_j=n_jh\). At fixed two-arm total
\(t=\lambda_1+\lambda_2\) the objective is
\[
  t-t^2/2+\lambda_1\lambda_2^2/2 .
\]
It is maximized by \(\lambda_1=t/3,\lambda_2=2t/3\),
reaching half at \(t=3/4\). At equal widths
\(\lambda(2-\lambda)^2/2\) peaks at \(2/3\)
with value \(16/27\). For a single progression,
even perfect decoding of triples and higher sets
cannot force a materially larger hit probability
near mean one using only these first and pair
constraints. For example, at exact mean one and
equal marginal \(1/n\), put mass \(1/n^2\) on each
singleton and on each unordered pair, and the rest
on empty. Every marginal and pair rate matches the
product model and the nonempty probability is only
\(1/2+1/(2n)\). A better guarantee would need
additional information about prime multiplicities.

The finite search scales each ratio vector by one
integer. For monotonicity write \(x=nh\), so
\(g_n=Cx-B_0x^2\) with
\(C=(l+(h^2+\epsilon)/2)/h\) and
\(B_0=(h^2+\epsilon)/(2h^2)\).
The stated bounds give \(.999999<C<1\) and
\(.5<B_0<.500001\). Through 6,400,000 total visits,
\(\sum x_j<.86\). The derivative in \(x_j\) is the
preceding survival product times
\(C-2B_0x_j-\text{suffix floor before debit}\),
less \(e/h\). The product is at least .14, the
suffix is at most the sum of later \(x_i\), and
\(e/h<2\cdot10^{-8}\), so the derivative is positive.
This justifies bisection and the adjacent comparisons.

| Relative widths | First passing unit | All visits | Bits | Previous unit | Passing unit |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1, 2 | 1,865,104 | 5,595,312 | 88 | .499999849328 | .500000000124 |
| 1, 1 | 2,849,626 | 5,699,252 | 88 | .499999966027 | .500000058647 |
| 1, 1, 1 | 1,828,715 | 5,486,145 | 132 | .499999910422 | .500000073293 |
| 3, 4, 8 | 361,840 | 5,427,600 | 132 | .499999615875 | .500000465642 |
| Four equal | 1,349,049 | 5,396,196 | 176 | .499999944622 | .500000175862 |
| Eight equal | 659,558 | 5,276,464 | 320 | .499999600862 | .500000101965 |

For any number of arms with \(0\le x_j\le1\),
\(g_{n_j}\le x_j-x_j^2/2\le1-e^{-x_j}\)
and \(1-x_j\le e^{-x_j}\). Iterating backward
bounds this certificate above by
\(1-\exp(-h\sum n_j)\). Hence more than **5,171,165**
visits are necessary within this calculation.
The largest remaining reduction from 5,595,312 is
under 7.59%, and the number of extension coordinates
increases with each arm.

## Shared input and end-to-end price

Set \(R=2^{a-3}=4^{58755471}\) and \(W=m/24=RP\).
All the \(A_j\) and \(d_j\) have the same residue
\(c=(C-7)/24\bmod W\). Project the Euler power to
\[
      G(z)=\sum_{k\ge0}[q^{c+kW}]E(q)^7 z^k.
\]
The identical packed query uses \(G\), indices
\(\lfloor A_j/W\rfloor\), and stride
\(M/W=T/m+b\). The first 58,755,471 sections all
select degree one modulo four because
\(c=(R-1)/3\bmod R\). A fixed odd section of
stride \(P\) completes the projection. Numerator
offsets after these sections are differences of
the start indices plus multiples of \(T/m+b\).
This is a common input to all components and draws.

The degree remaining even after this projection is
at least \(2^{166107699}\) at the first position.
Indeed \(m<2^{166085108}\) and \(N_{j0}>X\) give
\(\lfloor(N_{j0}-7)/m\rfloor\ge2^{166107699}\).
Materializing the series
is infeasible. Each coordinate of the answer still
equals a separate rational coefficient with a different
endpoint. Packing alone gives no reduction in the work
of acquiring any coordinate. A useful further test
would be a costed method to evaluate just the shifted
functionals of \(G\) together, including production of
every retained coefficient. The larger prefix also
changes the parameters of the earlier fixed-section
obstructions, which would need to be rechecked here.

Verify the selected \(N\) with the
[centered Riesel criterion](quadratic_line_radius_strip_singular_riesel_window.md).
Require \(V_{(N+1)/4}=0\bmod N\) for
\(V_j=(2+\sqrt3)^j+(2-\sqrt3)^j\), and write
\((N+1)/D=Dc'+t,\ -D/2\le t<D/2\). Require
\(c'=0\) or \(t^2+4c'\) nonsquare. These conditions
are necessary and sufficient independently of GRH.
Use the half-trace and ordinary trace ladders for
proof and independent replay. With \(p=U-a-1\)
and \(s=a-2\) count \(2p+s=546874713\) modular
squares on each path and \(8p+3s=2069987909\)
combined linear operations.

At 6.6899224 ms per square, proof and replay take
84.68865 days fused or 108.64684 days at another
1 ms per linear operation. Reserve 75 days for
wheel construction, sampling, packing, tag lookup,
gap checks, certificates, checking and retries.
Charge 1 ms per position. Include all section
preparation, transforms, field arithmetic and
delivery in the remaining coefficient allowance.

| Widths | Fused seconds | Separate linear seconds |
| --- | ---: | ---: |
| \(2^{21},2^{22}\) | 17,732,609 | 15,662,621 |
| Two of 3,100,000 | 17,732,701 | 15,662,713 |
| Two of 4,973,600 | 17,728,954 | 15,658,966 |
| 1,870,000 and 3,740,000 | 17,733,291 | 15,663,303 |

Two separately computed equal-price components of
the primary query would have 7,831,310–8,866,304
seconds each. The coefficient algorithm and hardware
rates remain open. The [direct comparison](quadratic_line_deep.md)
remains 252,934–253,125 modeled T4-years.

## Controls

For \(a=7,9\) and fresh \(11,13\) take \(m=15D\),
\(X=8m,\ C=X+D(2D^{-1}\bmod15)-1\), \(J=2\),
and \(S=(17+b)m,\ 0\le b<4\). Enumerate all starts
and widths in the protocol. All inputs pass the same
wheel. Compare direct divisor parity with the packed
recurrence at full Euler indices and again after
the common section. Check both proof paths and the
centered test against trial division on every label.

| Heights | Draws | Label visits | Prime visits | Extra marks | Conditional checks | Dependent mixtures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 7, 9 | 128 | 1,312 | 316 | 4 | 24 | 5 of 6 |
| 11, 13 | 128 | 1,312 | 396 | 56 | 24 | 5 of 6 |

All answers and verdicts agreed. The joint occupancy
patterns factored exactly at each fixed stride.
Averaging strides violated factorization in 10 of
12 cases. All 137 full-field tests through two
marks on 16 tags passed, including the boundaries
of both address intervals. These finite controls
give no empirical rate extrapolation. An independent
prime-researcher checked the rate, geometry, stopping
rule and proof prices and supplied the general
nonnegative continuation correction above.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_homogeneous_margin.py
~~~

System Python lacked FLINT on the first import.
The import attempt and offline replay used .12 and
.66 M4 CPU seconds, .16 and .80 wall seconds,
total .78 CPU and .96 summed wall seconds, peak RSS
34,799,616 bytes. No production powers, GPU, cloud
or model training.
