# Signed theta twists for locating primes

## Protocol · 2026-12-19

Use the [pure row](quadratic_line_radius_strip_singular_port.md)
with \(Y=2^{20}\) and the same \(B,D,X\), enlarging the
position set. Retain the fixed power \(2^{48}\) of the
center. For a positive odd position choose its sign so
that \(t=4j+1\). Try weighting its marker by
\(\alpha^j\) for \(\alpha\) of order \(2^{19}-1\).
Stop at the first nonzero answer and obtain the third
and fifth powers of the weights there. Require decoding
with up to three marks, allowing a zero answer on
triples. Test a cheaper first answer using the three
colors \(\omega^t\), for \(\omega^3=1,\ \omega\ne1\).
Use only the first and pair bounds for the stopping rule.

* At \(n=510000\), compare 24 and 25 independent first
  answers. At \(n=382500\), compare 33 and 34 three-color
  answers followed by all three wide answers. Use the
  previous GRH bound and a Selberg level \(2^{109900000}\).
  Check the wheel size, actual difference factors, composite
  marks, position count and witness cover. Reuse the first
  eight fixed witnesses, adding eligible primes in order
  if needed. Allow the full cost of proof and replay.
* Check every singleton, pair and triple among the first
  24 tags, extremes of the large signed interval and a
  four-mark ambiguity. Verify the three-color identities
  by independent series calculations. Compare the direct
  marked sums at pure exponents 1, 3, 5 and fresh 7, 9
  with the polar endpoint formula. Reject an identity
  on any discrepancy. No full-size labels or scoring
  from the small prime frequency.

After these checks, test a direct substitution
\(\Delta(\alpha q^B)\) on the original \(2^{18}\)
positions. Check all squared addresses for uniqueness.
Verify a recursive conversion of every twist to a
polar input through degree 255 and count the full-size
packed operand widths. Include the dense conversion
cost even if a future implementation can bypass it.

## Three conditional acquisition plans

Under Dirichlet GRH, assuming exact answers within the
budget below, a row with **510,000 positions** needs
at most **25 first moments and two additional moments**
for a lower success probability of **.500219361198**.
A **382,500-position** version uses **34 two-bit answers
and three 19-bit moments** for **.505888626313**.
At the original width, **50 ordinary answers and one
19-bit twist** suffice for **.500198216063**.
Each plan allows one terminal proof and independent replay.
The cost of the interior coefficient calculation is open.

### Enlarged complete support

Use the [pure construction](quadratic_line_radius_strip_singular_port.md)
with
\[
 X_0=3^{209590328},\quad B=3^{209590315},\quad
 D=3^{69863447},\quad Y=2^{20},\quad
 m=2^{48}D\prod_{5\le p\le Y,\ p\ {\rm prime}}p .
\]
Choose an independent uniform center with replacement in
\(B(2n-1)^2+(X_0/2,X_0)\) from one CRT class.
Impose \(2^{48}\mid A,\ A=1\bmod D\), the
[eight witness residues](quadratic_line_radius_strip_singular_witness.md),
and \(A=6\bmod547\). At all remaining wheel primes from
five choose the least residue with \(3A\) nonsquare.
The eight witnesses leave three positions uncovered at
the larger width. The ninth prime \(547=(1+3\cdot27^2)/4\)
covers all three. The replay checks the new Jacobi sum
and both cubic tests at each prime, including the
nonsquare restriction on \(3A\).

Write \(v=2i+1,\ 0\le i<n,\ N_v=A-Bv^2\). A wheel
divisor from five would make \(3A\) square. Every label
is a unit, \(5\bmod8,\ 1\bmod D\), and has a noncube
witness for the cited deterministic cubic trace and
centered gap test. The last label exceeds \(X_0/2\),
above the 100-million-digit threshold. The next jump
is \(8nB>X_0\). Even at the larger width,
\(A<652566X_0<D^3\). All differences have the form
\(4B(j-i)(i+j+1)\), smooth through \(Y\).

There are 82,023 wheel primes from five and their
product has binary logarithm below 1,547,605 by dyadic
bins. Thus \(\log_2m<112278597\). The center count is
between \(2^{219914211}\) and \(2^{222000000}\), giving
at least that lower supply of distinct last labels.
Sample 222,000,128 bits per draw and reject the incomplete
last multiple of the count at cost below \(2^{-128}\).

### Signed addresses and the three moments

Use the [marker](quadratic_line_radius_strip_other_forms.md)
\(f(N)=\tau(N)/2\bmod2=[q^N]F(q)^5\) at
\(N=13\bmod24\), with
\(F(q)=\sum_{v>0,\ v\ {\rm odd}}q^{v^2}\).
Give \(v\) the unique sign \(t=\pm v\equiv1\bmod4\)
and put \(j=(t-1)/4\). The resulting
indices run once through \(-n/2,\ldots,n/2-1\).
In the field of 19 binary coordinates take \(\alpha\)
with polynomial \(z^{19}+z^5+z^2+z+1\). The complete
cycle through the \(P=2^{19}-1\) nonzero words verifies
the field and order. Thus all \(x_v=\alpha^j\) are
distinct. Define
\[
 \Theta_u(q)=\sum_{j\in\mathbb Z}\alpha^{uj}q^{(4j+1)^2},
 \qquad
 S_u=[q^A]F(q)^5\Theta_u(q^B)
     =\sum_{v:\, f(N_v)=1}x_v^u .
\]
Stop at the first \(S_1\ne0\), which detects every
singleton and pair. Acquire \(S_3,S_5\) on that center.
The three words determine any set of at most three
marks, even a triple with zero first word if the other
two words are supplied. This uses the same power-sum
principle as the [block calculation](theta_block.md).

For \(a=S_1,\ b=S_3,\ c=S_5\), let \(d=b+a^3\).
If \(d=0\) return the singleton \(a\) when nonzero
and the empty set otherwise. For a pair or triple
pad to three roots \(x,y,z\) with zero when necessary.
Then \(d=(x+y)(y+z)(z+x)\ne0\). Newton's identities give
\[
 e_2=(c+a^2 b)/d,\qquad e_3=d+a e_2 .
\]
Indeed \(d=ae_2+e_3\) and \(c=a^5+be_2+a^2e_3\).
Scan the allowed tags for roots of
\(T^3+aT^2+e_2T+e_3\), validate the three moments,
and take one recovered position for the full proof.
An invalid decoding is a failure. A concrete collision
of the three moments inside the large domain is
\[
 \{479673,435029,127724,345741\}
 \quad\hbox{and}\quad \{137012,255448,308321\}.
\]
These are field words. Their union is the set of
nonzero vectors of a binary three-space scaled by
\(\alpha^{4493}\). Each power \(1,3,5\) is a product
of fewer than three binary linear functions by
Frobenius, so its sum over the space vanishes.
The probability calculation charges all such failures.

### A two-bit first answer

In the four-element field let \(\omega^2+\omega+1=0\).
Take
\[
 \Theta(q)=\sum_{t\equiv1\bmod4,\ t\in\mathbb Z}
                 \omega^t q^{t^2}.
\]
The three colors have \(n/3\) positions each since
\(t\equiv j+1\bmod3\). Stop at the first nonzero
\([q^A]F(q)^5\Theta(q^B)\). It detects every singleton
and every pair of different colors. Acquire all three
wide moments at that stop, including when \(S_1=0\).

This first mask has a short expression in the ordinary
ternary substitutions. Let \(V=F(q^3),\ S=F(q)+F(q^9)\),
with conjugation on coefficients alone. Then
\[
       \Theta+\bar\Theta=S,\qquad
       \Theta\bar\Theta=F^3/S,\qquad S^3=V .
\]
The first identity drops multiples of three. For the
second put \(Q=q^8,\ E(x)=\prod_{i\ge1}(1+x^i)\).
Jacobi's triple product gives
\[
 \sum_j z^j q^{(4j+1)^2}
 =q\prod_{i\ge1}(1+Q^{4i})(1+zQ^{4i-1})(1+z^{-1}Q^{4i-3}).
\]
Multiply by \(\omega\) at \(z=\omega\), then take
the norm using
\((1+\omega u)(1+\omega^2u)=(1+u^3)/(1+u)\).
The result is \(q^2E(Q)^9/E(Q^3)=F^3/S\), since
the pentagonal number theorem gives \(S=qE(q^{24})\)
by choosing the odd sign congruent to one modulo six.
Adding the [two quartics](quadratic_line_radius_strip_singular_section.md)
on \(F,V\) and \(V,F(q^9)\) gives \(S^4=VS\).
The first quartic also gives \(1+F^3/V=V^3/F\).
Consequently \(\Theta/S\) solves \(w^2+w=F^3/V\)
with constant coefficient \(\omega\). For the inverse
\(\psi\) of \(F\) and \(\phi_d(X)=F(\psi(X)^d)\),
\[
 \frac{\Theta(\psi(X))}{X}
  =\left(1+\frac{\phi_9(X)}X\right)
    \left[\omega+\sum_{i\ge0}
          \left(\frac{\phi_3(X)^3}X\right)^{2^i}\right].
\]
This uses two ternary substitutions and at most 37
binary dilations through the required precision in
\(X^8\). The truncated products still cost work.
For example \(\phi_3=X^3S_0(X^8)\) where
\(S_0(y)=1+yS_0(y)^4\), and
\(\phi_9=\phi_3\circ\phi_3\). The recursion for
\(S_0\) needs at most 20 levels through degree
\(2^{37}\) as its term orders are \((4^i-1)/3\).

### Probability of a usable first stop

Apply the [endpoint and two-form bounds](quadratic_line_radius_strip_singular_budget.md)
with \(U=332192831,\ L=332192809,\ \mathcal H=219801000\),
\(\ell=109900000,\ \epsilon=2^{-120}\). Write
\(x=m/(\varphi(m)U\log2)\) and
\(\delta=1/(2\log^2Y)\). The finite product bounds give
\[
 \frac{1.781\cdot20(1-\delta)}U < x
 < \frac{1.782\cdot20(1+\delta)}U,\qquad
 m/\varphi(m)<25 .
\]
Under Dirichlet GRH the marginal is at least
\((1-\epsilon)x\). Endpoint errors divided by the
center count are below \(2^{\lceil U/2\rceil+29-\mathcal H}\).
The joint probability for any specified pair is at most
\(c_2=2(xU/\ell)^2+\epsilon\). Indeed every prime
above \(Y\) excludes distinct indices, and
\(\mathcal H>2\ell+54+120,\ 1+\ell<2^{27}\)
absorb the Selberg remainder at level \(2^\ell\).
Every composite mark has form \(p f^2,\ f>Y\).
The same progression Brun–Titchmarsh count through
\(f\le2^{60}\), then the elementary large-square tail,
give the per-row debit including random rejection
\[
 c=n\left[
 \frac{50(1+\epsilon)\,48}{(\mathcal H-120)\log2}
       \left(\frac1{Y^2}+\frac1{210Y}\right)
       +2^{-60}+\epsilon\right]+2^{-128}.
\]
It is below \(3.650\cdot10^{-8}\) and
\(2.737\cdot10^{-8}\) respectively.

For the ideal prime marks let \(K\) be their count,
\(C\) the number of unordered same-color pairs
(zero for distinct tags), and \(s,h\) the probabilities
of a nonzero first word at \(1\le K\le3\) and \(K\ge4\)
respectively. Pointwise,
\[
 [\mathrm{good}]\ \ge\ K-\binom K2-C+2[\mathrm{bad}].
\]
There is equality through two marks. At three the
right side is nonpositive, and at four or more the
first two terms sum to at most \(-2\). Hence \(s\ge g+2h\)
where
\[
 g=\min_x \left[n(1-\epsilon)x-P_*c_2\right],\qquad
 P_*=\binom n2+\begin{cases}
 0&\text{distinct tags},\\
 3\binom{n/3}2&\text{three colors}.
 \end{cases}
\]
Take the two endpoints of the same \(x\) by concavity.
At a lower continuation probability \(v\le2/3\),
\[
 s+(1-s-h)v\ge g+(1-g)v+h(2-3v)\ge g+(1-g)v .
\]
All planned continuation floors lie in this range.
With independent centers a lower bound through \(r\)
rows is \(1-(1-g)^r-rc\), using a union bound for
the charged errors. No independence between positions
in the same row is used.

| Positions | \(g\) floor | One fewer row | Planned cap | Net floor |
| ---: | ---: | ---: | ---: | ---: |
| 510,000 | .027362196222210 | .486159620360 | 25 | .500219361198 |
| 382,500 | .020521687139140 | .495536224442 | 34 | .505888626313 |

These are finite conditional lower bounds rounded down.
The comparison at one fewer row tests this certificate.

### One ordinary twist at the original width

Keep the original \(n=2^{18},\ Y=2^{19}\) and eight
witnesses. After the first ordinary odd row acquire
just \([q^A]F(q)^5F(\alpha q^B)\). Its tags
\(\alpha^{v^2}\) are distinct. Indeed \(P\) is prime
by trial division, so equal squares require equality
or opposite residues. Distinct positive odd integers
at most \(P\) cannot sum to \(P\) or \(2P\).
Decode the word by a table of all 262,144 addresses.
Charge failure on all nonsingleton odd rows using
\([K=1]\ge K-K(K-1)+3[K\ge3\ {\rm odd}]\).
The [original stopping proof](quadratic_line_radius_strip_singular_budget.md)
thus gives the same .500198216063 floor. This variant
uses one extension-field coefficient in place of the
[one full vector](quadratic_line_radius_strip_singular_descent.md)
on the winning row. Its advantage depends on the price
of evaluating a twisted scalar directly.

## Conversion and price

For any of the five weighted series \(\Theta_*\), set
\(W(X^8)=\Theta_*(\psi(X))/X\). Choose \(2^K>A\),
\(0<c_0<B,\ L_0=2^Kc_0\equiv A\bmod B\) and
\(M=(L_0-A)/B\). Since \(2^{48}\mid M\), the
[terminal unit](quadratic_line_radius_strip_singular_port.md)
is one at \(J=\lfloor(A-B-5)/(8B)\rfloor<2^{37}\).
The weighted answer is exactly
\[
 [X^{L_0-5}]\phi_B(X)^{M+1}W(\phi_B(X)^8)
 =\sum_{j=0}^J C_j W_j,\qquad
 C_j=[X^{L_0-5}]\phi_B(X)^{M+1+8j}.
\]
A dense implementation requires delivery of \(C\).
For a mask with address weights \(w_i\), write
\(T_i=i(i+1)/2,\ H(x)=\sum x^{T_i},\
G(x)=\sum w_i x^{T_i}\). There are only \(n\)
source addresses. Since \(F(x)=xH(x)^8\),
\(W(F(x))H(x)=G(x)\). The logarithmic derivative
\(xF'(x)/F(x)=1\) gives
\[
 W_j=[x^j]P_0(x)E_0(x)^j,\quad
 P_0=G/H,\qquad E_0=H^{-8}.
\]
On each binary plane split into even and odd outputs.
With \(\mathcal S_b\) extracting degrees \(2i+b\)
to degree \(i\), recurse on \(\mathcal S_0P_0\)
and \(H^{-4}\mathcal S_1P_0\) with the same \(E_0\).
This follows since \(E_0(x)=H(x^2)^{-4}\).
At length \(N_0=J+1\), the initial product and the
odd children cost at most
\(N_0(1+\operatorname{bits}(J)/2)\) summed truncated
operand widths per plane. At each level the child
lengths sum to \(N_0\) and at most half is odd.
Prepare the shared reciprocal by \(D_{2r}=H D_r^2
\bmod x^{2r}\) from \(D_1=1\), stopping at the
required precision for less than \(3N_0\) extra width.
Also charge \(O(N_0\log N_0)\) split and join work
per plane, dilations, dot products and storage. The
masks can be shared across centers at the same width.

| Positions | \(J\) cap | Packed bytes for one 19-bit mask | Summed product widths in bits |
| ---: | ---: | ---: | ---: |
| 510,000 | 130,049,944,290 | 308,868,617,692 | 48,183,504,359,816 |
| 382,500 | 73,153,133,040 | 173,738,690,973 | 27,103,235,791,691 |
| 262,144 | 34,359,806,586 | 81,604,540,645 | 12,403,890,177,907 |

The first two plans need up to three wide masks,
the second also a two-bit mask. The reply ceilings
are 513, 125 and 69 bits respectively. Count 1 ms
per position per probe including the extra answers,
75 days for CRT, sampling, setup, decoding, gap checks,
output, independent checking overhead and retries,
and the [two proof paths](quadratic_line_radius_strip_singular_witness.md)
at 6.6899224 ms per modular square, assuming fused
linear operations through scale 547 in the wider
plans. Proof and independent replay take 90.23–101.97
projected T4-days. Let \(W_*\) cost one wide moment,
\(T\) the two-bit answer, \(R\) the ordinary bit and
\(Q_*\) the direct 19-bit twist. Include all input
generation, transforms, field arithmetic, intermediate
storage and delivery in the prices. Entries give
remaining total seconds and the equal-price threshold
per requested coefficient, rounded down.

| Plan | Visits | Product / square 1 | 1.5 | 2 |
| --- | ---: | ---: | ---: | ---: |
| \(27W_*\) | 13,770,000 | 17,246,454 / 638,757 | 16,465,963 / 609,850 | 16,232,272 / 601,195 |
| \(34T+3W_*\) | 14,152,500 | 17,246,072 / 466,110 | 16,465,580 / 445,015 | 16,231,890 / 438,699 |
| \(50R+Q_*\) | 13,369,344 | 17,246,855 / 338,173 | 16,466,363 / 322,869 | 16,232,673 / 318,287 |

An extension-field answer may cost many ordinary
binary evaluations. These are limits for an affordable
evaluator. The [direct project estimate](quadratic_line_deep.md)
remains 252,934–253,125 modeled T4-years. A decisive
next test is to contract the two-bit mask through the
interior substitutions using its quartic and quadratic
identities while bounding the number of retained
coefficients. Full vector materialization would still
incur the open interior cost.

## Checks

The [replay](quadratic_line_radius_strip_singular_twist.py)
verified all 2,324 singleton, pair and triple inputs
on the first 24 tags, the boundary triple on the entire
domain and the explicit four-mark ambiguity. The two
510,000-position scans together took .253–.277 seconds.
Tables used 4,194,300 packed bytes and .043–.051 seconds
to construct. All squared addresses at the original
width were distinct. Recursive conversion agreed with
triangular elimination on all 19,968 bits through degree
255, including the independent cubic mask expression.

For \(A=1792\bmod2304\) through 25,000, \(A\ge B+13\)
and \(J\le255\), use the same positions for direct
divisor counts and the polar method. At \(B=3^s\),
\(s=1,3,5\) and the reserved \(7,9\), 37 centers gave
201 labels and 185 answers, 141 nonzero. Every answer
agreed. These are arithmetic controls on common inputs.
There is no training, ranking or prime-frequency fit.
The full conditional argument awaits independent review.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_twist.py
~~~

Three local M4 runs used .12, .42 and .56 CPU seconds,
.16, .45 and .59 elapsed seconds, 1.10 CPU and 1.20
summed elapsed seconds in total, peak RSS 47,906,816
bytes. No production powers, accelerator or cloud.
