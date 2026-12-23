# Consecutive high words of a single Euler power

## Protocol · 2026-12-19

Try to replace a large ternary tower and a separate
localization circuit by extracting a single binary section
of fixed \(E^7\), \(E(t)=\prod_{j\ge1}(1+t^j)\). Start
from the Riesel marker \(4u^2+3v^2\) on the large
dyadic quadratic step \(B=3\cdot2^k\). Allow **every**
high word instead of selecting only triangular addresses.
Seek a cube-root-size \(N+1\) certificate and an explicit
conditional density on each block. Compare 9 blocks of
\(2^{26}\) bits and 8 of \(2^{32}\), as well as one
fewer block. Price the entire input, output, sieve,
proof and independent replay. The acquisition of a
section is an open problem at the start of this test.

* Fix a uniform low word in one reduced progression
  modulo \(3\cdot2^{110730937}\). Under Dirichlet GRH
  sieve for a second prime on a first-prime progression
  with level \(2^{27682500}\). Separate primes through
  1,024 in the denominator, and average the local
  collision factors over all **distinct** offsets.
  Charge marked composites after removing all primes
  through \(2^{19}\). Reject each proposed schedule
  unless its finite success bound exceeds one half.
* For \(a=4,\ldots,7\) test every \(1<N<2^{3a}/4\),
  \(N=-1\bmod2^a,\ N=1\bmod3\). Compare the centered
  gap criterion and both trace ladders with trial
  primality and a separate quadratic-ring power.
  Test the need for the centered sign and the zero
  quotient exception. Include independently planted
  products of the two permitted signs through \(a=12\).
* Use all low words at reduced heights \(a=4,5,6\),
  then fresh \(a=7\), widths 2, 4, 8 with \(K=3a-5-w\)
  where \(K\ge a\), and small-prime screen through
  13. Check all marks from the Euler product against
  direct norm counts and divisor parity. Check every
  output, its proof and the quadratic subqueries.
  Compare the dyadic root enumeration against the
  same bits. At widths 2 to 128 check every modulus
  through 128 in the distinct-pair inequality. Reject
  any failed identity. One low-priority thread,
  miniature powers only.

Before running the controls, also check the independent
reviewer's sharper denominator using the exact weighted
mean log of the small squarefree part. Allow all primes
through \(2^w\) in this part by permitting a negative
logarithmic lower bound for products exceeding the sieve
level. Check \(w=30,31\) for the eight-draw plan and
\(w=25\) for nine. Keep the initial fixed-cutoff method
for sensitivity. Include an all-mask comparison for
every reduced quadratic address in the block.

## Supply, marker and output

Take \(T=332192806,\ L=T+1,\ U=T+3,\ a=110730937,\ D=2^a\).
At width \(n=2^w,\ 1\le w\le32\), set \(K=T-w\).
Sample \(u\) uniformly with replacement using \(K-a\)
random bits. Put
\[
 j_0=2D^{-1}\bmod3\in\{1,2\},\quad J=2^{K-a},
 \quad C=D(j_0+3u)-1,\quad N_i=C+3\cdot2^K(n+i),
 \qquad 0\le i<n.
\]
This describes every \(C\) in \([0,3\cdot2^K)\)
with \(C=-1\bmod D,\ C=1\bmod3\). All labels are
\(7\bmod24\), in \([3\cdot2^T,6\cdot2^T)\), with
\(2^L<N_i<2^U=D^3/4\). The rational log checks put
every one at **exactly 100,000,000 digits**. The low
word recovers the draw and the quotient recovers the
position. The full grid has \(nJ=2^{221461869}\)
distinct labels at each width.

Let \(\Delta_h(q)\) sum \(q^{hv^2}\) over positive
odd \(v\). The [Eisenstein marker](quadratic_line_radius_strip_riesel.md)
counts positive odd \(4x^2+3y^2=N_i\) modulo two.
It equals \(\tau(N_i)/2\bmod2\), marking all primes
and only composites of type \(pf^2\) with \(p\)
prime and \(v_p(f)\) even. Necessarily \(3\nmid x\).
The two signs of an odd unit modulo six select exactly
one representative congruent to one. Euler's pentagonal
identity gives \(\Delta_1+\Delta_9=qE(q^{24})\).
Jacobi's identity gives \(\Delta_3=q^3 E(q^{24})^3\).
Thus the series on the required class is
\[
  (\Delta_1+\Delta_9)^4\Delta_3=q^7E(q^{24})^7 .
\]
A block is precisely the following list of binary coefficients
\[
    [t^{r+Q(n+i)}] E(t)^7,\qquad
          Q=2^{K-3},\quad r=(C-7)/24,\quad 0\le r<Q .
\]
Clear multiples of each prime \(5\le p\le Y=2^{19}\)
in place. The first index is \(-N_0/(3\cdot2^K)\bmod p\)
and the stride is \(p\). Submit the first remaining
mark for the two proof calculations. Charge failure if
it is composite. For a triangular mask at endpoint \(i\)
the labels \(N_i-3\cdot2^K h(h+1)/2\) in this block
also equal \(N_i+B-B(2h+1)^2\) for \(B=3\cdot2^{K-3}\).
A direct scan of a block needs no separate localization
queries.

## A cubic-size Riesel certificate

Write \(k'=(N+1)/D\) and \(V_b=(2+\sqrt3)^b+(2-\sqrt3)^b\).
For these labels the following two tests together are
necessary and sufficient.
\[
 \begin{split}
   V_{(N+1)/4}&=0\bmod N,\\
   k'&=Dc+t,\quad -D/2\le t<D/2,\qquad
   c=0\quad\text{or}\quad t^2+4c\ \text{is nonsquare}.
 \end{split}
\]
The [trace argument](quadratic_line_radius_strip_riesel.md)
gives necessity of the first and forces every prime divisor
to be \(\pm1\bmod D\). If composite, split into two
nontrivial factors. Their signs must differ, so
\(N=(Du-1)(Dv+1)\) for positive integers \(u,v\).
Each factor is at least \(D-1\), and \(N<D^3/4\)
forces \(u,v<D/2\) for \(D\ge16\). Therefore
\(t=u-v,\ c=uv>0\) and \(t^2+4c=(u+v)^2\).
Conversely for \(c>0\) a square gives positive integral
\(u,v=(\sqrt{t^2+4c}\pm t)/2\) with the required
product identity. The \(c=0\) exception keeps primes
with a small multiplier. The proof covers even \(k'\).

## Pair bounds under Dirichlet GRH

Use the [explicit cyclotomic bound](quadratic_line_radius_strip_grh.md)
at both endpoints of each half-open label interval
of length \(3\cdot2^K=3DJ\). They are divisible by
three. Put \(x_-=3/(U\log2),\ x_+=3/(L\log2)\),
\(\epsilon=2^{-120}\). The marginal lies between
\(x_- -\epsilon\) and \(x_+ +\epsilon\).
For a distinct pair with \(d=|i-j|\), restrict to
primes \(N_i\) first. At each \(p\ge5,\ p\nmid d\),
the bad event \(p\mid N_j\) selects one of the
\(p-1\) reduced residues for that prime \(N_i\).
All other primes can be omitted. Set
\(z=2^\ell,\ \ell=27682500\) and
\[
        G_d=\sum_{\substack{s\le z\\(s,6d)=1}}
            \mu^2(s)\prod_{p\mid s}\frac1{p-2}.
\]
The [Selberg square](quadratic_line_cells.md)
on these events bounds the joint probability by
\(x_+/G_d+\epsilon\). In detail the squarefree
least common multiple \(b\) in the expansion specifies
one reduced class modulo \(3Db\) for \(N_i\).
The common integral main term divided by \(J\)
and \(\varphi(3D)\) is at most \(x_+\). The
coefficient for \(b\) is \(1/\varphi(b)\) times
this same main term before the signed summation.
All moduli are at most \(3Dz^2<2^L\), both endpoint
errors together cost below \(2^{\lceil U/2\rceil+30}/J\),
and the absolute weights are at most one. Even
\(z^2\) such errors cost less than \(\epsilon\).
No independence between positions enters here.

For the averaging step use \(H=1024\) or \(H=n\).
Separate the squarefree part \(s\) supported on the
eligible primes through \(H\). Group the harmonic
sum through \(z/s\) by its radical outside the excluded
primes and primes through \(H\). At each remaining
prime the weight \(1/(p-1)\) is at most \(1/(p-2)\).
Removed primes contribute at most their full geometric
factors. Thus
\[
 G_d\ge
 \prod_{p\le H}(1-1/p)\prod_{\substack{p\mid d\\p>H}}(1-1/p)
 \sum_s\left(\prod_{p\mid s}\frac1{p-2}\right)\log(z/s).
\]
Even \(s>z\) is permitted by the negative logarithm.
For \(H=1024\), \(\log_2 s\le10240\).
For \(H=n\) the weighted mean of \(\log_2 s\) is
\[
 \sum_{\substack{5\le p\le n\\p\nmid d}}\frac{\log_2 p}{p-1}
 \le w(1+\log n)\le 741.782713 .
\]
Use this loss \(b_0\) in \((\ell-b_0)\log2\)
after factoring out the total weight.

For uniformly selected distinct ordered positions,
\(\Pr(m\mid d)\le1/m\). Indeed if \(n=qm+r_0\),
there are \(r_0(q+1)q+(m-r_0)q(q-1)\) such pairs.
Expand the positive multiplicative penalties for
\(p\mid d\) in the reciprocal bound. Replacing
each product of indicators by its \(1/m\) bound
cancels the small-prime factors exactly, since
\[
 (1-1/p)^{-1}(1+1/(p-2))^{-1}
                  (1+1/[p(p-2)])=1\qquad (p\ge5).
\]
The factors at two and three give 3. Above \(H\)
the extra bound is at most
\(\exp(\sum_{k>H}1/[k(k-1)])\le H/(H-1)\), and
there are no such factors when \(H=n\).
The averaged joint bound is \(x_+x_- R+\epsilon\)
with \(R<12.01627671\) for the fixed cutoff and
\(R<12.00042304\) for \(H=n\). In the latter case
\(R=U/(\ell-b_0)\). The replay rounds both reciprocal
log factors upward in the joint upper bound.

## Finite discovery floors

Let \(Z\) count primes in a block, \(m_1=n(x_- -\epsilon)\)
and \(m_2=n(n-1)(x_+x_-R+\epsilon)\).
For every integer \(t_0>0\),
\[
 [Z>0]\ \ge\
    \frac{2t_0 Z-Z(Z-1)}{t_0(t_0+1)}.
\]
For \(Z>0\) this follows from
\((Z-t_0)(Z-t_0-1)\ge0\). Take \(t_0=1+\lfloor m_2/m_1\rfloor\)
and use \(m_1,m_2\) in the right side to get \(g\).

A surviving composite mark \(pf^2\) has all prime
factors of \(f\) above \(Y\). Through \(f=2^{60}\)
count \(p\) in the reduced class obtained by dividing
the label by \(f^2\bmod 3D\). The endpoints shrink
by \(f^2\). The \(2^{60}\) combined GRH errors still
cost below \(\epsilon\). Up to \(Y^2\) such \(f\)
must be prime, giving the [dyadic tail](quadratic_line_radius_strip_riesel.md).
For larger \(f>2^{60}\), sum \(1/f^2+1/J\) to
\(2^{\lceil U/2\rceil}\). The resulting per-slot debit is
\[
 e=\frac3{(L-120)\log2}\left(\frac4{19Y}+\frac1{Y^2-1}\right)
                   +2^{-60}+2\epsilon .
\]
For \(b\) independent draws with replacement the
success floor is \(1-(1-g)^b-bne\). The lower bounds
below use the refined denominator. Values below one
half show a limitation of this certificate.

| Width exponent | Draws | \(t_0\) | One-block floor | Total composite debit, rounded up | Net floor |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | 9 | 6 | .070298943981 | .000001581 | .481090954986 |
| 26 | 8 | 11 | .076223650684 | .000002810 | .469681211434 |
| 26 | 9 | 11 | .076223650684 | .000003161 | .510103480241 |
| 30 | 8 | 168 | .082837274556 | .000044948 | .499262456045 |
| 31 | 8 | 336 | .083083082453 | .000089896 | .500290022955 |
| 32 | 7 | 672 | .083206534265 | .000157318 | .455464683745 |
| 32 | 8 | 672 | .083206534265 | .000179792 | .500738016506 |

At the fixed cutoff the eight-draw floors at 31 and
32 are .499813352880 and .500260432393. The nine-draw
floor at 26 already reaches .509665074147.

## What the block costs

Use \(E(t)^7=E(t^4)E(t)^3\). Euler and Jacobi give
addresses \(4P_i+T_v\), with \(P_i=i(3i-1)/2\) for
signed \(i\) and \(T_v=v(v+1)/2\) for \(v\ge0\).
For each \(i\) solve
\[
        j(2j+1)=r-4P_i\bmod Q .
\]
The signed map is bijective modulo two and its derivative
is odd. Newton lifting doubles the available precision.
The integer \(j\) corresponds to \(v=2j\) at \(j\ge0\)
and \(v=-2j-1\) otherwise. Production \(Q\) exceeds the
entire feasible interval for \(j\). There is at most one
lift per \(i\), yet the literal loop still visits more
than \(2^{166096390}\) pentagonal inputs. The high-word
range alone cannot price the actual acquisition.

For each of the two [trace ladders](quadratic_line_radius_strip_riesel.md)
allow \(U-a-1\) prefix steps and \(a-2\) tail steps.
Each takes at most 553,654,677 modular squares. At
6.6899224 ms per square on the provisional T4 model,
proof and replay take 85.73859 days together, or
110.08914 days with 1 ms per separate linear operation.
Reserve 75 days for setup, randomness, gap checks,
certificate, validation and retries plus one day for
the packed sieve. The full wheel product obeys
\(1/V<24\) by the [finite bound](quadratic_line_radius_strip_singular_budget.md).
Thus \(\sum_{5\le p\le Y}1/p<\log8<2.08\). Each block
needs at most \(2.08n+43388\) clears. Even eight blocks
at \(w=32\) fit in 72,000 seconds at a hypothetical
microsecond per clear, leaving 14,400 seconds for
all starting residues, scans and transfers. At 1 ms
per raw position the same plan would take 397.68 days
just for visits. These timings need measurement.

| Blocks | Maximum bytes per block at the listed widths | Random bytes in total | Seconds per block fused | Seconds per block with 1 ms linear work |
| ---: | ---: | ---: | ---: | ---: |
| 9 at 26 | 8,388,608 | 249,144,579 | 1,951,309 | 1,717,544 |
| 8 at 31 | 268,435,456 | 221,461,840 | 2,195,223 | 1,932,237 |
| 8 at 32 | 536,870,912 | 221,461,840 | 2,195,223 | 1,932,237 |

The time allowances include production of the entire
section before sieving. No implementation meets them.
On this population after the same wheel, applying the
GRH endpoint bound in each reduced wheel class costs
less than \(2^{-120}\) relatively, since the extra
modulus has under 774,905 bits. The finite product
bounds give 6,781,164–6,824,203 independent trials
for half odds. At the full fused primary price on
every trial plus one replay, 1 ms per trial and
75 days of reserve this projects to 796,449–801,504
T4-years. This estimate assumes sampling the screened
population within that allowance.

## Checks

The [replay](quadratic_line_radius_strip_singular_riesel_window.py)
checked 16,256 pair inequalities. All 1,814 trace cases
agreed with trial division, including 477 primes, 19
with \(c=0\). The trace alone happened to make no
errors there. Of 106 planted products, 43 passed
the incorrect uncentered gap test. The independent
review checked the centered criterion and pair
argument, and proposed the weighted log improvement.

| Heights | Blocks | Labels | Marks | Primes | Screened extras | Quadratic masks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4, 5, 6 | 147 | 504 | 186 | 156 | 6 | 504 |
| 7 | 448 | 1,536 | 396 | 354 | 6 | 1,536 |

All Euler, direct norm, divisor parity and lifted root
counts agreed, as did the two trace verdicts and every
triangular restriction. Raw miniature frequencies do
not estimate production odds. Two local M4 runs, including
a second pass with outward rounding on both reciprocal
logs, took .74 CPU seconds, .83 summed wall seconds and
up to 19,709,952 bytes RSS. Displayed floors agreed.
No production powers, accelerator or cloud.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_riesel_window.py
~~~

