# What first strikes can replace in the prefix search

The [23-read plan](grid_order_new_theta36_axisprefix.md) screens only one
group through 150 million. Even with **all ten maps through \(2^{28}\)**,
the exact stride and 731 chances to name a prime, a rule using those data
has **less than 0.065662%** chance of success on a fresh draw. With just
one final nomination, 50% success requires at least **20 further bits**
about the draw. The exact prefix procedure uses 23. This narrows the
scope for replacing its costly binary reads with a pattern predictor.

[Interval replay and exhaustive reduced controls](grid_order_new_theta36_axisbypass.py)

| Prefix plan | Screen information granted | Upper at 731 | Guesses needed for 50% | Extra bits needed with one guess | Extra bits needed with 731 |
|---:|---:|---:|---:|---:|---:|
| 26 | none | 0.001857% | 19,689,869 | 25 | 15 |
| 25 | 127 | 0.008373% | 4,365,480 | 23 | 13 |
| 24 | 16,384 | 0.016495% | 2,215,913 | 22 | 12 |
| 23 | \(2^{28}\) | 0.065662% | 656,970 | 20 | 10 |
| 22 | \(2^{44}\) | 2.78281% | 40,234 | 16 | 6 |
| 22 | \(2^{55}\) | 47.33947% | 8,872 | 14 | 4 |

The guess and bit counts are lower bounds. The \(2^{44}\) row uses
only the earlier part of the 22-read plan's screen. The \(2^{55}\) bound
is loose because it grants free discovery of **any** prime anywhere in
the largest group and only analyzes the selector on the other nine.

## Observation model

Use the [prefix draw and widths](grid_order_new_theta36_axisprefix.md#sampling-and-decisions).
Thus \(X=2^N,\ N=332192810,\ W=9699690,\ S=4Wq,\ r=1+S/2\), and
\(K=\lceil X/S\rceil>2^L,\ L=221243920\). After drawing the certified
q, draw one uniform \(B\in[2K,3K)\) and ten independent uniform
\(A_i\in[K,2K)\). All draws are integral. The candidate at j is
\(n_{i,j}=r+S(A_i+jB)\) for \(0\le j<w_i\). Allow \(2^{-40}\) for
the [good-q exception](grid_affine_depth.md#prime-count-on-one-attempt).

Give the selector q, B, each cell's first eliminating prime through Y
or survival, and arbitrary coins and training data independent of the
starts. It can compute overlaps, scores and any joint analysis from
these observations. It may receive b additional binary answers about
the hidden data, including adaptively chosen questions of unlimited
complexity. Each of at most g nominations returns a primality bit.
The selector sees the hidden starts and numerical label information
only through these channels. A procedure using other parts of the raw
labels needs a separate analysis.

For each sequence of b answers, pad early stops and follow the path
where all nominations fail. A successful nomination belongs to this
list for the actual answer sequence. Taking all sequences gives at most
\(g2^b\) addresses per fixed observation. Thus a bound \(D+gP\) on
success from the observations alone becomes \(D+g2^bP\) whenever D
pays for discarded events common to all nominations. The replay finds
the smallest integer m with \(D+mP\ge1/2\).

## Short screens

Write \(C(x)=\prod_{p\le x}p/(p-1)\), \(a=C(19)/(N\log 2)\),
\(a_+=a(1+2^{-58})\), \(a_-=a(1-2^{-59})N/(N+28)\). For the
unscreened case each fixed position has prime probability at most
\(a_+\) at every stride by the
[long-stride estimate](grid_order_new_theta36_circle.md#the-moment-bound-with-a-common-stride).

For Y equal to 127 or 16,384 grant every \(A_i\) modulo
\(P_Y=\prod_{19<p\le Y}p\). Given all disclosures the starts remain
independent and uniform on their progressions. Each has length at
least \(2^h\), where \(h=L-\operatorname{bitlength}(P_Y)-1\).
For a chosen position the step is \(SP_Y<X\), so a nonreduced
progression has no primes. The [interval Brun–Titchmarsh bound](grid_circle_precision.md#a-bound-for-progression-cells)
otherwise gives
\[
              P=\frac{2C(Y)(1+2^{-492})}{h\log 2}.
\]

## Controlling all the longer maps

For the 28- and 44-bit screens keep all ten groups. For 55 use groups
2 through 10, revealing \(A_1\) freely. Each retained group has the
following parameters. The disclosure cutoff d, stride cap c and
allowance t are inputs. The common cap H and second level s come from
the replay. The H column rounds upward.

| \(\log_2Y\) | d | c | t | H | s |
|---:|---:|---:|---:|---:|---:|
| 28 | 10,000,000 | 1.21 | 15,000,000 | 89,395,542 | 65,574,125 |
| 44 | 9,000,000 | 1.09 | 6,000,000 | 207,428,081 | 6,557,855 |
| 55 | 6,200,000 | 1.135 | 8,000,000 | 188,746,941 | 15,898,425 |

For each group grant \(A_i\) modulo every prime through d. Run an
auxiliary first-strike screen omitting every prime dividing B. These
primes either eliminate the full group or leave it alone. The disclosures
allow restoration of every such elimination through d. The chance that
one is needed above d in any of the k retained groups is at most
\[
  R_0=k\sum_{d<p\le Y}(1/p+1/K)^2 \le k(1/d+2^{-100}).
\]
Use the right side for the charge. The probability that
\(C_B=\prod_{19<p\le Y,\ p\mid B}p/(p-1)>c\) is at most
\[
 R_1=\frac{G_{100}+80^{100}2^{-L}}{c^{100}},\quad
 G_j=\prod_{19<p\le10000}\left(1+\frac{(p/(p-1))^j-1}{p}\right)
 \exp(v e^v),\qquad v=j/10000 .
\]
Indeed the positive divisor expansion for B uses probabilities
\(1/e+1/K\) at divisor e. The tail uses
\(e^x-1\le xe^v\) at \(x=j/(p-1)\le v\) and telescopes
\(\sum_{n>10000}1/(n(n-1))\). Both charges cover all nominations.

Fix B with \(C_B\le c\). On one group let \(S_x\) count auxiliary
survivors. Its ideal mean is
\[
 m_x=w_i\prod_{19<p\le x,\ p\nmid B}(1-1/p)
 \le M_x=A/C(x),\qquad A=\lceil w_i C(19)c\rceil,\quad d\le x\le Y .
\]
For the ideal second moment use the [fixed-stride pair expansion](grid_affine_sanity.md#survivor-count-at-fixed-b)
on the subset \(p\nmid B\). In the sum over distinct pairs replace
\([e\mid j-j']\) in each positive divisor term by \(1/e\) with
denominator \(w_i^2\). The local factors then cancel. The diagonal
adds \(m_x\). On the actual interval the order-255/256
[inclusion-exclusion error](grid_order_new_theta36_axisprefix.md#thinning-an-oversized-group)
is below \(2^{-820}\) for singles and pairs. Hence
\(E_A(S_x-m_x)^2\le m_x+2^{-700}\).

Use the [first-strike cost](grid_order_new_theta36_rowmask.md#cost-of-a-typical-transcript)
\(F=\log_2 Q+2E\), where Q multiplies the disclosed primes and later
hit primes and E sums the missed fractions times \(\log_2p\).
At the retained primes \(p>d\), center the drops at
\(b_p=m_{p-}/p=m_{p-}-m_p\). These decrease and are at most
\(M_{p-}/p<1/2\). Thus the same summation by parts applies with
center \(m_x\). The deterministic term uses \(3b_p-2b_p^2\), increasing
on this range. Replace \(b_p\) by \(M_{p-}/p\) **only in this term**
and add the omitted primes for an upper bound. The linked one-row
calculation with area A now bounds its deterministic part \(F_i\)
and the positive-deviation norm \(\sigma_i\). Its additional variance
terms are nonnegative. Use \(H=F_{\rm first\ retained}+t\) and charge
\[
       T=\sum_{i\ {\rm retained}}\frac{\sigma_i^2}{(H-F_i)^2}.
\]
Every denominator is positive. This estimate is uniform in the
retained B values.

## Combining ten independent starts after fixing the stride

For each auxiliary transcript let \(\pi_i\) denote its probability
under independent uniform residues. Apply the
[two upper squares and smoothing estimate](grid_order_new_theta36_rowmask.md#bounding-the-chance-for-a-chosen-position)
with \(L=221243920,\ m=350000,\ s=\lfloor(L-128-H-2m)/2\rfloor\).
The first square uses level \(2^{E+m}\), the second \(2^s\).
The 512-bit factors of q all exceed Y and
\(q/\varphi(q)<1+2^{-492}\). The second square omits factors of q.
Write
\[
 \eta=\exp[-m^2/(2(\log_2Y)(110622000+m/3))],\qquad
 U=(1+2^{-80})/(1-\eta).
\]
For a fixed good transcript the actual joint probability of it and
primality at a fixed address in that group is at most
\(\pi_i U C_+(Y)(1+2^{-492})/(s\log 2)\), with
\(C_+(Y)=e^\gamma\log Y(1+0.2/\log^2 Y)\). With just the first
square the transcript alone has probability at most \(\pi_i U\).
Omitting primes dividing B from the auxiliary screen adds no conditions
to either square.

Fix the full tuple of transcripts, coins and any freely disclosed start.
The nomination is fixed. Apply both squares on its own group and just
the first on each other retained group. The hidden starts are independent
at fixed B. The product weights \(\prod_i\pi_i\) sum to one, including
all possible tuples before truncation. Consequently the bound for g
nominations in retained groups is \(T+gP_0\), where
\[
             P_0=U^k C_+(Y)(1+2^{-492})/(s\log 2).
\]
This calculation charges no extra factor k on the selected address.

## Paying for the largest group at the deepest screen

Let J count primes on group 1 of width \(w=19350000\). Use
\(F_j=E[J(J-1)\cdots(J-j+1)]\) in this section. The
[long-stride argument](grid_order_new_theta36_circle.md#the-moment-bound-with-a-common-stride)
gives \(F_1\le wa_+\) and \(F_2\le1.014344(wa)^2\).
For a lower bound on pairs, take its same \(2^{44}\) bins of consecutive
strides. At indices \(i<i+d\), write \(k=A_1+iB\). **Intersect**
the k intervals over the bin of length l. This leaves
\(K-i(l-1)\ge K(1-2^{-18})\) choices. Each prime \(r+Sk\) then
allows the full bin for the second value \(r+Sk+SdB\). The ordinary
two progression estimates each give density at least \(a_-\), discarding
the favorable gap factor. The exceptional conductor can affect only
gaps divisible by a fixed integer at least 668, since the conductor
exceeds \(25878772920=667\cdot4W\). Thus
\[
       F_2\ge(1-2^{-18})(1-1/w-1/668)(wa_-)^2>0.24108153 .
\]

For a triple of indices \(i,i+d,i+e\), \(0<d<e\), enlarge the k
interval instead, costing at most \(1+2^{-18}\). Fix a prime
\(n=r+Sk\). To keep both other labels prime requires avoiding
\(p\mid(n+SdB)(n+SeB)\) for \(p\le Z=2^{110620000}\) coprime to S.
Here \(p<n\). The number of forbidden residues is
\[
 t_p=[p\nmid d(e-d)]+[p\nmid e].
\]
Indeed the two roots coincide when both gaps are units with the
same residue. A gap divisible by p gives no root.

Use a [Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
at level Z, of local density \(t_p/p\). Its denominator dominates
\[
 \sum_{\substack{uv\le Z\\(u,Sd(e-d))=1\\(v,Se)=1}}\frac1{uv}.
\]
Group by the radical of uv. At prime p, the full local geometric sum
is \((1-1/p)^{-t_p}\le(1-t_p/p)^{-1}\), including the empty choice.
Restoring excluded factors costs at most
\[
 (C(19)(1+2^{-492}))^2 C_*(d)C_*(e)C_*(e-d),
 \qquad C_*(d)=\prod_{p\mid d,\ p>19}p/(p-1).
\]
The unrestricted sum is at least \((\log Z)^2/2\) by integration.
The interval error in the expanded square is at most
\(Z^2(1+\log Z)^2/l<2^{-1000}\), since each term for divisors h and j
uses at most \(\tau(h)\tau(j)\) residues and \(l\ge K/2^{45}\).

Sum the symmetric gap product over ordered distinct triples, dividing
by \(w^3\). Hölder bounds it by \(G_3\), since each cubed pair factor
averages to at most \(G_3\) by the same positive divisor expansion.
Therefore
\[
 F_3\le(1+2^{-18})w^3a_+
 \left[2G_3(C(19)(1+2^{-492})/\log Z)^2+2^{-1000}\right]<2.211104.
\]
Cauchy–Schwarz on \(J\sqrt{(J-1)_+}\) and \(\sqrt{(J-1)_+}\)
shows
\[
 \Pr(J\ge1)=F_1-E(J-1)_+
      \le F_1-\frac{F_2^2}{F_3+2F_2}<0.469851.
\]
Call the unrounded upper bound u. In the shallower cases use \(u=0\).
The retained-group estimate holds at every fixed good B and every
freely disclosed start. Consequently the combined upper bound is
\[
     2^{-40}+R_0+R_1+u+(1-u)(T+g2^bP_0).
\]
If the last parenthesis exceeds one the bound is already trivial.
The stride and skipped-prime exceptions are paid outside this expression's
conditional calculation.

## Reduced checks

The replay exhausted all 592,900 pairs of starts modulo 385 for four
shared strides. All 124 transcript probabilities matched exact counts,
including whole-line elimination handling. A one-bit selector using
overlap ranks and up to two guesses succeeded on 411,599 draws. The
union of both possible answer paths covered 507,712. All 1,253 local
two-gap examples matched the forbidden-root count and the inequality
for the harmonic pair sum. The full-size bounds use interval arithmetic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisbypass.py
~~~
