# Sampling contiguous intervals on two dense prime populations

## Protocol · 2026-12-18

Take the [ternary line](quadratic_line_radius_strip_ternary_line.md)
and the squared-wheel line below. Conditional on at least .87
primes per \(2^{23}\) indices over each full population separately,
seek at least half odds with 23 parity answers, including a
\(10^{-6}\) debit for composite marks. Allow arbitrary prime
locations subject to proven sieve inequalities. Use independent
uniform starting points for consecutive windows, including all
repeats and overlaps. For each starting point charge the loss at
both population edges.

* Fix a two-root Selberg level \(2^{55000000}\), a joint upper
  probability of \(1.33\cdot10^{-12}\) and 4,096-slot windows.
  Compare six, seven and eleven groups with the same width,
  the larger 8,192-slot width and the independent singleton
  control. Bound the minimum sufficient global mean for each
  certificate to within \(10^{-6}\) and count all starts, replies
  and interval visits. Reject any claimed floor below one half.
* Check both complete wheel sizes by a quotient sieve. Test the
  denominator inequality on small exact sums. For every binary
  population of length ten use two independent width-four windows,
  every pair of legal starts, the ordered-pair moment bound, the
  interval coefficient and odd descent. Look for positive-density
  populations on which every window gives an even answer. Use
  one low-priority local process and no production powers or
  new prime labels.

## The populations and the assumption

Let \(D=3^{104795164}\) and \(P_j=\prod_{5\le p\le 2^j}p\) over
primes. Take the full consecutive range of labels
\(D^2/2<N<D^2\) in one unit class \(C\bmod m\).

* For \(m=8DP_{25}\), take \(C=5\bmod8,\ C=1\bmod DP_{25}/7\)
  and \(C=2\bmod7\). The sampling estimates also cover the
  original \(C=1+4DP_{25}\).
* On the [squared-wheel line](quadratic_line_radius_strip_square_line.md)
  take \(W=3^bP_{24}\) with \(b\) minimal for \(W^3\ge D^2\).
  Use \(m=8W^2,\ C=5\bmod8,\ C=1\bmod W^2/49,\ C=2\bmod49\).

Index the labels by \(N_i=N_0+mi,\ 0\le i<H\), where \(N_0\)
is the least one in the range. Let \(\rho\) be the fraction
that are prime. The hypothesis is **\(\rho\ge\mu/2^{23}\)**
over the chosen population, first with \(\mu=.87\). No
assumption about short-interval counts or independence of
primality is included. The hypothesis needs separate validation
for each choice of class and step.

The [replay](quadratic_line_radius_strip_dense.py) used the
[floor-quotient sieve](cf_sieve.py) and each prime's dyadic
bin endpoints. These are strict bounds.

| Product | Prime count | Lower \(\log_2\) | Upper \(\log_2\) |
| --- | ---: | ---: | ---: |
| \(P_{24}\) | 1,077,869 | 23,600,394 | 24,678,263 |
| \(P_{25}\) | 2,063,687 | 47,260,026 | 49,323,713 |

The logarithm series gives \(166096405<\log_2D<166096406\).
In particular \(P_{24}^6<D\), so \(3^{2b}\ge D^{4/3}/P_{24}^2>D\)
and \(D\mid W^2/49\). With \(D^{2/3}\le W<3D^{2/3}\)
and \(|H-D^2/(2m)|\le1\) this gives, for **both** steps,
\[
 H>D^{2/3}/145,\qquad 2^{110730920}<H<2^{119000000}.
\]
For the ordinary step use \(D^2/(2m)=D/(16P_{25})\).
The step has precisely the prime divisors through
\(B=2^{25}\) or \(2^{24}\), respectively. The
[Rosser–Schoenfeld upper product bound, Theorem 8](https://doi.org/10.1215/ijm/1255631807)
gives, by monotonicity of the product,
\[
 V=\frac m{\varphi(m)}
 \le 1.782\,(25\log2)\left(1+\frac1{2(25\log2)^2}\right)<31.
\]

## A uniform joint bound on consecutive positions

Choose a start uniformly from the \(J=H-n+1\) legal starts.
Here \(1\le n\le8192\). Each offset misses at most \(n-1\)
population entries. Its prime probability is at least
\(\rho-(n-1)/J>\rho-\epsilon\), with \(\epsilon=2^{-120}\).
For one or two specified distinct offsets put \(k=1,2\).
At any prime \(p>B\) there are exactly \(k\) forbidden starts
modulo \(p\), since \(m\) is a unit and \(n<p\).

Use the [Selberg square majorant](quadratic_line_cells.md)
at \(z=2^{55000000}\), below every label. On squarefree
products of the active primes let
\[
 G_k(z)=\sum_{d\le z}\prod_{p\mid d}\frac{k}{p-k}.
\]
Its complete-period mean is \(1/G_k(z)\). With the weights
bounded by one the endpoint cost on \(J\) starts is at most
\[
 \frac1J\left(\sum_{d\le z}k^{\omega(d)}\right)^2
 \le\frac{z^2(1+\log z)^2}{J}<\epsilon .
\]
The sum uses the squarefree support. CRT bounds each lcm error
by its number of forbidden tuples, and the ordinary divisor
function majorizes \(k^{\omega(d)}\).

Group the harmonic sum \(\sum_{r\le z}1/r\) by the product
of its distinct prime divisors above \(B\). Freely extend all
exponents at small primes to get \(V\), and at each active
prime in the product to get \(1/(p-1)\). Thus \(VG_1(z)\ge\log z\).
For the pair bound group the double sum over \(rs\le z\)
in the same way using the prime divisors of \(rs\). Each
active local factor is bounded by
\[
 (1-1/p)^{-2}-1=\frac{2p-1}{(p-1)^2}\le\frac2{p-2}.
\]
Consequently
\[
 V^2G_2(z)\ge\sum_{rs\le z}\frac1{rs}
 \ge\sum_{r\le z}\frac{\log(z/r)}r
 \ge\tfrac12\log^2 z .
\]
The last inequality integrates a decreasing function.
One position has prime probability below \(8.14\cdot10^{-7}\).
Any ordered pair of distinct positions in a window has joint
prime probability below \(1.323\cdot10^{-12}\). Round the
latter up to \(c=1.33\cdot10^{-12}\) throughout.

## A common composite debit

For \(N=5\bmod8\), the [Gaussian marker proof](quadratic_line_radius_strip_ternary_line.md)
gives one at every prime in \([q^N]\Delta^5\bmod2\).
Every composite mark has \(N=q_0s^2\) with \(q_0\) prime,
\(B<s<D\) and \((s,m)=1\). Overcount such pairs throughout.
For a uniform population index use \(U=\lfloor H/2^{60}\rfloor\).

* For \(B<s\le2^{60}\) the prime \(q_0\) occupies a reduced
  class modulo \(m\). Its candidates lie in an interval of
  length at most \(m(H/s^2+1)\). By the
  [interval Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
  the fraction for each \(s\) is at most
  \(62(1+\epsilon)/(s^2(110730920-120)\log2)\).
  The initial replay summed \(1/s^2\) over all \(s>B\).
  Restricting to the 48 permitted classes modulo 210 gives
  \(\sum 1/s^2\le48(1/B^2+1/(210B))\), by one first term
  and an integral per class.
* For \(2^{60}<s\le U\) the index lies in one residue
  modulo \(s^2\). The sum of \(1/s^2+1/H\) is at most \(2^{-59}\).
* For \(s>U\) put \(K=2^{120}D^2/H^2\), so \(q_0<K\).
  Use the first 256 primes from 5 upwards with product \(F\).
  At each such prime \(p\), the unit condition
  \(q_0s^2=C\bmod p\) permits only \((p-1)/2\) residues of
  \(q_0\). CRT bounds the number of possible \(q_0\) by
  \((K+F)/2^{256}\) including the final partial period.
  For each \(q_0\), the congruence modulo \(D\mid m\) has
  at most two roots \(s\bmod D\), by simple lifting at three.
  As \(s<D,\ F<2^{3072}\), the resulting fraction is below
  \(2\cdot145^3/2^{136}+\epsilon<2^{-112}\).

Each specified position in a random window costs at most
\(H/J<1+\epsilon\) times the population fraction. A union
bound over \(2^{23}\) slots gives **less than \(9.234\cdot10^{-8}\)**
for any composite mark. The first all-integer bound gave
\(4.040\cdot10^{-7}\). Both meet the original debit. After
including the elementary residue restriction, use \(10^{-7}\)
for all the comparisons below. Adaptive descent introduces no
new positions.

## From windows to 23 answers

Let \(K_n\) count primes in one window. The probability \(g\)
of odd prime parity satisfies
\[
 g\ge\mathbb E(K_n-K_n(K_n-1))
 \ge n(\mu/2^{23}-\epsilon)-n(n-1)c=:g_0,\qquad
 g\le n(8.14\cdot10^{-7})<1/2.
\]
Use widths \(n=2^b\). At stage \(j=1,\ldots,t\), take
\(r_j=2^{23-j-b}\) independent windows of width \(n\),
including all overlaps and repeats. New starts are independent
across stages. On the fixed population each window parity is a
function only of its own start. The stage-even probability is
\((1+(1-2g)^{r_j})/2\). Thus a lower certificate at these
positive values of \(g_0\) is
\[
 1-\prod_{j=1}^t\frac{1+(1-2g_0)^{r_j}}{2}
       -10^{-7}-2^{-104}.
\]
This is monotone in the assumed lower mean over the reported
range. The actual prime parity is used only in the proof.
If no composite mark occurs, every observed marker parity agrees.

With starts \(a_i\), one answer is the coefficient
\[
 [q^{N_{H-1}}]\Delta(q)^5 G_n(q^m)
       \sum_{i=1}^{r_j}q^{m(H-n-a_i)},\qquad
 G_n(z)=1+\cdots+z^{n-1}.
\]
All shifts are nonnegative. After an odd answer, query the
first half of the list and retain the odd half. At one remaining
window, bisect its interval in the same fashion. Each descent
query still has the displayed form with adjusted parameters.
Even if positions cancel in a sum, an odd parent has one odd
child. A hit at stage \(j\) uses \(j+\log_2r_j+b=23\)
answers. The maximum number of interval visits is
\(2^{23-b}-1+b\), counting the initial lists, the halving lists
and \(b\) final subintervals. Literal visits to individual
positions can reach \(2^{23}-1\).

Supply 119,000,128 random bits per window, reducing modulo \(J\)
and abandoning the trial on an incomplete last multiple. The
abort probability is below \(2^{-128}\) per window, below
\(2^{-104}\) even for the singleton control. Conditional on
acceptance the starts are independent uniform draws. All
windows can be drawn in advance or generated on demand.

## Exact comparisons

The [rational replay](quadratic_line_radius_strip_dense.py)
encloses the powers by repeated squaring rounded outwards on
a \(2^{-96}\) grid. Floor values below are rounded for display.
The last column gives the first sufficient mean on a millionth
grid. The preceding grid point fails this specific certificate.

| Width | Groups | Starts | Slots | Max interval visits | Floor at .87 | Sufficient mean |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 23 | 8,388,607 | 8,388,607 | 8,388,607 | .526161031576 | .796813 |
| 4,096 | 6 | 2,016 | 8,257,536 | 2,059 | .503866816975 | .859269 |
| 4,096 | 7 | 2,032 | 8,323,072 | 2,059 | .507042667973 | .850633 |
| 4,096 | 11 | 2,047 | 8,384,512 | 2,059 | **.510007719612** | **.842712** |
| 8,192 | 10 | 1,023 | 8,380,416 | 1,036 | .492989954213 | .888623 |

The eleven-group plan uses 30,449,157,752 random bytes,
including 1,024 starts in the first group. A full list need
only be retained until its descent or miss. The improved
interval count requires an evaluator which can process a
whole interval for less than 4,096 individual lookups.

The small replay checked 384 exact two-root denominator sums.
On every ten-bit population, 50,176 ordered start pairs gave
21,504 odd answers. Every descent recovered a mark. Seven
nonempty supports were invisible to all width-four starts.
For example repeating 1100 and truncating at length ten
puts two marks in every full window. A global count without
the pair estimate would leave this failure mode open.

## Price and remaining test

For the classes \(C=2\bmod7\) apply the
[deterministic cubic trace](quadratic_line_radius_strip_cubic_proof.md)
to the decoded label and replay it independently. The separate
[original offset](quadratic_line_radius_strip_ternary_line.md)
needs its own proof-base success charge. With the trace, two
41.9501–62.9251 day paths at the modeled T4 rates, 75 days
for setup and retries and 1 ms per planned position leave
616,267–773,853 seconds per answer or 6,883–8,644 seconds
per interval visit on the eleven-group schedule. These
are alternative divisions of the same 365-day budget.
They assume fused subtractions and include no learned model.
The global prime mean and the time to acquire an actual
interval coefficient remain unverified. The next test is
to obtain a whole restricted norm count within that allowance,
including seed generation and both endpoints.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_dense.py
~~~

The preliminary quotient census, initial all-integer bound
and final replay used .07, .10 and .08 M4 CPU seconds, with
.09, .11 and .10 wall seconds respectively. Total .25 CPU
seconds and .30 summed wall seconds, peak 21,725,184 bytes
RSS per process. No GPU or cloud runs.
