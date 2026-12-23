# Truncating the small-prime test on the ordinary wheel

## Protocol · 2026-12-20

Keep the [fixed wheel and two bands](prime_norm_window_wheel_twobands.md),
the 64-bit denominator of the [eleven-panel experiment](prime_norm_window_wheel_factorial.md),
one proof and independent replay, and the original charges
for every one of \(2^{23}\) positions. Test whether the
ordinary sum can stop at indices **near the cube root**
of a 100-million-digit label, retaining .50 net modeled
success. Compare with the \(2^{166096404}\) smaller-factor
scale of the explicit complete logarithm. Also test the
original eleven panels before changing the panel count.

Write \(X=2^{2r}\), \(r=166096404\), \(z=2^b\),
\(b\ge110730937\). A label without any prime divisor
through \(z\) is prime or a product of exactly two
primes, allowing repetitions. To count the latter
upper bound, use the full prime Dirichlet series twice.
Smooth the ordinary label interval and the interval
of the smaller prime separately. On nonprincipal
characters move the common Mellin line to
\(1/2+2^{-28}\), controlling the logarithm by
Borel–Carathéodory. On the principal character use
ordinary prime counts. Aim for relative excess at most
\(\log((2r-b)/b)+10^{-5}\) over the wheel prime rate.
Assume Dirichlet GRH. Try \(R=2^{r+192}\) in place of
the \(2^{r+128}\) short interval, enlarging through
\(2^{r+204}\) only if needed for the error. Retain
\(V=2^{r+240}\), and recheck padding, denominator,
digit bounds, signs, candidate supply and all debits.

Compare two reader contracts. One returns the first
rough rank or certifies emptiness. A second returns
only \(\sum(i+1)1_{\{\mathrm{rough}\}}\bmod 2^{20}\).
Credit a sole rough prime on this second policy and
charge both orientations of a prime and another rough
rank. Price even a composite nomination. Use the
conditional panel moment argument with the reference
offset upper bound, charging conditional errors and
the shared slope. For \(g=11,\ldots,120\) take
\(l=\min(2^{19},\lfloor2^{23}/g\rfloor)\). Report
the first passing cutoff for each useful boundary,
its predecessor and the first passing panel count
at the cube-root endpoint if any. Include proof and
reader time at fixed total exposure. Reject a proposed
reduction if it requires hidden work beyond its stated
cutoff, an unproved independence, or an absent empty
or multiple-hit charge. No end-to-end credit for an
unimplemented range sum.

Check direct divisor flags against the truncated
logarithm and compare miniatures against direct
prime-pair enumeration and character filtering.
Test repeated prime powers, an omitted endpoint,
failure below the cube root, multiple hits, rank
zero, the last rank and nonindependent panels.
Use one low-priority local thread, no GPU or cloud,
production draws, fitting or predictive holdouts.

### Extension at the first grid boundary

At 120 panels the two endpoint floors were .49735 and
.49313 to five decimals. Both best cutoffs occurred at
the largest tested panel count. At the same \(2^{23}\)
total slot allowance check every integer through 8,192
panels at the cube-root endpoint and report the first
crossing and adjacent failures, allowing rounding losses
in \(l\). Also compare powers of two through 8,192.
Recheck the numerator debit and give the setup sensitivity
when preparation must be repeated at every panel.
The first miniature run paired the panel laws in reverse
order and found no strict overestimate from marginal
substitution. Use all pairs of distinct conditional
summaries and retain both directions of disagreement.

## Result

A cutoff at **\(2^{110730937}\)** suffices at a modeled
.50 floor with one nomination, a deterministic proof
and independent replay. The first certified schedules
on the tested grid use **930 ordinary first-hit queries**
or **2,231 additive words**. Each word needs a zero
test at each rank inside the sum. With only eleven
full panels the corresponding cutoffs are
\(2^{153053121}\) and \(2^{162219706}\).

The argument counts the composite survivors directly
as products of two primes on a short progression.
It uses Dirichlet GRH for this probability estimate.
The explicit upper index falls by 55,365,467 bits from
the smaller-factor scale of the
[complete logarithm](prime_norm_window_wheel_factorial.md).
Even this shorter traversal is far outside the budget.
An affordable method to acquire the answers remains open.

### Draw and two reader contracts

Write \(r=166096404,\ X=2^{2r},\ Y=2^{25}\),
\(D=2^{110730965},\ P=\prod_{5\le p\le Y}p\),
\(B=P/\varphi(P)\), \(Q_0=18DP\). Keep the fixed
passing \(c\bmod P\) and ordinary labels
\[
  N(y)=X+1+D(3+18(c+Py)),\qquad y=v+a_j+iw .
\]
Use the [squared rounding law](prime_norm_window_wheel_twobands.md)
with \(R=2^{r+192},\ V=2^{r+240}\), one uniform
\(v<V\), a common uniform prime denominator in
\([2^{63},2^{64})\), a common odd slope \(0<w<2R\)
and fresh offsets \(0<a_j<R\). This lengthens the
short interval by 64 bits. The two short mask widths
remain 86 and 84 bits. Labels in the entire padded
range \(0\le y<V+2^{21}R\) lie in \([X,1.57X]\)
since \(P<2^{48402918}\). They are all \(17\bmod72\)
and pass the same wheel. Set \(l=\min(2^{19},
\lfloor2^{23}/g\rfloor)\), \(0\le i<l\), with
\(11\le g\le8192\) panels. Every slot still has more
than \(2^{166096620}\) prime lifts under the
[GRH endpoint bound](quadratic_line_radius_strip_grh.md).

Call a label rough if it has no prime divisor through
\(z=2^b,\ 110730937\le b\le r\). A prime is always
rough. For a rough composite, \(z^3>1.57X\) forces
exactly two prime factors counted with multiplicity.
Use either of the following policies.

* Ask for the least rough rank or a certificate of
  emptiness in each panel in order. Stop at the first
  answer with a rank. Credit the event that this rank
  is prime.
* Obtain \(\sum_{i<l}(i+1)1_{\{\mathrm{rough}\}}\bmod
  2^{20}\). Continue on zero, nominate one less than a
  value in \([1,l]\), and abort on any larger value.
  Credit only a first nonempty panel containing
  exactly one rough label, a prime. A collision or
  cancellation in any other case receives no credit.

Both policies charge one proof attempt and replay
even when the nomination is composite. The rough flag
is used only for selection.

### A uniform two-prime upper bound

Consider \(m\ge R/2\) consecutive lifts or \(m\) lifts
of step \(2j,\ 1\le j<2^{19}\), within the padded
range. The progression modulus \(Q\) is \(Q_0\) times
the step. Every added prime already divides \(Q_0\),
the class is reduced, \(Q/\varphi(Q)=3B\) and
\(Q<2^{160000000}\). In units of \(X\) take its
half-open label interval \([a_0,a_1)\) of length
\(\ell=Qm/X>2^{-7000000}\). Let \(L=\log X,\ \beta=b/(2r)\).
The rough fraction is at most
\[
   u=p_+\left(1+\log\frac{1-\beta}{\beta}+10^{-6}\right),
\]
where
\[
 p_-=(1-10^{-6})13404079617/10^{17},\qquad
 p_+=(1+10^{-6})13404080092/10^{17}
\]
bound the prime fraction as on the original panels.

For the composite contribution let \(w_0\) be the
outer [smoothed weight](prime_norm_window_wheel_caps.md)
on the label interval. Extend each end by
\(\epsilon=\ell 2^{-70}\) and convolve twice with
the centered uniform density of width \(\epsilon\).
For the smaller factor take a weight \(h\) on
\([\log z,\log\sqrt{1.57X}]\), extending each end
by \(1/2\) and convolving twice with the centered
uniform density of width \(1/2\). Both weights are
one on the original intervals and lie in \([0,1]\).
Every rough composite is counted at least once by
\[
 \sum_{\substack{p,q\ {\rm prime}\\ pq\equiv N(y_0)\bmod Q}}
             h(\log p)\,w_0(pq/X).
\]
In this sum \(q\) denotes a prime factor, separate
from the denominator used for the draw. The sum
allows both orderings and squares, and it relaxes
the lower bound on the second prime.

### Nonprincipal terms

Let \(\xi\bmod Q\) be nonprincipal and
\(P_\xi(s)=\sum_p\xi(p)p^{-s}\) on \(\Re s>1\).
For \(\Re s>1/2\) continue it by
\[
   \log L(s,\xi)-
       \sum_p\sum_{j\ge2}\frac{\xi(p)^j}{j p^{js}} .
\]
The log is the branch from the Euler product, valid
under Dirichlet GRH including for imprimitive characters.
Write \(\widehat w_0(s)=\int w_0(x)x^{s-1}dx\) and
\(\widehat h(t)=\int h(y)e^{ity}dy\). The twisted sum
is the integral with measure \(ds\,dt/((2\pi i)2\pi)\)
of
\[
  X^s\widehat w_0(s)\widehat h(t)P_\xi(s)P_\xi(s+it)
\]
over \(\Re s=2,\ t\in\mathbb R\). Thus both prime
series are complete. Only the external weight clips
the smaller prime.

Put \(\sigma=1/2+2^{-28}\) and
\(G(t)=1+2^{-27}\log(2+|t|)\). On a disc centered
at \(2+it\) of radius \(3/2-2^{-29}\), Abel
summation using complete periods gives
\(|L(s,\xi)|\le 2Q(|t|+3.5)\). At the center
\(|\log L|<1\) by the Euler product. The real part
of the logarithm minus its central value is below
\(2^{27}G(t)\). Borel–Carathéodory on the inner
radius \(3/2-2^{-28}\) costs a factor at most
\(6\cdot2^{28}\). The higher-power sum has modulus
at most \(\zeta(2\sigma)/(2(1-2^{-1/2}))<2^{30}\).
Consequently
\[
       |P_\xi(s)|<2^{58}G(\Im s),\qquad
                    \sigma\le\Re s\le2 .
\]

On the new line the two transforms are bounded by
\[
 \begin{aligned}
 |\widehat w_0(\sigma+it)|&\le
    \min(4\ell,4/|t|,64/(\epsilon^2|t|^3)),\\
 |\widehat h(t)|&\le\min(2^{28},2/|t|,32/|t|^3).
 \end{aligned}
\]
Use total variation and the third derivative measures,
or the two sinc factors for \(h\). Up to \(1/\epsilon\),
\(G\le1.04\). Integrate the first bound over positive
heights split at \(1/\ell,1/\epsilon\). The first two
pieces weighted by \(G^2\) cost at most
\(1.04^2(4+4\cdot70\log2)\). The last costs at most
\(64\int_1^\infty(1.04+2^{-27}\log v)^2v^{-3}dv<35\).
Both signs give a total below \(2^{10}\).
For \(h\) split at \(2^{-28},1\) to give a total
below \(2^8\) with weight \(G\). Since
\(G(t+v)\le G(t)G(v)\), the contour can be moved
for each fixed \(v\) with vanishing horizontal
integrals, and the new double integral is absolutely
convergent. Character orthogonality averages these
bounds. The total nonprincipal error per lift is
less than
\[
 \frac{X^\sigma}{m}\frac{2^{116+10+8}}{(2\pi)^2}
 \le 2^{2r/2^{28}-191+116+10+8-5}<2^{-60}.
\]

### Principal term

All primes in the support are larger than the wheel.
Extend \(p\) to \([z/e,e\sqrt{1.57X}]\). For each
such \(p\) count \(q\) in the enlarged label window
of length \((\ell+4\epsilon)X/p\), contained in
\([X/(2p),2X/p]\). The ordinary RH endpoint error
is at most \(2^{31}\sqrt{X/p}\) by the same
[prime estimate](quadratic_line_radius_strip_grh.md)
over \(\mathbb Q\). With \(\ell>2^{-7000000}\)
and \(X/p>2^{r-2}\), the prime count is at most
\[
     \frac{(1+2^{-65})\ell X}{p\log(X/(2p))}.
\]
Replace the inverse log by at most
\((1+2/L)/\log(X/p)\). Partial summation in \(p\)
replaces the sum of \(1/(p\log(X/p))\) by the
corresponding integral against \(dp/\log p\) with
error \(<2^{-1000}/L\). Indeed the positive decreasing
weight has derivative bounded in modulus by the
weight divided by \(p\), the endpoint error is
\(\le\sqrt p\log p\), and \(p\ge z/e>2^{110730935}\).
After multiplying by \(L\), the integral is
\[
  \int_{\beta-1/L}^{1/2+(1+\log(1.57)/2)/L}
                        \frac{dt}{t(1-t)}
     \le \log\frac{1-\beta}{\beta}+\frac{12}{L}.
\]
The integrand is below five there. Multiply by
\(\ell X/(m\varphi(Q))=3B\) before undoing the
normalization by \(L\). Since \(3B/L\le p_+\),
\(22/L+2^{-60}/p_-<10^{-6}\) covers the endpoint
extensions, log replacement, smoothing, and vertical
errors. Adding the prime upper rate proves the claim.

### From the one-sided rate to a stopped panel

Let \(M,K\) be the conditional mean counts of
primes and rough labels in one panel given \(v,w\)
and the shared denominator. Let \(S\) be the
conditional probability of the credited event
inside that panel, and \(B_0\) that of at least
one rough hit. Write
\[
  x=lp_-,\quad \lambda=1+2^{21}R/V=1+2^{-27},
  \quad s_p=l(p_+-p_-+\delta_2\sqrt{\lambda p_+}).
\]
Use the [squared multiplier bounds](prime_norm_window_wheel_twobands.md)
with the updated
\[
 C=\frac{2^{64}}{\log(2^{64})}
                -\frac{1.25506\,2^{63}}{\log(2^{63})},\qquad
 W=1.00001\,\frac{\lfloor(r+192+64)/63\rfloor}{C},
\quad\delta_1=2W+5/2^{63},\quad
 \delta_2=2\sqrt W+5/2^{63}.
\]
They are below \(3.499\cdot10^{-11}\) and
\(8.365\cdot10^{-6}\). The previous panel argument
gives \(EM\ge x,\ \|M-x\|_2\le s_p\). For two
distinct positions, a rough hit and a prime in
either specified order have probability at most
\[
       e_{rp}=\lambda(u p_++\delta_1\sqrt{u p_+}).
\]
Translate the first position to a common interval
and enlarge by positivity. At gap \(j\) the reference
slope uses step \(2j\) on \(R/2\) lifts for the second
flag. The transform error uses Cauchy on the two
padded flag norms. This uses only the upper rough
rate in either direction.

For the ordinary head set \(h=\binom l2 e_{rp}\).
Every uncredited prime has an earlier rough hit.
For the scalar set \(h=l(l-1)e_{rp}\) since another
rough hit anywhere suffices to lose credit. We have
\(M\ge S,\ E(M-S)\le h,\ ES\ge x-h\).
The [first-hit calculation](prime_norm_window_wheel_concurrent.md)
then gives
\[
 \|S-x\|_2\le r_s=(s_p+\sqrt{s_p^2+4xh})/2 .
\]
Indeed the squared norm is at most \(s_p\|S-x\|_2+xh\)
by inserting \(M\) and applying Cauchy.

Replace the conditional offset by its reference sum
of two half-interval uniforms, keeping the slope.
The resulting \(K_0\le lu\) pointwise by the short
interval estimate. For \(E_0=K-K_0\) the Fourier
norm bound gives
\(\|E_0\|_2\le l\delta_2\sqrt{\lambda u}\).
Also \(|E E_0|\le lR/V\), since the two shifted
intervals of uniform intercepts differ by less
than \(R\) at each end, and each flag is in
\([0,1]\). Thus
\[
 \frac{E[S B_0]}{ES}\le\frac{E[S K]}{ES}
 \le lu+\frac{x lR/V+r_s l\delta_2\sqrt{\lambda u}}{x-h}
 =t .
\]
This centering avoids needing a lower bound on
rough composites. Conditional independence across
panels and Jensen under the weight \(S/ES\), with
the decreasing convex \(L_g(t)=\sum_{j=0}^{g-1}(1-t)_+^j\),
give gross success at least
\[
                 (x-h)L_g(t).
\]
The proof credits the first nonempty rough panel
only. It allows repeats, correlated panels and
arbitrary contamination of later replies.

### A clipped arithmetic implementation

At rank \(i\) compute
\[
 U_i=\sum_{\substack{d\mid N_i\\d\le z}}
   (60A-30A^2+20A^3-15A^4+12A^5)(d)\pmod{7200},
\]
where \(A(n)=1_{\{n>1,\ (n,6P)=1\}}\) and powers are
Dirichlet convolutions. Mark \(U_i=0\). The
[degree-five clipped logarithm](prime_norm_window_sampler_log.md)
uses three Dirichlet products limited to \(z\).
The final zero test is inside the tagged sum. It
requires either the separate residues or an equivalent
operation before adding the tags. A full product at
the label or a zero test after summing changes the
arithmetic.

Outside a cube or two distinct squared primes, every
divisor is squarefree or has one doubling. Permuting
the factors of an ordered \(j\)-tuple gives orbits of
size \(j!\) or \(j!/2\). Thus the omitted terms of
\(60\log(1+A)\) after division by \(j\ge6\) are
zero modulo 7,200 on squarefree divisors, and modulo
3,600 on those with a doubling. With a square under
the cutoff the full sum is 30 modulo 60, so remains
nonzero. Otherwise it is \(60C_i\bmod7200\) for
the distinct small prime count \(C_i\). The zero
test works for \(C_i<120\). The
[cube and double-square debit](prime_norm_window_wheel_factorial.md)
is \(2^{-27}+2^{-215}\) across all positions from
the \(1/d+1/V\) bound on divisibility by any allowed
modulus \(d\).

For \(C_i\ge120\), take 42 of any 120 dividing primes
uniformly without replacement. A fraction at least
\(f=1-42(2r+1)/(120\cdot144000000)>0\) of the
subsets have product at most \(2^{144000000}\) by
Markov on the binary logarithm. The
[prime product bounds](quadratic_line_radius_strip_square_budget.md)
give \(\sum_{Y<p\le z}1/p\le\log(r/25)+.01<16\).
Count the corresponding squarefree products using
the same divisibility bound and divide by
\(f\binom{120}{42}\). The global charge is at most
\[
   \frac{2^{23}}f\left(\frac{16^{42}}{120\cdots79}
                 +\frac{2^{144000000}}V\right)<2^{-70}.
\]
Even the direct prime-list policy pays this and the
repeated-factor charges in the grid. One can test the
smallest prime directly by striking the positions
of one prime at a time and flags need only one bit.

### Thresholds and costs

Include the earlier .002002 execution charge,
\(13404080092/10^{17}\) false-mark charge,
\(2^{-59}+2^{-259}\) sampling, guard and digit
charges, and \(10^{-32}\) arithmetic pad. The
additional debit for the clipped log is
\(2^{-27}+2^{-215}+2^{-70}\). With up to 8,192
panels the sampler and guard bound still holds since
\[
 (1-2C/2^{63})^{4096}+3\cdot8193\,2^{64-166}
                        +2^{23-86}<2^{-59}.
\]
The overlapping digit windows depend on \(V\) and
the upper envelope for the shifts. The same 178,000
margin, 107,427,787 small products and 332,192,807
squares per power apply.

For any fixed panel count the bound increases with
the cutoff. The rough upper, pair loss and conditional
errors decrease and the credited numerator increases.
The [replay](prime_norm_window_wheel_rough.py) checks
each first passing integer and its predecessor using
65-digit arithmetic. All choices concern analytic
inequalities, with no selection on labels.

| Panels | Ranks each | First-hit cutoff bits | Additive cutoff bits |
|---:|---:|---:|---:|
| 11 | 524,288 | 153,053,121 | 162,219,706 |
| 12 | 524,288 | 142,003,201 | 151,676,955 |
| 13 | 524,288 | 133,614,520 | 143,518,025 |
| 14 | 524,288 | 127,152,391 | 137,126,577 |
| 16 | 524,288 | 118,110,967 | 127,998,364 |
| 32 | 262,144 | 114,528,524 | 119,875,731 |
| 64 | 131,072 | 112,633,001 | 115,433,879 |
| 120 | 69,905 | 111,711,095 | 113,250,934 |

At eleven panels the first-hit bound is .500000001687
versus .499999999520 one bit earlier. The additive
bound gives .500000001626 versus .499999999208.
The [earlier smooth-denominator design](prime_norm_window_sampler_smooth.md)
reaches shorter cutoffs in a different population with
multiple separate proof attempts. This calculation
retains one final nomination on the small wheel.

At \(b=110730937\) the upper ratio to the nominal
prime rate is about \(1+\log2\). Panel counts were
scanned individually since rounding the number of
ranks can reverse a crossing. Adjacent rows below
show both reversals. The cube-root boundary is the
limit of the two-prime argument. Below it an extra
factor may occur.

| Reader | Panels | Ranks each | Net floor | Seed bytes | Shared setup seconds per reply |
|---|---:|---:|---:|---:|---:|
| First | 929 | 9,029 | .49998652901 | 20,851,717 | 21,612.46 |
| First | 930 | 9,020 | .50000007705 | 20,851,780 | 21,589.22 |
| First | 931 | 9,010 | .49999478397 | 20,851,842 | 21,566.03 |
| First | 1,024 | 8,192 | .50004006536 | 20,857,631 | 19,607.40 |
| Additive | 2,230 | 3,761 | .49996976856 | 20,932,705 | 9,003.57 |
| Additive | 2,231 | 3,760 | .50000036642 | 20,932,767 | 8,999.54 |
| Additive | 2,232 | 3,758 | .49998657505 | 20,932,829 | 8,995.51 |
| Additive | 4,096 | 2,048 | .50020513166 | 21,048,863 | 4,901.85 |

Take a Julian year with 75 reserve days, 9,400 seconds
of setup, .0010003 per original slot, 4,981,829.14
projected T4 seconds and one CPU second for the
[base-3 primary and base-6 independent replay](prime_norm_window_translates.md).
That leaves 20,077,978.73908 seconds for all acquisition,
empty calls, generation, indexing, transfers and fault
handling. Charging 9,400 seconds separately for each
panel leaves 12,199.33 seconds per first-hit reply at
930 panels. At 2,231 panels the repeated setup alone
exceeds the remainder. The tape includes the full
intercept, 4,096 prime attempts and \(3(g+1)\)
166-bit words, giving
\(\lceil(166096644+4096\cdot62+3(g+1)166)/8\rceil\)
bytes. All short numerators, shifts and long quotients
must be computed.

At the same 11-panel count the additive arithmetic
index is shorter by 3,876,698 bits. With 2,231 panels
the index is shorter by 55,365,467 bits. If every
panel explicitly walks every prime through the cutoff,
the ratio of the old eleven-panel prime visits to
the new ones exceeds \(2^{55365458}\) by
\(\pi(t)>t/\log t,\ \pi(t)<1.25506t/\log t\).
This comparison grants the cost of other arithmetic
for free and assumes a separate traversal per panel.
Even a single pass through primes between \(z/2\)
and \(z\) still exceeds \(2^{110730908}\) visits.
The index reduction gives no measured end-to-end
speedup. At equal hypothetical prices per panel,
the eleven-panel change saves zero time and the
expanded schedule adds panel work. The decisive
test is a batched evaluation of the clipped flags
that also accounts for all zero replies and the
inner zero tests.

### Reproduction and review

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_rough.py
~~~

The replay checked 8,791 clipped sums, including
2,193 doubled cases, and the necessity of the fifth
term at 2,310. All 60 progression counts agreed with
direct prime pairs and character filtering. Twenty
contained a square, and five below-cube tests admitted
three factors. The policy checks covered 54 small
states, four false scalar addresses, and 378 panel
laws. Factoring shared mixtures overestimated six
and underestimated two. The initial reverse pairing
missed the strict overestimates. Four low-priority
M4 runs including this control and its diagnostic
used 1.62 CPU and 1.70 summed wall seconds, peak
RSS 23,674,880 bytes. An independent review checked
the log-series, Mellin and endpoint bounds and
reproduced both first crossings and the two dyadic
floors. No GPU, cloud, training, production candidates
or predictive holdouts were used.
