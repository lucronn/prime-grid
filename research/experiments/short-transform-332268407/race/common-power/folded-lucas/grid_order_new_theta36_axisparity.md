# One parity calculation across all odd residue classes

Screening only through **47** on a [single progression](grid_order_new_theta36_axis.md)
with a shorter slope range, **one 50-bit answer and at most one final
proof** give a success lower bound of **54.6926%**, conditional on
exact evaluation and the linked prime estimates. Each odd label uses
the same Laurent product, regardless of its residue modulo eight.
One changing cutoff can be replaced with a common endpoint at a total
error cost below \(5.86\cdot10^{-11}\) in the 270-million draws.

| Screen through | Line length | Raw proposals | Screened occurrences | Answer bits | Success above |
|---:|---:|---:|---:|---:|---:|
| 47 | \(2^{44}\) | 270,000,000 | 33,554,431 | 50 | 54.6926% |
| \(2^{32}\) | \(2^{32}\) | 350,000,000 | 8,388,607 | 46 | 52.2864% |
| \(2^{36}\) | \(2^{36}\) | 200,000,000 | 4,194,303 | 44 | 50.4755% |
| \(2^{50}\) | \(2^{44}\) | 270,000,000 | 4,194,303 | 44 | 55.7581% |

The [replay](grid_order_new_theta36_axisparity.py) agreed with independent
prime and square enumeration on 65,355 odd nonsquares. On small lines it
took 77.64 ms to produce the packed words versus 0.088 ms to classify
the sampled positions directly. The first explicit factor at prize size
contains more than \(2^{166096404}\) terms. Economical extraction of the
answer remains open. The first row replaces the deep
[coefficient reductions](grid_order_new_theta36_axisreduce.md) with
arithmetic modulo the 60-bit product of the primes through 47.

## One selector for each odd integer

The [direct CRT sampler](grid_order_new_theta36_axisfive.md) uses
the 50-bit version on a complete period of the primes through 37.
Five-wise independence suffices. One 612-byte matrix supplies all
address randomness after choosing the progression.

Take odd nonsquare n above one. Count positive integer pairs \((x,y)\)
with x odd in the following table.

| \(n\bmod8\) | Equation | Further conditions |
|---|---|---|
| 1 or 5 | \(x^2+4y^2=n\) | Any positive y |
| 3 | \(x^2+2y^2=n\) | y odd |
| 7 | \(x^2-2y^2=n\) | y odd and \(x>2y\) |

The residue conditions select exactly one equation. In
\(\mathbf Q(\sqrt D)\) for \(D=-1,-2,2\) respectively, the count
is half the number of ideals of norm n. These rings are Euclidean.
In the Gaussian case choose the odd coordinate first and write the
even coordinate as \(2y\). For the other imaginary case use the signs
of the coordinates. For the real case the unit \(1+\sqrt2\) of norm
minus one allows a generator of norm n. The fundamental interval
up to conjugation is \(0<\log((x+y\sqrt2)/\sqrt n)<\tfrac12\log(3+2\sqrt2)\),
equivalently \(x>2y>0\). The endpoints would make n a square or even.
[Derivation of the fundamental interval](grid_circle_sections.md#reading-the-three-norms)

If an inert prime occurs to an odd exponent, the count is zero.
Otherwise the number of ideals is the product of \(e+1\) over split
prime powers \(p^e\parallel n\). Its half is odd exactly when one split
prime has exponent one modulo four and all remaining exponents are
even. Conversely removing an odd square preserves n modulo eight, so
the prime with odd exponent then splits in the selected field.
Thus the parity marks exactly
\[
 n=p m^2,\qquad p\text{ prime},\qquad v_p(m)\text{ even}.
\]
Squares can be treated as arbitrary outputs below. Every surviving
square or extra mark is divisible by the square of a prime above the
screening cutoff.

## A common product and an exact alternative

For labels \(A\le n\le L\), use the following Laurent product over
\(\mathbf F_2\).
\[
 F(t)=\left(\sum_{\substack{x>0\ {\rm odd}\\ x^2\le 2L}}t^{x^2}\right)
 \left(\sum_{\substack{y>0\\4y^2\le L}}t^{4y^2}
       +\sum_{\substack{y>0\ {\rm odd}\\2y^2\le L}}t^{2y^2}
       +\sum_{\substack{y>0\ {\rm odd}\\2y^2<A}}t^{-2y^2}\right).
\]
On the negative term \(x>2y\) is equivalent to \(2y^2<n\). Thus
\([t^n]F\) may differ from the desired parity only because of a pair
with \(A\le2y^2<n\). The common product permits shortening the first
factor to \(x^2\le L+A\).

For exact moving cutoffs, attach \(z^x\) to the first factor and
\(z^{-2y}\) to the negative terms, extending their range to \(2y^2<L\).
Multiply by \(\sum_{j=1}^{\lfloor\sqrt{2L}\rfloor} z^{-j}\) and take
the constant term in z. The positive terms always qualify and the
negative terms require \(x-2y=j>0\). The direct replay implements
that condition by masking the disallowed low degrees of each negative
shift.

The packed implementation uses \(X(s)=\sum s^{\lfloor x^2/8\rfloor}\)
with x as in the shortened factor. At \(n=8d+r\), read degree d of
X times the following second factor, clipping each sum at its original
bound.

| r | Second factor |
|---:|---|
| 1 | \(\sum_{j>0} s^{2j^2}\) for \(y=2j\) |
| 3 | \(\sum_{y>0\ {\rm odd}} s^{(y^2-1)/4}\) |
| 5 | \(\sum_{y>0\ {\rm odd}} s^{(y^2-1)/2}\) |
| 7 | \(\sum_{y>0\ {\rm odd}} s^{-(y^2+3)/4}\) |

## Narrowing the progression

Use the [axis draw](grid_order_new_theta36_axis.md#draw-and-cost) with
\(N=332192810,\ X=2^N,\ T=2^{44},\ Y=2^{50}\) and either fresh
[certified q](grid_order_new_theta36_screenyield.md#choosing-the-progression).
Put \(D=\lceil X/q\rceil\). Draw V uniformly from 1 through
\(\lfloor D/2^{106}\rfloor\). Keeping V fixed, redraw Z uniformly
from \([0,D)\) until \(A=1+q(D+Z)\) is coprime to V, with 4,096 attempts.
The labels are \(n_i=A+iqV,\ 0\le i<T\) and \(L=n_{T-1}\).

The narrower slope reduces the lower bound on the second-prime
interval length to \(X/2^{107}\). The [four-term estimate for q](grid_order_new_theta36_reuse.md#simultaneous-prime-estimates)
at the widths used here has expected error below \(2^{-400}\) in
both plans, as the replay checks. Markov's inequality permits a
common bound \(2^{-256}\) at cost below \(2^{-144}\).
The new second-endpoint error multiplied by \(q/\varphi(q)\)
obeys
\[
 (1+6\cdot 2^{107-143}+2\cdot 2^{44+107-256})(1+2^{-492})
 <1+2^{-33}.
\]
The interval enlargement fell to at most \(1+2^{-62}\) since
\(TV/D\le2^{-62}\). Their product is below the old
\((1+2^{-26})(1+2^{-43})\). The exceptional-conductor multiplier
and finite-box rounding still fit the old bounds. Thus we can use
the [same moment bounds](grid_order_new_theta36_axis.md#why-a-common-slope-can-work)
\(D_P,D_S\) for the normalized prime and survivor counts U and W.

## Cost of the common endpoint

Set \(\rho=2^{110948864-N/2}\) and \(\delta=2^{-62}(1+\rho)\).
We have \(q/\sqrt X<\rho,\ n_i-A<\delta X\). A missed negative-term
pair satisfies
\[
 \sqrt{X/2}<y<\sqrt{3X/2},\qquad
 0<x-2y=\frac{n_i-2y^2}{x+2y}<\delta\sqrt X/2 .
\]
Also \(x^2-2y^2=1\bmod q\). The number of allowed residue pairs is
\(q\prod_{p\mid q}(1-(2/p)/p)\le q(1+2^{-492})\). Indeed the norm-one
group over each odd p has \(p-1\) elements in the split case and
\(p+1\) in the inert case. Each solution lifts p ways per extra power
since the two partial derivatives cannot both vanish. Passing to
\((y,x-2y)\) preserves this count.

At fixed V and i, each integer pair gives at most one Z. In the
unconditioned uniform draw divide the number of possibilities by
\(D\ge X/q\). The y interval has length below \(\sqrt X\). Hence
the chance of any missed pair at one position is at most
\[
 (1+2^{-492})(1+\rho)(\delta/2+\rho).
\]
For square contamination, a given prime \(p>Y\) contributes at most
\(1/p^2+1/D\) and contributes zero if it divides q. With
\(\epsilon=0.05/\log^2Y\), partial summation of the
[explicit theta bound](grid_reciprocal_wide.md#draw-and-size-bounds)
gives
\[
 \sum_{p>Y}\frac1{p^2}
 \le\frac{-\theta(Y)/Y^2+2\int_Y^\infty\theta(u)u^{-3}\,du}{\log Y}
 \le\frac{1+3\epsilon}{Y\log Y}.
\]
The accumulated \(1/D\) costs at most \(2^{(N+2)/2-221243946}\).

At fixed V, the acceptance probability per start is at least
\(1/C(V)-\eta\), where \(C(V)=\prod_{p\mid V,p\le Y}p/(p-1)\) and
\(\eta=2^{-820}+(N/50)(1/Y+1/D)\). The two error bounds are
uniform in V before conditioning. Since \(E C(V)<2\), the average
inflation from conditioning is below \(2/(1-C_+\eta)<2.001\).
The separate upper errors per raw address are therefore
\(2.169\cdot10^{-19}\) from the common cutoff and
\(5.127\cdot10^{-17}\) from square contamination. A union bound over
270 million raw addresses costs below \(1.4\cdot10^{-8}\).

## One 44-bit coefficient

Draw 270 million uniform independent addresses. Screen their labels
through Y, retaining **repeated occurrences**. Abort if fewer than
\(r=2^{22}-1\) occurrences survive. Let \(a_j\) be the j-th surviving
address and write j, from 1 through r, as a nonzero element \(b_j\)
of \(\mathbf F_{2^{22}}\) by its polynomial-basis bits. Use the
44-bit weight \(w_j=(b_j,b_j^3)\). The needed answer is
\[
 [t^L]F(t)\sum_{j=1}^r w_j t^{L-n_{a_j}} .
\]
Addition is XOR. Occurrences at the same address still have distinct
weights. For an answer \((s,c)\), reject if \(s=0\). If \(c=s^3\)
read a single address from s. Otherwise solve
\(u^2+su+(c+s^3)/s=0\) and require two distinct nonzero roots.
For exactly two marks the unknowns are their tags' first coordinates,
because \((a+b)^3+a^3+b^3=ab(a+b)\). Check the first decoded number
by the [order and discriminant proof](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime)
with one fresh uniform base. Additional marks may lead to an arbitrary
proposal. Only a verified proof succeeds.

Under the axis moment law, except with probability at most
\(D_P/0.06^2+D_S/0.001^2<0.003667\), we have
\(|U-1|\le0.06,\ |W-1|\le0.001\). Given the line, the first r accepted
occurrences of an infinite stream are independent uniform survivors.
Their prime count is binomial with rate
\(p=C_YU/(N\log(2)W)\), giving \(1.05585<rp<1.19309\) on this event.
The probability of exactly one or two prime occurrences is
\[
 h(p)=rp(1-p)^{r-1}+\binom r2p^2(1-p)^{r-2}.
\]
It increases throughout the interval, since
\((1-p)^2>\binom{r-1}2p^2\). At the lower endpoint from the
[primorial bounds](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
it exceeds 0.56124869. The finite-stream shortfall costs below
\(2^{-100}\) by the binomial lower tail with mean at least
\(270000000\cdot0.999/C_+\). Full gcd conditioning removes lines
with zero prime yield. Deduct the moment failure, shortfall, square
and endpoint errors, plus \(2^{-39}\) for setup, redraws, exceptional
q and a missed witness. The result is **0.5575819455**.

Alternatively retain the original 170 million proposals and first
2,585,690 **distinct** survivors or all available. Assign independent
uniform 24-bit strings to these slots. Conditional on at least one prime
and correct marks, their XOR over the marked slots vanishes with
probability \(2^{-24}\). Choose a set bit of a nonzero answer and
restrict to slots whose strings have that bit set. They contain an
odd number of marks. Bisect with at most 22 further parity reads,
keeping the odd half. The previous axis lower bound after deducting the
new errors, multiplying by \(1-2^{-24}\) and reserving a further
\(2^{-39}\) for verification is **0.5000000129**.

## Smaller screens

The other three rows change r to \(2^b-1\) with \(b=22,23,25\),
and use the same construction in \(\mathbf F_{2^b}\). The 50-bit
word uses the irreducible polynomial \(u^{25}+u^3+1\), encoding
the first coordinate in the low 25 bits and the cubic in the high
25 bits. For the
\(T=Y\) rows the axis moments apply as before. All gaps are below Y,
the finite-box estimates improve with the smaller cutoff, and the
replay checks that full gcd acceptance remains above \(1/81\).
The sliver width now uses \(T(1+\rho)/2^{106}\) in place of \(\delta\).

To exploit the tighter answer budget, put \(g(x)=h(x/r)\) for
\(0\le x\le r\), extending by zero above r. For the indicator sequence
of one or two successes, the first differences have magnitude at most
one. The second differences start at \(-1,-1,1,0,\ldots\).
Differentiating the binomial expectation gives the expectations of
these differences at \(r-1,r-2\) trials with factors 1 and
\((r-1)/r\) respectively, so \(|g'|,|g''|\le1\).
For \(c=rC_Y/(N\log2)\), \(c_+=rC_+/(N\log2)\), this gives
\[
 E g(cU/W)\ge g(c)-c_+2^{-26}-c_+^2D_P/2
 -2c_+\sqrt{(1+D_P+2^{-50})D_S}-4D_S
\]
up to the same negligible rounding. Apply the Taylor bound at c and
use \(E|U/W-U|\le2E[U|W-1|]\) on \(W\ge1/2\), then charge the
complement by \(4D_S\). When \(W=0\) use zero hit probability.
The derivative sign from h gives one interior maximum, so the lower
of the endpoint values bounds \(g(c)\) from below. For M raw draws
use \(m=0.98M/C_+\) and charge
\(2500D_S+\exp(-(m-r)^2/(2m))\) for falling short of r survivors.

### A single 60-bit screening modulus

For the first row let \(J=47\#=614889782588491410\) and \(Y=47\).
Keep V fixed and redraw the start until only the screened event
\(H=[\gcd(A,V,J)=1]\) holds. This has probability above \(1/9\)
per try. Reduce A and B modulo J once and keep each occurrence i
with \(\gcd((A\bmod J)+i(B\bmod J),J)=1\). A 128-bit intermediate
suffices for the index product. The expected number of accepted
occurrences depends on V. The relevant wheel ratio is
\(C_Y=J/\varphi(J)=7.20959260103\ldots\).

The two-position survivor factor at gap d now uses only primes
through 47 dividing d, so its average is still at most \(E C(V)+T/R\)
using \(R=\lfloor D/2^{106}\rfloor\). For primes, the complete
\(d/\varphi(d)\) contributes an additional tail. Put
\[
 J_2=\sum_{\substack{m>1\\(m,J)=1}}m^{-2}
 =\zeta(2)\prod_{p\le47}(1-p^{-2})-1=0.00388516308\ldots .
\]
The full gap Euler product divided by its restriction to 47 is
at most \(\exp(48J_2/47)\) by bounding
\(\sum_{p>47}1/(p(p-1))\). Since the restricted product is below two,
add \(2(1+\epsilon)(\exp(48J_2/47)-1)\) to \(D_P\), using the
pair inflation \(\epsilon\) from the shorter slope calculation.
For any exceptional gap retain the bound \(C_+(T)\) on
\(d/\varphi(d)\).

Counting every square divisor would overcharge the error at this
cutoff. For \(1<m\le2^{64}\) coprime to J, an extra mark requires
\(p=n_i/m^2\) prime. At fixed V and i before conditioning, p lies
in the reduced class \(m^{-2}\bmod q\) in an interval of length
\(qD/m^2\ge X/2^{128}\). Here the factors of q all exceed m.
Both endpoints are above \(X/2^{129}\). By the same simultaneous
q estimate with error \(2^{-256}\) and the explicit theta bound,
the probability of this event over Z is at most
\[
 \frac{1+2^{-20}}{m^2N\log2}.
\]
Indeed the relative multiplier is at most
\((1+6\cdot0.05/((N-129)\log2)^2+2\cdot2^{44+128-256})
 (1+2^{-492})N/(N-128)\).
For larger m, sum the square-divisibility bounds \(1/m^2+1/D\),
using zero for impossible multiples sharing a prime with q. Charge
square labels separately by counting all squares below \(3X\).
With \(a=1/(N\log2)\), the total per raw address before conditioning
is at most
\[
 (1+2^{-20})aJ_2+2^{-64}+2\cdot2^{(N+2)/2}/D .
\]
Include the cutoff sliver, then multiply by \(2/(1-2^{-800})\)
for conditioning on H as \(E C(V)<2\). Over 270 million proposals
the total cost is below 0.00911146. From 0.56043480558 for the
unperturbed binomial outcome, the prime and survivor losses are
below 0.00439566 and 0.000001351. Together with shortfall and
verification allowances this gives a lower bound of 0.54692634.

## Replay and implementation cost

The direct bit shifts and packed calculations agreed in 111,608
small boundary checks. The moving-cutoff series on odd nonsquares
through 131,071 gave all 12,250 primes and 4,311 extra marks, exactly
matching direct enumeration. Field decoding passed 548 planted
singleton and 548 doubleton checks at each of 44, 46 and 50 bits,
including the largest address.

On 256 reduced lines, \(q=67,\ X=2^{16},\ T=16,\ V\le D/2^7\)
and 60 raw addresses per line, the first four survivors through
seven or all available gave 1,021 occurrences with 256 repeats.
The common endpoint changed two bits at this wider relative slope.
Of 452 prime occurrences, 133 lines yielded verified primes after
decoding, with independent FLINT confirmation. All 175 lines with
up to two common-product marks decoded exactly.

On the same proposals the 47# arithmetic produced the same choices
as direct primorial gcds. The first four accepted occurrences per
line, or all available, gave 993 slots. All 101 lines within the
two-mark capacity decoded exactly. With base two fixed for this
control, 74 lines yielded verified primes.

The timings are medians across five orders on one low-priority
CPU thread. They compare a Python packed bitset and 44-bit field
tags against FLINT primality calls. Both start with selected numbers
and exclude the final order proof. This implementation expands the
degree range, requiring storage proportional to L bits and on the
order of \(\sqrt L\) bitset shifts. It offers no measured search
speedup. The 44-bit answer quantifies how much output a future
evaluator must supply for this particular strategy.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisparity.py
~~~
