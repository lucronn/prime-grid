# Can a shared integer supply a divisor screen?

A schedule with **502 checkpoints** can afford roughly one modular square per added bit of factor depth under the [staged filter model](proth_eta_stages.md). With four final tests the modeled lower estimate is **51.2456%**. It requires a reusable calculation and a way to classify each residue in about 10–20 ms including any transfers. A comparable CPU GCD took **233.944 seconds**. The explicit integer construction below still takes exponentially many gates. [GCD timing](../../../../pminus1-b10000/p344700023.stat) · [Replay](proth_eta_gates.py)

## Required integer and gate count

Let \(A_B\ne0\) be divisible by every prime through \(x=2^B\). Work over integers starting from 0 and 1, with a binary addition, subtraction or multiplication per gate and arbitrary reuse of previous results. Divisibility guarantees that a candidate with a factor through the cutoff has a nontrivial common divisor with \(A_B\). The budget assumes that all desired labels can be classified and that primes are retained. In particular, a GCD equal to the entire candidate needs separate handling.

**At least \(B+3\) gates are necessary for every integer \(B\ge31\).** The proof counts distinct prime factors even if the circuit creates huge powers of an earlier value.

Write \(\theta_2(x)=\sum_{p\le x}\log_2 p\) over primes. First, \(\theta_2(x)>1.29x\). To see this let \(F(d)=\log_2(\lfloor x/d\rfloor!)\) and consider
\[
F(1)-F(2)-F(3)-F(5)+F(30).
\]
Each prime power \(p^j\le x\) contributes \(\log_2 p\) times a coefficient which is 0 or 1. For \(v=\lfloor x/p^j\rfloor\) the coefficient is
\(v-\lfloor v/2\rfloor-\lfloor v/3\rfloor-\lfloor v/5\rfloor+\lfloor v/30\rfloor\),
periodic modulo 30. The contribution above the first powers is at most \(B\sqrt{x}\), since each repeated prime is at most \(\sqrt{x}\) and contributes at most \(B\) bits. Integral bounds on the sum of logarithms put \(F(d)\) within \(B+2\) of \(y\log_2 y-y\log_2 e\), \(y=x/d\). Thus
\[
\theta_2(x)\ \ge\
\frac{x}{30}\log_2(2^{15}3^{10}5^6/30)-5(B+2)-B\sqrt{x}
>1.29x .
\]
The logarithm exceeds 39, and the two relative errors decrease from \(B=31\).

Let \(r\) count additions and subtractions, \(m\) multiplications and \(g=r+m\). The maximum of \(\log_2\max(1,|v|)\) over available values increases by at most 1 at an addition and at most doubles at a multiplication. In particular \(r\,2^m\ge\theta_2(x)\). Also every prime dividing a nonzero output first appeared at some nonzero addition or subtraction. Sum the log-height bounds just after the \(r\) additive gates to get an upper bound on distinct prime mass. With \(m_{ij}\) multiplications between additive gates \(i<j\), the sum is
\[
r+\sum_{i<j}2^{m_{ij}}
\ \le\ \frac{r(r+1)}2+\left\lfloor\frac{r^2}4\right\rfloor(2^m-1)
\ \le\ \frac{g(g+1)}2+2^{g-2}.
\]
For the first inequality the sum is convex in the allocation of the \(m\) multiplications among gaps. It is at most the largest value with all multiplications in one gap. At most \(\lfloor r^2/4\rfloor\) pairs cross that gap. The second inequality uses \(\lfloor r^2/4\rfloor\le 2^{r-2}\). For \(g\le B+2\) the bound is below \(1.29\cdot2^B\).

This is a lower bound for constructing the integer. For example, small additions and powers with simple modular representations can be cheaper than a full modular product. The timing assumptions below price a specific implementation.

## A concrete circuit

Take \(m=2^{\lceil B/2\rceil}\), \(X=2^m\),
\(P(t)=\prod_{j=0}^{m-1}(t-2^j)=\sum p_jt^j\).
For \(1\le i\le m\), the exponents \(im-j\) across these factors cover \(1,\ldots,m^2\). Each odd prime \(q\le2^B\) divides a factor of \(P(X^i)\) by using the exponent \(q-1\).

The circuit builds \(P\) with a balanced product tree. One convolution gives all the required scaled evaluations. Write \(T_d=d(d+1)/2\), \(C=T_m\). The convolution inputs are \(p_jX^{T_{j-1}}\) for \(0\le j\le m\) and \(X^{C-T_d}\) for \(1-m\le d\le m\). With the second array starting at offset \(1-m\), the entry for \(i\) is
\[
\sum_{j=0}^{m}p_jX^{T_{j-1}+C-T_{i-j}}
=X^{C-T_i}P(X^i).
\]
All powers use nonnegative exponents and successive products. Multiply the \(m\) entries together and double for the factor 2. The code uses only 0, 1 and the stated gates, including Karatsuba convolution. Its cost is \(O(m^{\log_2 3})\). Even generating the initial power list takes \(m\) steps. At the first scheduled depth of 48 bits, that list alone needs \(2^{24}\) entries versus 51 gates in the tighter target.

## Gate pricing and reuse

Use the [planning rate](shift_budget.json) of \(2{,}256{,}001/332{,}268{,}407=0.00678969\ldots\) seconds per update. The [T4 benchmark](../../broad-screen/cuda/summary.json) measured Mersenne arithmetic. Pricing a general Proth circuit gate at this rate is an extrapolation. The [13-stage schedule](proth_eta_stages.md) charges a mean 43,198,629 seconds at one update per depth bit from scratch. Even granting free work through 31 bits and charging just the increments at those same checkpoints gives 28,799,086 seconds before proof costs.

For the new schedule start at \(a=31\), set
\[
b=\min(2^{26},\ a+\lceil\max(3\sqrt a,a/50)\rceil),
\]
and repeat with \(a=b\). Test only the preceding survivors. The final depth is **67,108,864 bits**, so the required divisors extend through \(2^{67{,}108{,}864}\). Assume that one circuit exposes the requisite integers at the checkpoint gates. Both price examples charge \(b-a+1\) new gates after the first checkpoint. The extra gate allows one additional operation at each checkpoint. The \(B+3\) lower bound alone does not establish that such prefixes exist.

Reserve 1,000 seconds for setup, four 2,256,001-second Proth tests and 564,000 seconds for independent verification. This leaves **21,946,996 seconds** for the screen.

| First checkpoint | Other cost per call | Modeled mean seconds | 98% upper budget, seconds | Spare seconds |
|---|---:|---:|---:|---:|
| \(b+3\) gates | 20 ms | 18,637,681 | 21,894,653 | 52,343 |
| \(b+8\) gates | 10 ms | 18,585,154 | 21,842,038 | 104,958 |

The price includes **23,118,099 expected calls** under the nominal survival model. At a constant 233.944 seconds per full CPU GCD, the first 5,262,516 alone would take about 39 CPU-years. This uses a single measurement at a comparable width. [Benchmark extraction](../../cofactor/yield_model.py) · [Saved timings](../../cofactor/yields.json)

The same circuit description can serve all labels. Its modular states generally differ. The screened candidates \(n_t=1+2^{332192807}(2+3t)\) are pairwise coprime because a common prime would divide \(3\cdot2^{332192807}(t-u)\), with \(|t-u|<2^{26}\), and the sieve removed all such primes. Computing modulo their joint product would therefore give all residues by CRT. The raw first product alone occupies at least **218,521,245,240,302 bytes**. The schedule charges per-label arithmetic. A batch implementation would have to price its wider gates, product trees, GCDs and extraction together.

## Controlling total time

Let \(c_i\) be the entire cost for one label entering stage \(i\), \(C_i=\sum_{j\le i}c_j\), \(C_0=0\), \(W=C_{502}\). Use entry probabilities \(s_1=1\), \(s_i=31/b_{i-1}\) thereafter. Assume the joint probability of any specified set of **distinct** labels reaching specified stages, possibly at different depths, is at most the product of their \(s_i\). This strengthens the separate bounds at fixed depths. In the shared-residue model a further prime can rule out at most one of the active distinct labels. Applying the numerical rough-number rates as upper bounds is an assumption.

For a label with realized cost \(L\), expand \(e^{L/W}\) as 1 plus successive differences of exponentials times the indicators of reaching the respective stages. All coefficients are positive. Multiplying over labels and applying the joint bound gives the following upper bound on the exponential moment of total work divided by \(W\)
\[
M^N,\qquad M=1+\sum_i s_i(e^{C_i/W}-e^{C_{i-1}/W}).
\]
Markov's inequality limits the chance of exceeding \(W(N\log M+\log 50)\) to 0.02. The table rounds this threshold up. Stop if the next call would exceed the cap.

Use the [prior joint prime bound](proth_eta_stages.md) of 0.58034200 and randomly shuffle survivors before testing. For \(d>4\) survivors, the chance of missing one designated prime in four tests is \(1-4/d\le(d)_3/300\), where \((d)_3=d(d-1)(d-2)\). The maximum ratio occurs at \(d=5\). Charging both the missed prime and any overrun gives a modeled lower estimate
\[
0.58034200-\frac{(N)_3}{300}\left(\frac{31}{2^{26}}\right)^3-0.02
>0.5124564.
\]
This estimate assumes perfect screening, the stated joint bounds and the indicated prices. A discovery still needs successful Proth testing and verification.

## Offline replay

~~~sh
rtk proxy nice -n 19 python3 -B proth_eta_gates.py
~~~

The replay compares the convolution with direct integer products for \(m=2,4,8,16\) and checks divisibility by every prime through \(m^2\). It checks all 16,382 gate-type sequences of lengths 1 through 13 against the growth inequalities. It computes each cost moment both by stage entry and by stopping depth at 55-digit precision. The probability calculation uses exact rational arithmetic.
