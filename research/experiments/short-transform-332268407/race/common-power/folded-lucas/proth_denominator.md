# Bernoulli denominators from one modular powering chain

For the [divisor family](proth_divisor_count.md) a single gcd returns
the exact ratio of Bernoulli denominators. It requires one modular
powering chain on a common multiple of the candidate inputs. Even
their least common multiple after [screening through 509](proth_divisor_odds.md)
needs **1,727,536,360,550,236 bytes** or more in dense binary form.
Splitting into batches gives the same lower bound for the sum of
the widths.

A second result concerns fixed recurrences. The denominator sign
defined below has a transcendental generating series over
\(\mathbf F_2\). At least one of the three low bits of
\(\lfloor4\mathcal B_n\rfloor\) does too. This rules out a uniform
finite-state digit calculation for these outputs. A method tailored
to the particular 27 factors or using a growing state space remains
open. [Replay](proth_denominator.py)

## A fixed divisor and a shorter gcd

For even \(N\ge2\), let \(D_N\) be the positive denominator of the
Bernoulli number \(\mathcal B_N\) in lowest terms. Then
\[
 D_N=\gcd_{t\in\mathbf Z}(t^{N+1}-t)
    =\gcd_{2\le j\le N+1} j!\left\{\begin{matrix}N+1\\j\end{matrix}\right\}.
\]
Indeed a prime \(p\) divides every value exactly when \(p-1\mid N\),
by cyclicity of the multiplicative group. Evaluation at \(t=p\)
excludes its square. These are precisely the factors given by
von Staudt–Clausen. In the Newton expansion the constant and linear
coefficients vanish and the remaining coefficients are the displayed
Stirling numbers of the second kind times factorials. These coefficients
are integer differences of values, and integer evaluations use integer
binomial coefficients. This proves both gcd identities. The direct
Stirling recurrence has a row index exceeding \(2^{332192807}\)
for the first requested pair of Bernoulli numbers.

Now let \(m\ge4\) be even, \(B=2^m\), \(w<B\) a product of distinct
primes \(1\bmod6\), and \(N=Bw\). Write \(n_h=1+Bh\) for \(h\mid w\).
Let \(L\) be any common multiple of the inputs formed by taking the
lcm, their product, or a divisor of their product divisible by each
input. Then
\[
 \frac{D_N}{D_{N/2}}=
     \prod_{\substack{h\mid w\\ n_h\ {\rm prime}}}n_h
     =\gcd(L,3^{N/2}+1).                                       \tag{1}
\]
The first equality retains exactly the primes with predecessor
dividing \(N\) and 2-adic valuation \(m\) of the predecessor.
A prime divisor \(q\) of the gcd gives \(2^m\mid\mathrm{ord}_q(3)\),
so \(q\ge B+1>\sqrt{n_h}\). Since it divides some \(n_h\), its
cofactor there is also \(1\bmod B\) and must be one. Conversely,
every prime input is \(17\bmod24\). Euler's criterion at base 3
gives minus one at exponent \(Bh/2\), and \(w/h\) is odd. A prime
input cannot divide a second input because it exceeds
\(|h-h'|\) and is coprime to \(B\). Thus it appears just once.
Inputs already proved composite can be dropped from \(L\).

For the whole list an implementation starts at \(P_0(X)=1+X\).
For each prime \(r\) in \(w\) form
\(P_{i+1}(X)=P_i(X)P_i(rX)\). Evaluate the final polynomial at \(B\)
for the product modulus \(L\). Start with \(y=3^w\bmod L\) and
iterate \(y\leftarrow y^2\bmod L\) exactly \(m-1\) times. Finish
with \(\gcd(L,y+1)\). This is the pooled Proth power applied
directly to the denominator ratio.

## Bounding all overlaps at once

Take \(W\) to be the product of the first 27 primes \(1\bmod6\).
For **any** subset of divisors, write \(P=\prod n_h\) and
\(L_*=\operatorname{lcm} n_h\) on that subset. Then
\[
       P/L_*\ \bigm|\
       \prod_{\substack{a,b\mid W\\\gcd(a,b)=1,\ a>b}}(a-b).    \tag{2}
\]
To prove this, fix a prime power \(q^e\) and let \(t_e\) be the
number of inputs divisible by it. For \(t_e\ge2\) choose the
smallest corresponding multiplier \(h_0\). The other multipliers
give \(t_e-1\) distinct reduced ratios \(h/h_0=a/b>1\). Since \(q\)
is coprime to \(B h_0\), the congruence \(q^e\mid B(h-h_0)\)
gives \(q^e\mid a-b\). Counting factors divisible by \(q^e\) on
the right for each \(e\) yields valuation at least
\(\sum_e\max(0,t_e-1)=v_q(P/L_*)\). This accounts for repeated
powers and for arbitrarily many inputs sharing a factor.

There are \(3^{27}\) ordered pairs of coprime divisors. Assign
each factor independently and uniformly to \(a\), \(b\) or neither.
Write \(X=\log_2 a,\ Y=\log_2 b\). Since \(\log_2 W<178\) and
each factor is below \(2^9\),
\[
 \mathbb E(X+Y)<\tfrac23\cdot178,\qquad
 \mathbb E(X-Y)^2=\tfrac23\sum_{r\mid W,\ r\ {\rm prime}}
             (\log_2 r)^2<\tfrac23\cdot9\cdot178.
\]
Bound \(\log_2|a-b|\) by \(\max(X,Y)\) for distinct pairs and
take half the sum over ordered pairs. The equal pair \((1,1)\)
adds zero to the upper bound. By Cauchy–Schwarz the loss obeys
\[
 \log_2(P/L_*)<
 \frac{3^{27}}4\left(\tfrac23\cdot178+
                 \sqrt{\tfrac23\cdot9\cdot178}\right)
 <38\cdot3^{27}=289772704429506.
\]

Thus for \(s\) inputs, \(\log_2 L_*>ms-38\cdot3^{27}\). The product
of separate batch moduli is a multiple of the overall lcm. The
following bandwidth figures assume a dense read and write of each
residue for each of \(m-1\) squarings, \(m=332192808\), and the
earlier 27,022,998-second allowance. Units are decimal.

| Inputs | Minimum combined bytes | Required transfer rate, rounded down |
|---:|---:|---:|
| 134,217,728 | 5,537,048,905,408,840 | 136.13 PB/s |
| 42,475,524 | 1,727,536,360,550,236 | 42.47 PB/s |

The width result applies to common multiples of these inputs.
The transfer rate is conditional on dense streaming. Neither figure
bounds methods that directly produce the small gcd or its digits
without storing residues across those moduli.

## A uniform binary recurrence would need unbounded rank

For this section allow any \(w\equiv1\bmod6\), and vary the even
exponent \(m\). The formula for the denominator ratio as a product
of primes still holds by von Staudt–Clausen. Define
\[
 c_m(w)=\sum_{h\mid w}[1+2^m h\text{ prime}]\pmod2.
\]
For arbitrarily large even \(s\), the \(s\) rows
\(m_i=s+2i,\ 0\le i<s\), have rank \(s\) over \(\mathbf F_2\)
on a set of multipliers of bit length \(O(s)\).

Let \(l=\lceil\log_2 s\rceil\), \(F_a=2^{2^a}+1\), and
\[
             R=\prod_{a=1}^l F_a=(2^{2^{l+1}}-1)/3.
\]
Here \(R<2^{4s}\) and \((R,42)=1\). For each \(i\) choose a prime
\(p_i\) in the residue class
\[
 p_i\equiv1+2^{m_i}\pmod{3\cdot2^{m_i+1}},\qquad
 p_i\equiv1\pmod7,\qquad p_i\equiv2\pmod R.
\]
This is a unit class by CRT. Linnik's theorem on the least prime
in a progression gives a prime of bit length \(O(s)\) because the
modulus has \(O(s)\) bits. Put \(w_i=(p_i-1)/2^{m_i}\). This is
one modulo six and a multiple of seven. For \(j\ne i\), take
\(a=v_2(|m_j-m_i|)\) so \(1\le a\le l\). Then
\[
       1+2^{m_j}w_i
       \equiv 1+2^{m_j-m_i}(p_i-1)
       \equiv0\pmod{F_a}.
\]
Negative powers are interpreted by inversion. Equality with \(F_a\)
is impossible since \(w_i\) is odd and greater than one. Thus the
matrix of prime indicators contains an identity matrix on these
columns.

Enlarge the columns to all divisors of all \(w_i\) that are one
modulo six. Divisors five modulo six give composites divisible by
three. Summing over divisors on the enlarged set is multiplication
by a triangular matrix with diagonal ones. It preserves the rank,
proving the assertion about \(c_m(w)\).

Any fixed finite-state rule on the bits of \(2^m w\) has bounded
row rank, because the binary word for \(w\) is followed by \(m\)
zeros. The matrix factors through the states at that boundary.
The same argument works if the words are read in reverse or if a
fixed finite-dimensional linear representation over \(\mathbf F_2\)
replaces the states. In particular, for \(s\) rows as above the
linear dimension must be at least \(s\).

## Consequences for the actual bits

For even \(n\ge2\), \(D_n\) contains 3 exactly once. Put \(d_n=1\)
if \(D_n/3\equiv-1\bmod3\) and zero otherwise, setting \(d_n=0\)
at other indices. For the multipliers in the rank argument every
prime contributing to the ratio is two modulo three. Therefore
\[
              c_m(w)=d_{2^m w}+d_{2^{m-1}w}\pmod2 .
\]
If \(d_n\) were 2-automatic, a finite-state rule on the word for
\(2^{m-1}w\) could compute both values by also trying one appended
zero. This contradicts the rank result.

Now take \(b_n=\lfloor4\mathcal B_n\rfloor\bmod8\).
For the columns in the construction the omitted reciprocal tail is
at most \(2^{-m}\sum_{h\mid w}1/h\le2^{-s}(1+\ln w)\), which tends
to zero uniformly since \(\log w=O(s)\). Thus for large \(s\) the
[two-window formula](proth_divisor_count.md) gives
\[
 c_m(w)=
 \left\lfloor\frac{b_{2^mw}-b_{2^{m-1}w}+2}4\right\rfloor\bmod2 .
\]
The same finite-state contradiction applies if all three bits of
\(b_n\) are 2-automatic. By Christol's theorem, the generating
series of \(d_n\) and of at least one of those three bits are
transcendental over \(\mathbf F_2(x)\).

For fixed rational diagonals there is also a direct argument.
Over \(\mathbf F_2\) with \(Q(0)=1\), rewrite
\(P(X)/Q(X)=P(X)Q(X)/Q(X^2)\) in any fixed number of variables.
Selecting all exponents even or all odd and halving after removing
their common parity preserves the denominator and bounds numerator
degree by the maximum of the initial two degrees. This gives
finitely many possible states for the diagonal. The same holds
modulo eight using denominator \(Q^4\), since
\(Q(X)^8\equiv Q(X^2)^4\bmod8\).

## Checks and scope

The replay compared 64 exact Bernoulli denominators with both
fixed-divisor formulas, and 37 pooled gcds with independent FLINT
prime tests. Six of those also used exact Bernoulli ratios and the
ordinary window parity. It verified (2) on 90 small sets.

For the first nine of the actual 27 factors, all 512 divisors and
the even exponents from 48 through 302 gave 65,536 deterministic
Proth tests. The 1,866 prime entries gave binary rank 128 both
before and after summing over divisors. The infinite rank proof
allows multipliers outside this fixed factor set. It establishes
a uniform limitation and gives no hardness claim for a single index.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_denominator.py
