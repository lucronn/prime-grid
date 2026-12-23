# A uniform one-bit false-hit bound and progression limits

[Protocol](quadratic_row_fold.md) ·
[Finite certificate and controls](quadratic_fold_sieve.py)

Use the [one-layer family](quadratic_single.md).
Let \(X=2^{166096422},\ B=2^{25},\
H=2^{55365475}L,\ Z=H\beta\) where \(L\) is
the split wheel for two through \(B\). Fix **any**
first coordinate \(A\) in its prescribed interval
that passes the full odd wheel. Take \(\beta\)
uniformly from its full interval of \(V\) integers
conditioned on \((A,\beta)=1\). Then
\[
 E[\#\{t:N_t\text{ composite, positive representation count odd}\}]
 <3.16453\cdot10^{-8}
\]
for the entire \(R=13332059\) slot block. This
bounds the probability of any false label, including
under adaptive choice within the block. The bound
averages over the full second-coordinate interval.
The distinct progression estimates below concern
other conditioning for **prime** probability.

## Stronger progression sieve

As in the [earlier fiber proof](quadratic_fiber.md),
let the possible \(\beta\)'s before gcd rejection
be an arithmetic progression of step \(b\), length
\(P\ge2^u\), inside the original interval. Exclude
empty accepted progressions. The slope can depend
on the first coordinate and the observed progression.
Use the Selberg square of support \(Y=2^{u/2-1000}\)
on split primes \(p>B,\ p\nmid Ab\). Each has two
forbidden roots. This gives a main upper density
\(1/G\) on the independent residues.

### Cancel the gcd denominator

For primes dividing \(A\) but not \(b\), the gcd
condition excludes one residue each. Other primes
of \(A\) already pass on a nonempty progression.
Approximate the indicator by the Bonferroni sums
of orders 63 and 64. Write \(\rho\) for the
corresponding independent survival product.
The sum of excluded fractions is below
\(\lfloor166096422/25\rfloor/B<1/5\), so
\(\rho>4/5\). The main-term gap is at most
\(5^{-64}/64!<2^{-400}\). Multiply the nonnegative
upper polynomial by the Selberg square for the
numerator. Its moduli are coprime to the square's
support, so their main terms factor. On each term
the new gcd restrictions introduce one allowed
residue per prime and hence no extra multiplicity
in the endpoint count. There are fewer than
\((1+6643856)^{64}<2^{1472}\) gcd terms. As in
the earlier proof the total normalized endpoint
error is at most
\[
 2^{1472}Y^2(1+\log Y)^2/P \le 2^{-478}.
\]
This also bounds the denominator error. Dividing
the upper numerator by the lower denominator costs
at most an additive \(2^{-390}\) beyond \(1/G\).

### Omit only split factors from the normalization

For \(\chi=(2/\cdot)\), the earlier nonnegative
convolution \(\mathbf1_{\rm odd}*\chi\) gives
\[
 G\ge\frac{0.3115\log Y-1}{
    1.234\,P_1 P_7 \exp(2 C B/(B-1))},\qquad
 C=\sum_{\substack{p\mid Ab,\ p>B\\\chi(p)=1}}\frac1p .
\]
Here \(P_j=\prod_{p\le B,\ p=j\bmod8}(p+1)/(p-1)\),
with [certified log bounds](quadratic_support.md).
Indeed the inert powers are already paid by the
odd zeta factor. For included split primes collapse
all positive powers onto the radical. For an omitted
split prime the complete series costs
\((1-1/p)^{-2}\). The [original convolution proof](quadratic_fiber.md)
gives the numerator and the local comparison with
\(2/(p-2)\).

From \(\log_2 L>24100000\) and the width of the
sampling box, \(\log_2 b\le86630893-u\).
At most \(\lfloor(166096422+86630893-u)/25\rfloor\)
distinct large primes can divide \(Ab\). On the
seven intervals with successive endpoints
\(\lfloor2^{28}/j\rfloor,\ j=1,\ldots,8\),
use the split count and first moment from the
[quotient sieve](quadratic_spectrum_bounds.py).
For an interval \((a,c]\) with count \(k\), sum
\(T\), convexity bounds the sum of \(f(p)\) by
\[
       \frac{ck-T}{c-a}f(a)+\frac{T-ak}{c-a}f(c).
\]
For \(f(x)=1/x\) this charges 6,283,258 split
primes above \(B\) through \(2^{28}\) with total
below 0.058664890. Charge remaining possible
divisors \(2^{-28}\) each. This majorizes even
a selection replacing some smaller primes by
larger ones.

### Consequences for predictors

For a uniform selection inside any such nonempty
leaf the bounds are as follows. The multiples
compare to the heuristic \(1.34042580\cdot10^{-7}\).
The absolute caps use no prime-location model.
The test floors use the union bound before rounding
the reported caps, with no independence assumption.

| Minimum \(\log_2 P\) | Per-label upper | Multiple below | Tests for 50%, at least | T4-years, lower |
|---:|---:|---:|---:|---:|
| 86,500,000 | \(1.161785\cdot10^{-6}\) | 8.668 | 430,373 | 33,351 |
| 85,000,000 | \(1.182816\cdot10^{-6}\) | 8.825 | 422,721 | 32,758 |
| 76,000,000 | \(1.326443\cdot10^{-6}\) | 9.896 | 376,949 | 29,211 |
| 8,000,000 | \(1.286207\cdot10^{-5}\) | 95.96 | 38,874 | 3,012 |
| 800,000 | \(1.291891\cdot10^{-4}\) | 963.8 | 3,871 | 300 |
| 82,000 | \(1.289071\cdot10^{-3}\) | 9,617 | 388 | 30.35 |
| 10,000 | \(1.290444\cdot10^{-2}\) | 96,272 | 39 | 3.30 |

The same information model allows adaptive residue
queries and interval comparisons leaving such a
progression, as well as the all-fail path of binary
test results. Even in the last row nine attempts
have probability below 11.615%. The years use the
[1 ms doubling model](quadratic_single.md), one
extra proof replay, 75 reserve days and 1 ms per
slot. Arbitrary nonlinear observations on the
remaining coordinates may have different fibers.

## Small square part of an odd composite hit

Every such hit has \(N_t=A^2-2(Ht\beta)^2=w^2p\)
for \(w>1\) and \(p\) prime. Every prime factor
of \(w\) exceeds \(B\), splits for two and avoids
\(AHt\). For \(w\le2^{100}\) there are exactly
\(2^{\omega(w)}\) roots in \(\beta\bmod w^2\).
Each has length at least \(\lfloor V/w^2\rfloor\),
which exceeds \(2^{86500000}\) by the
[wheel estimate](quadratic_spectrum.md) giving
\(V>2^{86502891}\).
The cofactor \(p>Y\) avoids all sieve primes, and
those dividing \(w\) already divide the step.
Thus the **numerator** of the first progression
bound applies on every such class. The gcd product
is the same on every class as on the full interval
because \((A,w)=1\). Divide once by the original
gcd survival lower bound. The relative endpoint
charge for each length is at most \(1+2^{-100}\).
Use the unrounded cap \(c_*\) from the first row.

To sum over \(w\), define
\(z=\sum_{q>B,\ \chi(q)=1}2/(q^2-1)\) over primes.
The nonempty product mass is at most
\(\exp(z)-1\le z/(1-z)\). The prime-researcher
tail bound uses the first 15 odd primes with product
\(D_0\). On \((C,T]\) the two progressions
\(1,7\bmod8\) restricted by coprimality to
\(D_0\) have count at most
\[
 (T-C)\varphi(D_0)/(4D_0)+2^{16}
\]
by inclusion–exclusion. Partial summation against
\(2/(T^2-1)\) gives an upper bound
\[
 \varphi(D_0)/(2D_0(C-1))+2^{17}/(C^2-1).
\]
At \(C=B\) this gives \(4.172126\cdot10^{-9}\).
Instead use it from \(C=2^{28}\) and apply the
same seven finite secants to \(2/(T^2-1)\)
below \(C\). This gives \(z<2.043083\cdot10^{-9}\).
The full small-square loss is at most
\(R c_*(1+2^{-100}) z/(1-z)\).

## Large square parts uniformly in the first coordinate

The following inverse-square argument was proposed
and independently audited by the prime-researcher
agent. We allow every positive cofactor \(r'\).
Set \(D=H^2,\ W_0=\lceil V/2^{300}\rceil\).

For \(2^{100}<w<W_0\) count the same roots directly.
The main fraction is at most
\(\sum_{w>2^{100}}w^{-1.96}\le(25/24)2^{-96}\)
using \(2^{\omega(w)}\le w^{1/25}\).
The endpoint fraction is at most
\(W_0(1+\log W_0)/V<2^{-271}\) by the divisor sum.

For \(W_0\le w<D\) take dyadic boxes
\(W\le w<\min(2W,D)\), \(1\le r'\le T=X^2/W^2\).
The forced congruence is
\[
                  r'=A^2 w^{-2}\pmod D .
\]
Every pair fixes at most one positive \(\beta\)
for a given \(t\). To lower the zero frequency cost,
choose 1,024 primes \(q\ge11\), \(q=3,5\bmod8\)
through 25,000, and write \(Q\) for their product.
They avoid \(H\). At each require that
\((A^2-w^2r')/(2H^2)\) be a square including zero,
as it equals \((t\beta)^2\). For \(w\ne0\bmod q\)
the expression ranges bijectively over residues
as \(r'\) varies. For \(w=0\) allow all residues.
The fraction is at most
\((q^2-1)/(2q^2)+1/q<3/5\).
There are at most \((3/5)^{1024}Q^2\) allowed pairs
of classes, and \(Q<2^{25600}\).

On each pair the two coordinates range over
step-\(Q\) progressions of lengths at most
\(U_1=W/Q+1,\ U_2=T/Q+1\). For frequencies \(u,v\)
modulo \(D\) the complete graph sum is
\[
 S(u,v)=\sum_{x\bmod D,\ (x,H)=1}
     \exp(2\pi i(ux+v A^2x^{-2})/D).
\]
Substitute \(x=a+Hj\). The inner sum vanishes
unless \(ua^3=2A^2v\bmod H\), in which case its
magnitude is \(H\). Each odd prime of \(L\)
gives at most three roots unless both frequencies
vanish there. At two cubing permutes the odd units,
and division by the common power costs at most
\(2\gcd(u,v,2^{55365475})\) possible lifts. Thus
\[
        |S(u,v)|\le 2H\,3^{\omega(L)}\gcd(u,v,H).
\]
For a progression of length \(U\) let \(c_u\)
be its Fourier coefficients normalized by \(D\),
counting multiplicities on wraparound. Then
\(c_0=U/D\) and
\(\sum_{u\ne0,\ d\mid u}|c_u|\le J/d\)
for \(d\mid H,\ J=1+\log D\), by the geometric
sum and the fact that multiplication by \(Q\)
permutes the nonzero multiples of \(d\).
Using \(\gcd(u,v,H)\le\sum_{d\mid u,v,H}d\)
gives the combined nonzero frequency error per
class pair at most
\[
 2H\,3^{\omega(L)}\tau(H)
       \big(J^2+(U_1+U_2)J/D\big).
\]
This includes the two axes, which need the lengths.

Here \(J<2^{27},\ U_1/D\le1,\ U_2/D\le2^{712}+1\)
because \(X/H<2^{56}V\). The bracket is below
\(2^{741}\), and
\(\tau(H)=55365476\cdot2^{1031727}\).
Using \(H<2^{80365475}\), the full \(Q^2\) cost
and fewer than \(2^{28}\) boxes, the error is
below \(2^{83512652}<V2^{-2200000}\).
The zero frequency for one box is at most
\[
 (3/5)^{1024}(W+Q)(T+Q)/D < 2^{-340}V.
\]
Indeed \(WT/D\le2^{412}V\), \(W<D\),
\(T/D\le2^{712}\) and \(V>2^{85730891}\).
Summing the boxes keeps this below \(2^{-312}V\).

Finally \(w\ge D\) implies \(r'<(X/D)^2\).
Each cofactor has at most \(4\cdot2^{\omega(L)}\)
square roots for \(w\bmod D\) and at most \(1+X/D\)
lifts per root. Even the older
\(\log_2 L>18900000\) gives \(X/D<2^{17565472}\).
This range contributes fewer than \(2^{54000000}\)
pairs. Combining the three ranges, conditioning
by the gcd survival above \(4/5\), and summing over
the block gives loss below \(2^{-70}\). The full
one-bit loss including small \(w\) is therefore
below \(3.16453\cdot10^{-8}\).

## Measurements and decision

Run [quadratic_fold_sieve.py](quadratic_fold_sieve.py)
with the [one-core command](quadratic_prefix.md).
The controls covered 2,816 complete sums, 120
progression rectangles, 1,494 local root checks
and 35 gcd/CRT comparisons. Small complex sums were
checked numerically within \(10^{-8}\). The target
bounds use integer and rational inequalities.
The independent prime-researcher calculation used
the expanded secant numerator and agreed on the
Euler mass, omitted-factor bound, cofactor cap
and combined loss. The final low-priority M4 run
used 0.61 CPU seconds, 0.63 wall seconds and
60,309,504 bytes peak. Pilot and independent checks
were extra.

The old parity allowance was \(1/5000\). Under the
[original two prime-count moments](quadratic_support.md),
one bit per label now suffices for a conditional
bound above **58.7499968%** if all the coefficients
are obtainable. For [one complete stream](quadratic_reverse.md)
with 160 million record cap, charging Markov overflow
and sampling gives above **50.4171266%**. Both use
1,666,508 bytes for the parity array. They require
all work through selection in 233.276105 days under
the 1 ms doubling assumption. Generation within
that price is unresolved. The direct model still
projects **400,722 T4 GPU-years for 50%**.

