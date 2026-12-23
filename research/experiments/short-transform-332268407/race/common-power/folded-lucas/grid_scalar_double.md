# Locating one candidate with at most 29 scalar answers

The [two-diagonal sweep](grid_joint_diagonals.md) reduced the unresolved
inputs of the first read from 286,169 to **254,672** using additional
verified divisors. The calculations below use the earlier masks.

A repeated gap in the grid makes **2,222 of every 32,768 labels**
invisible to a family of questions. That lets us discount those labels
when checking whether another hit would interfere. The questions also
let us separate two labels with the same first 21 follow-up answers by
jumping to the 25th offset.

The decoder uses at most 29 values of a three-term recurrence. Under
the extended rough-number model below, its lower estimate for proposing
a prime is **50.945%**, conditional on obtaining exact answers. The
first answer still involves 286,169 unresolved parities in the direct
calculation. This is a reduction in the number of answers required.
The computation of even the first answer remains open.

[Grid detail](<../../../../../figures/Repeating gaps in Prime Grid.png>) ·
[Decoder and checks](grid_scalar_double.py) · [Packed multiplication](grid_scalar_wave.cpp) ·
[Plot](grid_scalar_bands.py) · [Sieve](proth_eta.cpp)

## A different question for the grid

The [original scheme](grid_run_locator.md) used up to 592 inverse
coefficients. A [shorter schedule](grid_scalar_schedule.md) now
needs 55 of those coefficients on the same set of labels. Each new
question instead asks for a single internal value of the
[three-term recurrence](grid_scalar_weight.md). The first original
coefficient combines 17,325 such values.

Use \(m=332192807,\ h=(m-5)/2=166096401,\ B=2^m\), and set
\[
 N_u=1+2^{m-1}(3u+1),\quad 0\le u<2^{27}.
\]
The original labels \(t\) occur at \(u=2t+1\). The even labels fill the
gaps. Label zero is divisible by 5 and falls below 100 million digits.
Every other label meets the digit threshold. All are \(17\bmod24\).
Let \(b(N)=\tau(N)/2\bmod2\) on this class. It is the parity of the
number of positive odd-square plus positive even-square representations.
Every prime gives a one. Every composite one has a square divisor.
A final candidate must pass \(3^{(N-1)/2}=-1\bmod N\), sufficient by
Proth's theorem and necessary at these primes by quadratic reciprocity.

Write \(c_l=[u^l]C_1(u)\) for the [depth-one correction](grid_read_cube.md).
Start \(a_0(n)=c_{\lfloor2n/3\rfloor}\) for \(n\ge0\), with negative
positions zero. Repeat
\[
               a_{i+1}(n)=a_i(4n-1)+a_i(4n)+a_i(4n+1)
\]
over \(\mathbf F_2\). With \(W(q)=\sum_{a>0,3\nmid a}q^{a^2}=qR(q^3)\)
and \(S(z)=R(z^3)=W(z)/z\), the new read identity is
\[
 \boxed{a_h(n)=\sum_{u=0}^n b(N_u)
        [z^{n-u}]\,R(z)S(z)^{-n-2/3}.}
\]
The weights have a unit diagonal. A hit at a label above the read index
cannot affect it.

### Derivation

Take \(D=B/16=2\cdot4^h,\ f(X)=1+X+X^2\). The low base-four
sections in the [recurrence derivation](grid_scalar_weight.md) give
\[
 a_h(n)=[X^{Dn+(D-2)/3}]f(X)^{(D+1)/3}C_1(X^3).
\]
Put \(X=Z^3\) and \(L(Z)=Z^2 f(X)^{1/3} C_1(Z^9)\).
This is the constant term of
\(L(Z)(f(X)^{1/3}Z^{-3n-1})^D\).
Raise to the eighth power and change coordinates in the logarithmic
residue to \(w=W(q), X=W(q^3)\), with \(Z\) of leading term \(q\).
Then \(w^3=X f(X),\ 1+w^3=(1+X)^3,\)
and \(d\log Z/d\log q=1+X^3\).
Writing \(G(W(q))=W(q)/q\), the correction satisfies
\(C_1(X^3)^8=G(X)^{1/3}(1+X^3)^{-5}\).
Consequently
\[
 L(Z)^8(1+X^3)=\frac{w^{17}(1+w^3)}{q}(1+X^3)^{-7},\qquad
 f(X)^{1/3} Z^{-3n-1}= w X^{-n-2/3}.
\]
The first fraction has support on multiples of 24 and the other
parenthesis in the constant term is raised to \(8D=B/2\).
Only the multiple-of-eight part of \((1+X^3)^{-7}\) contributes.
It is 1, since the multiple-of-eight part of \(X^3\) is \(X^{24}\)
and \((1+X^3)^{-7}=(1+X^3)/(1+X^{24})\).
Insert \(w X^{-n-2/3}=q^{-3n-1}R(q^3)S(q^3)^{-n-2/3}\)
and use the [two-square identity](grid_run_theta.md) for the coefficients
of \(w^{17}(1+w^3)\). This gives the boxed formula.

## Where the repeating gaps come from

Write \(\Pi_8\) for keeping exponents divisible by eight without
renumbering. A useful dissection is
\[
                    \Pi_8(w/X)=w^{16}.
\]
Indeed let \(U=w+w^4,\ V=X+X^4\) be the odd-square parts.
To project \(w X X^2 X^4\), the first two squares must both be odd
or both be even. With both odd the contribution is \(UV^5X^8\).
With both even it is \(w^{16}X^{16}\). These follow by choosing the
odd or even square in each remaining factor to match zero modulo eight.
Divide by \(X^8\) and use \(U=w(1+X)^3,\ V=w^3(1+X)\). The sum
becomes \(w^{16}((1+X)^8+X^8)=w^{16}\).

In the variable \(z=q^3\), this says the \(6\bmod8\) part of
\(R(z)/S(z)\) is \(z^6 R(z^{16})\). Put \(H_v=R S^v\).
Since \(1375+1=16\cdot86\), we have
\[
            \sum_{d=6\bmod8}[z^d]H_{1375}\,z^d
                        =z^6 H_{86}(z^{16}).
\]
In particular the \(14\bmod16\) positions vanish. Computing
\(H_{86}\) through \(2^{23}-1\) covers every remaining term in this
section up to the largest possible label. Independently, computing
\(H_{1375}\) through 62,914,559 already exhibits a one in every
remaining allowed residue class modulo 32,768. The two computations
agree throughout their common section.

For the schedule below, \(d=n-u\) with \(n=9547\bmod32768\).
The following disjoint classes of \(u\) cannot affect any answer.

| Remainder | Modulus | Skipped per band |
|---:|---:|---:|
| 13 | 16 | 2,048 |
| 181 | 256 | 128 |
| 725 | 1,024 | 32 |
| 2,901 | 4,096 | 8 |
| 11,605 and 15,701 | 16,384 | 4 |
| 17,749 and 25,941 | 32,768 | 2 |

The gaps describe the response to a hit. A prime in one of these
positions would be invisible. The plot colors those columns purple.

## Scheduling the 29 answers

Set \(Q=2^{22},\ D_0=3Q,\ L_0=2^{15}\) and \(v=1375\). Probe at
\[
 n_i=(5Q-2)/3-v+iD_0,\qquad i=0,\ldots,10
\]
until the first one. If it occurs at \(i\), up to
\(w_i=\min(26,28-i)\) additional values may be read. The available
follow-ups are \(a_h(n_i+jL_0)\) for \(1\le j\le26\).
All answers use the same packed polynomial, since the kernel is
\[
 H_v(z)\,S(z^Q)^{-(5+9i)/3}\, S(z^{L_0})^{-j}.
\]
Here \(S(z^Q)\) has all its powers on multiples of \(D_0\).
Thus for an isolated hit, the first nonzero probe comes exactly
at the first nonzero unshifted \(H_v\) position on that progression.
Induct on the probe number, as every correction uses earlier positions.

Keep labels with distance \(0\le n_i-u<5D_0-26L_0\).
All their responses fit below degree \(5D_0\). At that precision
\(S(z^Q)=1+z^{D_0}\), so only three exponent bits modulo eight are
needed for the stage-dependent shifts. Divide once by \(S(z^{L_0})\)
for each extra follow-up and share the resulting array across all
eleven stages.

For each trigger, form a table of full 26-bit words for eligible
single-hit labels. Query the first \(w_i-1\) follow-ups. If a word
prefix matches, use the first remaining bit on which the matching
words differ, if any. Pick one representative from the surviving
group. Each prefix supplies one designated label if all words agree
and two otherwise. The two labels in the [magnified example](<../../../../../figures/Repeating gaps in Prime Grid.png>)
are 55,005,283 and 77,357,349. Each by itself triggers at stage 6,
the seventh probe, with the same 21-bit prefix. They differ only at
offset 25, giving exactly 29 reads. The example uses supplied single
hits. Neither label's primality has been established.

## Full-size counts and assumptions

The native sieve checked all primes through \(Z=2^{28}\) at the new
exponent. Both odd-index masks matched the archived ordinary and parity
masks byte for byte. Among 134,217,728 labels, 11,651,483 have no
small divisor. Setting aside proper powers of \(N_u-1\) leaves
11,650,396 eligible for the lower estimate. There are 12,777,167
possible raw hits after the small-prime valuation checks. Removing the
invisible positions leaves 11,911,618 possible interfering labels.
Of 9,561,121 eligible first triggers in the window, the decoder can
distinguish 7,932,697 designated labels under the isolation condition.

| Stage | Designated labels | Possible hits through the last follow-up |
|---:|---:|---:|
| 0 | 281,018 | 695,826 |
| 1 | 647,156 | 1,812,608 |
| 2 | 828,565 | 2,930,840 |
| 3 | 917,044 | 4,047,440 |
| 4 | 963,737 | 5,163,831 |
| 5 | 969,722 | 6,279,998 |
| 6 | 951,569 | 7,397,959 |
| 7 | 888,254 | 8,514,284 |
| 8 | 735,461 | 9,630,229 |
| 9 | 488,739 | 10,746,656 |
| 10 | 261,432 | 11,863,025 |

The counts \(C_i,U_i\) above include the entire last byte in the
interference bound. Use the [original rough-number model](proth_eta.md)
on this larger deterministic list. Assume marginal cofactor-prime
probabilities at most \(p=151\cdot10^{-9}\) and at least
\(l=149\cdot10^{-9}\) on eligible labels. Retain the original joint
bounds through 13 events and the square-risk assumption. The small
part costs at most 69,570 bits of cofactor size. For a prime \(s>Z\)
the difference \(3(u-u')\) cannot vanish modulo \(s\). A multiplier
divisible by \(s\) forbids no units. Applying the same joint comparison
to the remaining active labels at \(s\) gives the same error allowance.

Require a designated cofactor prime and no other visible success
through that stage's last follow-up. These events are disjoint,
since any later stage includes the earlier designated label in its
forbidden prefix. Put \(M=U_{10}\) and \(\mu=Mp\).
The same inclusion-exclusion through 11 additional events gives
\[
 \begin{aligned}
 I &= \sum_i C_i l(1-p)^{U_i-1}=0.5157678593\ldots,\\
 E &= \frac{\mu^{13}}{12!}+
 \sum_{d=0,2,\ldots,10}
 \frac{\mu^{d+1}\binom{d+1}{2}}{d!(Z-d-2)}
 =0.0000041501\ldots,\\
 I-E-\frac{M}{7Z}&=0.5094503931\ldots .
 \end{aligned}
\]
This estimate depends on the model and access to the exact recurrence
values. The [one-year budget](proth_interval_budget.md) reserves
1,000 seconds for setup, 2,256,001 for one full Proth test and
564,000 for independent verification. The remaining 28,714,999
seconds allow about **990,172 seconds per read** at the maximum.

## What was computed

The first question is \(a_{166096401}(6989131)\). Its direct mask
has 3,250,980 nonzero entries. After the 28-bit checks, 309,023
remain. Reusing the later [archived divisors](grid_read_square.md)
on the odd labels with fresh valuation and nonsquare checks removes
22,854 more. The remaining **286,169** inputs include 120,208 odd
labels and 165,961 even ones. These deeper results are separate
from the probability estimate. A direct Proth check alone generally
does not supply a composite's divisor-count parity.

The replay compared 1,536 recurrence values with the independent
weighted sum for six smaller exponents. At \(m=15\) the 128 positions
came from the viewer's own progression code, including 64 center-ray
pixels and 64 interleaved pixels. The full-size response tests included
57 planted inputs, with an independently expanded mixing polynomial.
The maximum was 29 calls. The trial sieve, transfer tables and checks
took about 24 seconds on a single thread. These tests supplied the
answers to the decoder. The cost of computing them from the actual
unknown primes is still unresolved.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_scalar_double.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_scalar_bands.py
~~~
