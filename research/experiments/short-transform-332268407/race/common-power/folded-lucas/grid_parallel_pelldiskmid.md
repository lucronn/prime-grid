# One parity calculation for neighboring Proth numbers

Two independent sieves agreed on **14,346,140 eligible numbers** with
100,000,000 to 100,000,009 decimal digits. A 16 MiB input to the
decoder would supply one binary mark per pair and identify the mark of
each eligible number. Computing that input at the target exponent
remains open. The decoder took 3.64 and 7.22 seconds in two full-width tests with
numbers below \(2^{32}\). The screen and decoding test establish no
end-to-end speedup over the [direct search](grid_census.md).

[Trial screen and model](grid_parallel_pelldiskmid.py) ·
[Independent sieve](grid_parallel_pelldiskmidcheck.py) ·
[Series and proof checks](grid_parallel_pelldiskmidseries.py) ·
[Packed decoder](grid_parallel_pelldiskseries.cpp)

## Pairing and screening

Take \(q=332192808,\ H=2^{27}\). For \(1\le\ell<H\) use
\[
 N_\pm(\ell)=1+(4\ell\pm1)2^q.
\]
In order of increasing multiplier these are \(1+(2j+3)2^q\) for
\(0\le j<2(H-1)\), with minus at even j. A square root of any such
number would be \(\pm1\bmod 2^{q-1}\), since one of two neighboring
even integers has exactly one factor of two. The size bound
\(1<\sqrt{N_\pm}<2^{(q+29)/2}<2^{q-1}-1\) precludes a square.

Let \(p(n)\) be the parity of the number of positive solutions to
\(x^2+8y^2=n\), and take zero for nonpositive n. On odd nonsquares
congruent to one modulo eight, [the representation count](grid_parallel_pelldisklog.md#compressing-the-marks)
is odd precisely at \(n=P u^2\) with P prime and \(\nu_P(u)\) even.
Here \(P\equiv1\bmod 8\). Every prime in the family has a mark.
A composite can also have one.

We require a divisor \(p\le65536\) of the partner with p prime,
\(p\not\equiv1\bmod8\) and \(p^2\nmid N_{\rm partner}\).
This certifies zero on that side. Then the pair XOR is exactly the
other mark. A partner with no certificate makes the pair ineligible.
An excluded number can still be prime.

| Screen | Minus | Plus | Total |
|---|---:|---:|---:|
| Initial | 134,217,727 | 134,217,727 | 268,435,454 |
| Survive primes through 71,582,789 | 8,333,563 | 8,332,776 | 16,666,339 |
| Partner certified zero | 7,173,765 | 7,173,361 | 14,347,126 |
| Also set aside proper powers of \(N-1\) | 7,173,763 | 7,172,377 | 14,346,140 |

Both sides survived trial division in 342,073 pairs. The partner screen
leaves at most one per pair. Setting aside 986 proper powers simplifies
the proof, including the cube exception in the short verifier.

The first implementation used inverse powers to strike j, checked
each root by positive powering and restored the square exceptions
within each page. The second generated the 4,205,682 odd primes
independently, sieved the signs separately in \(\ell\), lifted the roots
to \(p^2\) and subtracted square occurrences from counts. It enumerated
all possible power exponents dividing q. The two implementations agreed
on SHA-256 of the bit masks in increasing j, low bit first within a byte.

| Mask | SHA-256 |
|---|---|
| After trial division | 9e16c9b7e2d960fec2552a518035a7bee746ad759ff729afad937ffd963d4188 |
| Final eligibility | 077882e6ba8e8c6c56356002fbb2a56988283e5f845e4f588c59d037035cde07 |

## Cancellation at the midpoint

Include \(\ell=0\) for the series only. Put
\(M_\pm(z)=\sum_{\ell<H}p(N_\pm(\ell))z^\ell\) over the binary field.
For the [two reflected readings](grid_parallel_pelldiskpairs.md#two-consecutive-readings)
take \(h=q-1,\ L=2^h,\ J=L/2\), so \(4J=2^q\).
The primary contributions X and all negative contributions Y satisfy
\[
 M_+=X+Y,\qquad M_-=zX+Y,\qquad M_++M_-=(1+z)X\pmod{z^H}.
\]
Thus the pair cancels every negative contribution, including all the
distant bands in the [earlier jump](grid_parallel_pelldiskstride.md).

The surviving rows have the two highest bits set. In the notation of
the [midpoint window](grid_parallel_pelldiskpairs.md#midpoint-and-the-first-signed-screen),
\(c=L/8-1\), \(d=r\mathbin{\rm XOR}(r\gg1)\) and the first eligible
window power is \(d-\lfloor\operatorname{popcount}(d)/2\rfloor\).
Exactly \(d<H\) contribute possible positions. For \(d=H+u<2H\)
the subtracted term is at most u, and for larger d it is at most
\(d/2\). Summing the lengths over d uses total popcount
\(H\log_2(H)/2\) and \(H/2\) odd popcounts. It gives
\[
 H(H+1)/2+(\log_2 H-1)H/4=9{,}007{,}200{,}194{,}265{,}088
\]
positions, about 1.126 decimal PB at one bit each. This counts possible
inputs to an explicit calculation. The next identity avoids writing
this table.

## The decoder input

Use the [odd-square coordinate](grid_parallel_pelldisklog.md)
\[
 \psi(z)=\sum_{i\ge0}z^{i(i+1)/2},\quad
 t=\Delta(z)=z\psi(z)^8,\quad \Psi(\Delta(z))=\psi(z),\quad
 f(t)=\sum_{i\ge0}t^{4^i},\quad A=f\Psi,\quad K=2^{q-3}.
\]
Write \(\Lambda_{a,b}G=\sum_{i\ge0}([t^{ai+b}]G)t^i\).
Since \(f(\Delta)=\sum_{y>0}z^{y^2}\),
\(p(1+8r)=[z^r]A(\Delta)\). Define
\[
 \boxed{V(t)=\Psi(t)^2\Lambda_{4K,K}A(t)
          +t\Psi(t)^{-2}\Lambda_{4K,3K}A(t).}
\]
Then \(V(\Delta(z))=M_+(z)+M_-(z)\bmod z^H\).

To see this, \(\Lambda_{K,0}\) commutes with substitution by \(\Delta\).
All exponents in \(\Delta^i\) for positive i have the same 2-adic
valuation as i. After retaining multiples of K, Frobenius gives the
commutation. Put \(P=\Lambda_{K,0}A\). The two indices \(4\ell+1\)
and \(4\ell-1\) give
\(\Lambda_{4,1}((1+z^2)P(\Delta))\).
Expand \(P(t)=\sum_{i=0}^3 t^i P_i(t)^4\).
Only \(i=1,3\) contribute, with respective multipliers \(\psi^2\)
and \(z\psi^6=t\psi^{-2}\). Equivalently, with \(z(t)=t/\Psi(t)^8\),
\[
 V=\Lambda_{4K,K}\big(f\Psi^{1+8K}(1+z(t))^{2K}\big).
\]
The two sections in the boxed formula have stride \(2^{332192807}\).
The available direct construction reads an infeasible prefix of A.
The substitution has a compositional inverse, so small output size
alone gives no reason to expect cheap construction.

## Full width at small exponent

At \(q=3\), \(K=1\). Write \(D_i=\Lambda_{4,i}\psi\).
Using \(f=t+f^4\) gives
\[
 V(\Delta)=\psi^2(D_0+zD_2)+f(\Delta)(D_1+zD_3).
\]
The test builds the two parts using triangular exponents, composes
them with the inverse of \(\Delta\), multiplies the second by f and
adds them. The [packed implementation](grid_parallel_pelldiskseries.cpp)
then composes V with \(\Delta\). At \(H=2^{27}\) the two runs took
12.02 and 17.95 s to build V, then 3.64 and 7.22 s respectively to
decode it. The checks ran outside those timings.

* Direct enumeration of \(y^2+i(i+1)/2=4\ell\pm1\) matched all
  134,217,728 bits. Exactly 29,372,025 bits were one.
* Sieving \(25+16j\) through the square root of the largest input,
  \(2^{32}-23\), found 25,408,098 primes. The 21,686,395 with a
  certified zero partner all had a one in the decoded vector.
* Eleven arbitrary series passed FLINT composition and inversion
  checks. The direct scalar formula agreed with 668 individual pair
  counts at \(q=3,4,5,7,9,12,14\), including widths between powers
  of two. For \(q=12,14\) it also agreed with the binary row table.
  The replay checks the full-width input and output digests.

## Chance of selecting a prime with one proof

If the exact marks become available, choose uniformly from **all
marked eligible positions**. If there are none, count failure.
Let X count primes and F count marked composites among the eligible
numbers. The following assumptions model uncertainty about this fixed
list and remain unverified for this selection rule.

* With \(C=14346140\), assume \(\mu=E X\ge a=110C/10^9=1.5780754\).
* Assume \(E[X(X-1)]\le\lambda\mu^2\). No higher moments enter.
* Assume \(E F\le\delta=0.014102521\) rounded up. For instance,
  the [large-square model](grid_parallel_pelldiskodds.md#large-squares-and-the-resulting-estimate)
  assumes for each eligible number and prime \(p>71582789\) that
  the probability of divisibility by \(p^2\) is at most \(1/(p(p-1))\).
  A composite mark requires such a square. Summing the earlier bounds
  over C gives 0.01410252096632548. The j interval exceeds the sieve
  limit, so one large prime can divide several numbers.

Cauchy–Schwarz gives \(\Pr(X>0)\ge\mu/(1+\lambda\mu)\).
Subtracting \(\delta\) gives 50.3045% at \(\lambda=1.30\).
Integer counts and uniform choice improve the bound. For integers
\(x,f\ge0,\ r\ge1\), with \(0/0\) taken as zero here,
\[
 \frac{x}{x+f}\ \ge\
 \frac{x(2r+1-x)}{r(r+1)}-\frac{f}{r+1}.
\]
For \(n=x+f>0\), multiply the difference by \(r(r+1)n\).
For \(n\le r\) it equals \(x(r-n)(r+1-n)+fn(r-x)\).
For \(n\ge r+1\) it equals \(n(x-r)(x-r-1)+fr(n-r-1)\).
Both are nonnegative by integrality. Taking expectations with
\(r=\lceil\lambda\mu\rceil\) gives
\[
 \Pr(\text{selected number is prime})\ge
 \frac{\mu(2r-\lambda\mu)}{r(r+1)}-\frac{\delta}{r+1}.
\]
The derivative at fixed r is \(2(r-\lambda\mu)/(r(r+1))\ge0\).
The first term is continuous at changes of r and the charge decreases.
Thus substitute \(\mu=a,\ r=\lceil\lambda a\rceil\).
For a fixed first-mark rule, use the same integer inequality with
\(f=0\) to bound \(\Pr(X>0)\), then subtract all of \(\delta\).

| Excess allowed in the second factorial moment | First mark | Uniform mark |
|---:|---:|---:|
| 15% | 56.0636% | 57.0037% |
| 25% | 51.9130% | 52.8532% |
| 30% | 50.5150% | 51.5727% |
| 35% | 49.4773% | 50.5350% |
| 40% | 48.4397% | 49.4974% |

Percentages round down. The uniform bound reaches 50% at
\(\lambda=(6a-6-3\delta)/a^2\simeq1.375784\).
The half-width control retained 7,171,615 candidates and gave only
42.7514% at 15% tolerance.

For the displayed values the uniform bound is sharp under the three
aggregate constraints alone. Assign probabilities \(a(r-\lambda a)/r\)
and \(a(\lambda a-r+1)/(r+1)\) to \(X=r,r+1\) respectively and put
the balance at zero. Put \(F=1\) on probability mass \(\delta\) inside
\(X=r\), with \(F=0\) elsewhere. The replay checks the nonnegative
weights and equality using rational arithmetic. This example concerns
abstract counts. The arithmetic assumptions and the time to obtain the
marks still determine whether the strategy can work.

## Proving a selected number

For every eligible \(N=1+k2^q\) a prime base \(b\le107\) with
Jacobi symbol \((b/N)=-1\) was found by quadratic reciprocity.
For 7,174,288 the first base is 3 and for 3,730,332 it is 5.
A prime satisfies \(b^{(N-1)/2}=-1\bmod N\). Conversely, this
congruence forces each prime divisor to be one modulo \(2^q\),
and \(2^q>\sqrt N\), proving primality. Base selection alone
does not establish the congruence.

At \(q=402\), all 458 short-witness checks agreed with FLINT and the
full Proth test, including 15 primes. At prize size the
[short verifier](suffix.md) uses \(s=83065566\) with a descent limit
of 1,196. Save \(b^{k2^{q-s}}\bmod N\). The generator uses at most
28 binary steps for \(b^k\) and \(q-1\) squarings through the complete
test. Rechecking the saved witness independently adds \(s-1\)
squarings. This totals at most 415,258,400 updates. A full 365 days
for those updates would allow 75.943 ms each on average, before
selection, setup and I/O. Throughput on a T4 for this family remains
unmeasured. No prize-size proof was run.
