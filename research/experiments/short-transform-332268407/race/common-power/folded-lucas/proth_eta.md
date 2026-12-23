# A 52-bit output for a contiguous Proth family

The last 52 coefficients of one binary series through index
67,108,863 determine every hit if there are at most two. An exact
trial sieve and a filter for algebraic factors can then identify which
positions deserve a proof. Under the explicit assumptions below, the
event of a clean prime and at most two hits has probability at least
**50.50176%**. Producing the 52 coefficients at prize size remains
open. This percentage describes a hypothetical exact evaluation.

[Replay and arithmetic](proth_eta.py) · [Native sieve](proth_eta.cpp)
· [Trial mask](proth_eta.bits) · [Small end-to-end calculation](proth_eta_sparse.py)

## Trial division and the proof after decoding

Put \(r=166096402,\ m=2r+3=332192807,\ N=4^{13}=67108864\) and
\[
 n_t=1+2^m(2+3t),\quad 0\le t<N,\qquad Z=2^{28}.
\]
All multipliers are below \(Z\). The numbers have 100,000,000 through
100,000,008 digits and are 17 modulo 24. For every prime in the
family, quadratic reciprocity gives \((3/n_t)=-1\).
The congruence \(3^{(n_t-1)/2}=-1\bmod n_t\) proves primality. Every
prime divisor would have order of 3 divisible by the full power of two
in \(n_t-1\), which exceeds \(\sqrt{n_t}\). A discovery would still
require an independent proof check and the EFF priority and publication
steps. [Rules](https://www.eff.org/awards/coop/rules)

For each prime \(5\le p\le Z\) mark
\(3t=-2-2^{-m}\bmod p\). The native sieve checks each root by
independent positive powering. A distinct implementation matched the
8 MiB mask, prime statistics, incidence count and the position of
survivor 4,800,000 at \(t=55277481\). The mask stores one bit per
position, low bit first, with one meaning no factor found.

| Quantity | Result |
|---|---:|
| Primes through \(Z\), including 2 and 3 | 14,630,843 |
| Sum of those primes | 1,906,816,620,981,654 |
| Factor incidences, once per prime per label | 160,646,580 |
| Distinct proven composites from trial division | 61,281,700 |
| Survivors | 5,827,164 |
| Survivors set aside because \(n_t-1\) is a proper power | 517 |
| Clean positions for final selection | 5,826,647 |

To enumerate the exceptions write \(2+3t=2^a v^p\) with \(v\) odd,
\(0\le a\le27\) and \(p\) a prime dividing \(m+a\). If \(p>27\)
only \(v=1\) is possible, then \(a\) is odd and \(p=2\) already
covers that multiplier. At labels 502,380 and 1,568,424 the odd part
is respectively \(91^3\) and \(133^3\), with \(a=1\) in both cases.
The factorization of \(1+x^3\) proves these two additional composites.
The remaining 515 square cases are excluded only from the clean count.

SHA-256 of the trial mask is
`f496a68af59a71439f9b83f3891919cd1af110d5b57741ae1634efd405d2b1ee`.
The first sieve took 4.77 seconds and its independent check used 1.88
CPU seconds. A native replay including all prime-power lifts took
8.19 seconds elapsed on a single low-priority Mac process, excluding
compilation. Timing varies with load.

## Which series encodes the candidates?

Write \(E_d=\prod_{\ell\ge1}(1-q^{d\ell})\).
At index \(k\), let \(n=24k+17\) and range over positive
representations \(n=A^2+16b^2\) with \(A\) odd. Both \(A,b\)
are prime to 3. Write \(\chi_3(u)=1\) at \(u=1\bmod3\) and
\(-1\) at \(u=2\bmod3\). The following three integer coefficients
give the count and two signed sums.
\[
\begin{aligned}
 T&=\frac{E_3^2E_4^2E_{24}}{E_1E_8E_{12}},
 & [q^k]T&=\sum 1,\\
 F_A&=\frac{E_1^5E_4^2E_6E_{24}}{E_2^3E_8E_{12}},
 & [q^k]F_A&=\sum A\chi_3(A),\\
 F_b&=\frac{E_2^3E_3^2E_8^2}{E_1E_4E_6},
 & [q^k]F_b&=\sum b\chi_3(b).
\end{aligned}
\]
At a prime there is exactly one pair. The simpler
\(E_1E_2^2E_8^2/E_4\) has an extra factor \((-1)^j\) on
each summand of the last row, where \(1-6j=A\chi_3(A)\).
For example at \(n=41\) it gives \(-1\) while \(F_b\) gives \(+1\).
Either sign allows reconstruction by trying both signs. Multiplying
the signed coordinate by four gives the even coordinate in the
[quarter-precision lattice](proth_divisor_quarter.md).

For the identities put \(A\chi_3(A)=1-6j,\ b\chi_3(b)=3i+1\).
Then \(k=j(3j-1)/2+2(3i^2+2i)\). The unsigned pentagonal series
equals \(E_2 E_3^2/(E_1 E_6)\) by the triple product. In the
following formulas \(E(z)=\prod_{\ell\ge1}(1-z^\ell)\).
\[
\begin{aligned}
 \sum_j(1-6j)q^{j(3j-1)/2}&=E_1^5/E_2^2,\\
 \sum_i z^{3i^2+2i}
 &=E(z^2)^2E(z^3)E(z^{12})/[E(z)E(z^4)E(z^6)],\\
 \sum_i (3i+1)z^{3i^2+2i}&=E(z)^2E(z^4)^2/E(z^2).
\end{aligned}
\]
The middle identity is the triple product. For the other two,
apply \(x\partial_x\) to the quintuple product
\[
 \sum_j q^{j(3j-1)/2}x^{3j}(1-xq^j)
 =(q,x,q/x;q)_\infty(qx^2,q/x^2;q^2)_\infty.
\]
At \(x=1\) this gives the negative of the first sum. At
\(q=z^2,\ x=z\) it gives twice the third sum. Multiply the
corresponding factors with \(z=q^2\).

Modulo 2, \(T=F_A=F=E_6^3/E_1\) and \(F_b=E_1 E_{16}\).
The two-square theorem gives \([q^k]F=\tau(n)/2\bmod2\).
Indeed \(n\) is nonsquare and each positive pair accounts for eight
signed ordered representations. A prime \(3\bmod4\) of odd exponent
would force a second such prime and both parities vanish. Otherwise
the representation count is half the product of exponent-plus-one
over primes \(1\bmod4\), and all omitted factors are odd.
The bit is one precisely when \(n=p^{4a+1}u^2,\ p\nmid u\).
A repeated factor can create a composite hit. The first example is
\(425=17\cdot5^2\). The replay checked all four signed and unsigned
series through 10,000 indices, including 2,657 primes and 420 composite
hits.

## Two fixed convolution steps

Use binary series and \(S_j H=\sum_{t\ge0}[q^{4t+j}]H\,q^t\).
Set \(G_i=S_2^i F,\ P_i=E_1G_i\). The selected original index is
\(4^rt+2(4^r-1)/3\), so \(G_r[t]\) is the raw bit at \(n_t\).
Frobenius and Jacobi's identity give
\[
 D=E_1^3=\sum_{i\ge0}q^{i(i+1)/2},\qquad
 P_0=D(q^6),\qquad P_{i+1}=S_2(DP_i).
\]
Indeed \(E_1^4=E_1(q^4)\) comes through the section as \(E_1(q)\).

Let \(\alpha\) be the generator used by the replay in
\(\mathbf F_{2^{26}}\), with minimal polynomial
\(x^{26}+x^{14}+x^{10}+x^8+x^7+x^6+x^4+x+1\).
It has order \(N-1=3\cdot2731\cdot8191\).
Let \(J\) be the product of the minimal polynomials of
\(\alpha,\alpha^3\). It has degree 52 and packed coefficients
`0x1150c9c38c850d` with the constant term at the low bit.
The desired output is
\[
 V_j=[q^{N-52+j}]G_r/J,\qquad 0\le j<52.
\]
After the \(r\) identical steps above, start 52 channels
\(H_j=q^{51-j}P_r\). Apply the following step **13** times to each
and read the constant coefficients.
\[
 H\longmapsto S_3(D J^3 H).
\]
The combined kernel is \((E_1J)^{N-1}\), equal to \(1/(E_1J)\)
through degree \(N-1\), and the combined section selects \(N-1\).
This supplies the window using only a triangular kernel and a second
fixed kernel with a short polynomial factor. An independent
implementation starts with
\(P_0/(E_1(q^{4^r})J(q^{4^r}))\), which pulls the extra factor
through all \(r\) sections. Both implementations agree on the small
power-of-four lengths in the replay.

## Reading the window

Let \(G\) be the first \(N\) terms of \(G_r\), and \(U\) the first
\(N\) terms of \(G_r/J\). Write \(J U=G+q^N R\). Only the final
52 terms of \(U\) contribute to the overflow, so
\[
 R=\left\lfloor J\left(\sum_{j=0}^{51} V_j q^j\right)/q^{52}\right\rfloor .
\]
Here the floor drops negative powers after division. Consequently
\(G(\beta)=\beta^N R(\beta)\) for both \(\beta=\alpha,\alpha^3\).
This also works for hits in the final 52 positions.

The index \(t=0\) has bit zero. At that index \(n_0\bmod257^2=97\cdot257\)
but \(n_0/257=6\bmod7\), a nonsquare. Thus labels \(1,\ldots,N-1\)
map bijectively to the nonzero field elements \(x=\alpha^t\).
Let \(s=G(\alpha),\ c=G(\alpha^3)\). If there are two hits
\(x,y\) then \(s=x+y\ne0\) and \(xy=(c+s^3)/s\). Recover their
values from the quadratic and take discrete logs in the three
small subgroups. A zero product with nonzero \(s\) gives one hit.
Zero \(s,c\) gives the empty set under the two-hit cap. More hits
can alias as a smaller set. Every decoded clean label requires a
Proth check.

The direct section replay compared 1,088 coefficients with divisor
counts and checked 293 full-length supplied supports. Independent
checks by odd-divisor enumeration and binary long division covered
730 coefficients and all 4,254 supports of size at most two on
labels \(1,\ldots,L-1\) for \(L=52,77\).

## Checking the whole unmasked interval

For each trial prime \(p\) lift the unique root to \(p^2,p^3,\ldots\)
until its first representative lies beyond the batch. If a surviving
position has odd valuation at \(p\), a raw hit requires
\(p=17\bmod24\), valuation \(1\bmod4\) and \(p n_t\) a square.
The native replay finds a disqualifying condition or a quadratic
nonresidue witness at a prime through 313 at every needed position.
It aborts on a missing witness. After this step the surviving positions
are exactly those having square small-prime part. The count is
\(W=6389977\). Summing the largest possible even exponent times the
bit length of each contributing prime bounds the loss in cofactor size
by 48,670 bits everywhere. SHA-256 of the recomputed secondary mask is
`f9f368b16ab2ef40b8a47b88a6907a0c12ea288b69b315f3140f781262c1ccd4`.

At each of those \(W\) positions divide away the complete small-prime
part. Outside the event that some prime \(p>Z\) divides a candidate
twice, a raw hit is equivalent to a prime cofactor. For a clean
position that cofactor is the original number.

The following are **model assumptions** for this fixed sequence.

* Each cofactor has a prime probability \(p_i\) at most
  \(h=1.51\cdot10^{-7}\). On the \(C=5826647\) clean labels assume
  at least \(l=1.49\cdot10^{-7}\). The usual rough-number estimate
  \(e^\gamma\,28/\log_2(\text{cofactor})\) is about
  \(1.5012\) to \(1.5015\) times \(10^{-7}\).
* Joint probabilities through 13 distinct labels lie between
  \((1-\binom k2/(Z-k-1))\prod p_i\) and \(\prod p_i\).
  This is the shared-residue model. For a further prime \(p>Z\)
  the forbidden nonzero residues of the common power are distinct
  because the multipliers are distinct and below \(Z\).
  The local joint-to-product ratio is
  \((1-k/(p-1))/(1-1/(p-1))^k\). Its loss is at most
  \(\binom k2/((p-1)(p-1-k))\) by the binomial bound and
  Bernoulli's inequality. Summing the losses over all integers
  above \(Z\) gives the stated allowance.
* For each remaining label and \(p>Z\), the modeled square-divisibility
  probability is at most \(1/[p(p-1)]\), as for uniform units
  modulo \(p^2\). These heuristics extrapolate to a deterministic
  list. The sieve counts alone imply no positive chance of discovery.

For independent Bernoulli variables the probability of one or two
successes with at least one clean success is minimized by \(l\) on
clean labels, \(h\) elsewhere. Increasing a clean probability gains
at least the probability of zero other successes minus the probability
of two. The latter divided by the former is at most
\((Wh/(1-h))^2/2<1\). Increasing an outside probability can only hurt.
With \(u=l/(1-l), v=h/(1-h)\) the minimum equals
\[
 (1-l)^C(1-h)^{W-C}
 \left(Cu+\binom C2 u^2+C(W-C)uv\right)=0.5084182986\ldots
\]
For each qualifying set of \(j=1,2\) successes apply inclusion-exclusion
to the remaining labels through the negative term \(k=11\).
Relative to the independent expression, subtract for each \(j\)
\[
 \frac{(Wh)^{j+12}}{j!\,12!}
 +\sum_{k=0,2,\ldots,10}
  \frac{(Wh)^{j+k}\binom{j+k}{2}}{j!\,k!\,(Z-j-k-1)} .
\]
The first term bounds the independent truncation error. The others
charge joint losses on the positive terms. The total is below
\(1.593\cdot10^{-8}\).

Finally the primes in \((x,2x]\) divide \(\binom{2x}x<4^x\).
For \(x=2^kZ\) their count is at most \(2x/(28+k)\). Hence
\[
 \sum_{p>Z}\frac1{p(p-1)}
 \le\frac{1+1/Z}{Z}\left(\frac2{28}+\frac2{29}\right)
 <\frac1{7Z}.
\]
Subtract \(W/(7Z)=0.0034006456\ldots\) by a union bound.
The resulting floor is **0.5050176370** under these assumptions.
On the event counted here, one decoded clean label and one independent
repeat of its proof suffice.

## Three actual small windows

The [sparse replay](proth_eta_sparse.py) generates the bits directly
from positive coordinates. For each \(b\) with \(3\nmid b\), compute
the square root of \(1-16b^2\bmod 2^m\) on the branch \(1\bmod4\)
by inverse square root iteration. The two signs modulo \(2^{m-1}\)
give one absolute centered value. All examples have maximum radius
below \(2^{m-2}\), so no other positive representative fits.
For each qualifying representation XOR the last 52 coefficients of
\(q^{t-a+1}/J\) through local degree \(b'-a\), with original label
interval \([a,b')\). Decode first, then compare against full
factorizations, trial division and base-three Proth proofs.
These examples were selected for sparse answers and one composite
alias. They test correctness, with no statistical inference.

| Depth | Labels | Representations | Packed window | Raw labels | Proved prime labels |
|---:|---|---:|---|---|---|
| 15 | 1–54 | 88 | c2e7400000000 | 37, 49 | 37, 49 |
| 15 | 407–464 | 62 | 5015c4c65b73a | 414, 433 | 414 |
| 17 | 1–54 | 74 | 1d8a9a2d6dce8 | 6, 29 | 6, 29 |

Label 433 in the middle example gives \(11175504904193=7^4\cdot4654520993\).
The small projections took about 0.003 to 0.022 CPU seconds each.
Enumerating \(b\) at full scale would require a range exceeding
\(2^{166096414}\). This implementation serves as a correctness check.

## Why merging the identical steps still fails

For \(d\) steps, write \(M=4^d,\ h_d=2(M-1)/3\). The merged row at
output \(k\) reads coefficient \(Mk+h_d\) of
\[
 E_1^{M-1}P_i=E_1(q^M)P_i/E_1.
\]
For any nonempty XOR of output rows, take the largest selected \(k\).
At the input indices \(Mk+h_d-j,\ 0\le j\le M/2\), all smaller rows
vanish and the weights are ordinary partition parities \([q^j]1/E_1\).
The final 52 window rows are independent triangular combinations of
the \(P_r\) prefix because \(1/(E_1 J)\) has constant term one.

For an explicit support bound, every prime \(p=17\bmod24\) through
\(x=12M\) gives a one in \(F=E_6^3/E_1\) through degree \(M/2\).
Theorem 1.2 on the Chebyshev function gives
\(\theta(x;24,17)>x/8-x/(160\log x)>x/9\) at both depths below.
Thus there are more than \(x/(9\log x)\) such primes.
The support of \(E_6^3\) through \(M/2\) has at most
\(1+\sqrt{M/6}\le 2^{d-1}\) positions. Counting contributing pairs
gives more than \((8/3)2^d/\log(12M)\) odd partition values.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085)

Consequently each nonzero output combination depends on more than
\(2^{166096375}\) arbitrary input bits for a full merge, and more
than \(2^{83048175}\) for a half merge. This rules out listing the
nonzero weights. It leaves a calculation exploiting the actual
triangular seed open. For the [prior planning allowance](proth_divisor_order.md)
of 27,022,998 selection seconds, an iterative method would have to
average under 0.163 seconds per principal step including its share
of all supporting work. The literal prefix grows fourfold per step
when traced backward. No prize-size runtime has been established.

## Replay

Run in this directory. The first command checks the saved trial mask
and studies. Adding the sieve flag rebuilds both masks in memory
using a temporary native executable. The second command evaluates
the three small windows.

```sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta.py --sieve
nice -n 19 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_eta_sparse.py
```
