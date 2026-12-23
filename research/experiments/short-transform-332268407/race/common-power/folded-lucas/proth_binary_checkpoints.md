# Limits on storing the common binary power

For the [common radix](proth_binary_radix.md), a shared rational function
with 64-bit coefficients needs degree **above 15 million at least once
every 25 binary states** in a successful batch of the first six million
labels. This holds for the original fixed input. A second bound covers
algebraic descriptions of individual states, including widely spaced
checkpoints, for a random input. [Replay](proth_binary_checkpoints.py)

## Inputs and prefixes

Use \(N=10^7,\ m=125000000,\ b=m-2,\ k=41096440\) and the odd lcm
\(L_N\) of the common-radix construction. Starting at its least eligible
\(x_0\ge 2^k\), take \(x=x_0+j\Delta\) with
\(\Delta=64090L_N^2,\ 0\le j<2^K,\ K=12246000\).
The replay gives \(\Delta<2^{28849657}\), so \(x<2^k(1+2^{-783})\).
This preserves the radix proof's magnitude, divisibility and order
inequalities. Write
\[
 W=1+2^b x,\quad M=2W-1,\quad E=W(W-1)=2^{2b}x^2+2^b x,\quad
 n_s=(M^2+4s^2)/(1+4s^2).
\]
There are 11,665,336 eligible labels. At a successful label,
\(p=n_s>2^{332192820}\) is prime and \(2^E=-1\bmod p\).
Since \(x,W\) are odd, \(v_2(\operatorname{ord}_p(2))=b+1=m-1\).

The \(332192877\) nonempty binary prefixes have \(t\) bits left, with
\(0\le t<332192877,\ J_t=\lfloor E/2^t\rfloor\) and state
\(Y_t=2^{J_t}\bmod n_s\). Advancing \(r\le t\) positions gives
\(Y_{t-r}=2^a Y_t^{2^r}\) modulo each label for the next \(r\) bits \(a\).

### A prefix restriction

For \(t\ge500,\ 1\le D<2^{65},\ -D\le u\le0\),
\[
                      v_2(DJ_t-u)<m-67.
\]
The two blocks \(x^2,x\) are separated since \(2k+2<b\).

* For \(t\ge2b\), the positive integer is at most
  \(D(x^2+1)<2^{2k+67}\).
* For \(b+k+1\le t<2b\), put \(l=2b-t\). Then \(J_t=x^2 2^l\).
  If \(u=0\), its scaled valuation is at most \(b-k-1+64\).
  For \(u<0,\ l\ge65\), the valuation is at most 64. When \(l<65\)
  the whole integer is below \(2^{2k+131}\).
* For \(t=b+h,\ 0\le h\le k\), modulo \(2^{b-h}\) the integer equals
  \(D\lfloor x/2^h\rfloor-u\), strictly between zero and
  \(2^{k+66-h}\le2^{b-h}\).
* For \(500\le t<b\), put \(l=b-t\). Then \(J_t=2^l x W\).
  If \(u=0\), the valuation is at most \(b-500+64\).
  For \(u<0,\ l\ge65\) it is at most 64. For \(l<65\) reduce
  modulo \(2^b\) to \(0<Dx2^l-u<2^{k+130}\).

## Fixed input and shared functions

Consider a successful batch containing the first six million labels.
Suppose every one of 25 consecutive states is a ratio of real integer
polynomials in \(T=2s\), with unit denominators at all labels, coefficient
magnitudes below \(2^{64}\) and degrees at most \(d=15000000\).
For consecutive ratios \(P/Q,R/S\) and next bit \(e\), the polynomial
\(B=2^e P^2S-RQ^2\) vanishes modulo \(n_s\) at \(2s\).
All 41 odd \(s\) through 81 are eligible since \(1+4s^2\le26245<N\).
For these points,
\[
 |B(2s)|<3\cdot2^{195}162^{3d}<2^{331000197}<n_s,
\]
using \(162^{45}<2^{331}\). Thus all 41 are ordinary integer roots.
If \(B\ne0\), its first nonzero coefficient is divisible by
\(\prod_{s=1,3,\ldots,81}2s>2^{243}\) after stripping initial powers
of \(T\). Each coefficient is bounded by
\(3(d+1)^2 2^{192}<2^{242}\), a contradiction.

Consequently every step is exact over \(\mathbb Q(T)\).
A nonconstant reduced ratio doubles its degree at each step and
\(2^{24}>d\). For a constant, the reduced numerator and denominator
are below \(2^{64}\) in magnitude by taking corresponding coefficients.
Any odd prime in either would be raised to at least \(2^{24}\)
after 24 steps. Thus the starting constant is \(\pm2^v\).
The final exponent \(2^{24}v+a\) has magnitude below 64, forcing
\(v\in\{-1,0\}\). At a successful label this would imply
\(v_2(J_t-v)\ge b\) by squaring the sign away. The prefix restriction
excludes it for \(t\ge500\), and for \(24\le t<500\),
\(v_2(J_t)=b-t\) while \(J_t+1\) is odd.

## Random input and algebraic checkpoints

Before drawing \(j\) uniformly, fix up to \(2^{6000000}\) nonzero
integer polynomials at each label and position, with degree below
\(2^{65}\) and \(\log_2\) maximum absolute coefficient at most \(2^{97}\).
A position is cheap at a successful label if its state is a root
modulo \(p\) of any listed polynomial. The list may differ by position
and label. It can include a relation in \(x,Y\) after substituting
\(x=(2si-1)/2^{m-1}\), clearing denominators and multiplying by its
Gaussian conjugate, provided the resulting polynomial satisfies these
bounds and is nonzero over the integers. Indeed \(i=M/(2s)\bmod p\)
squares to \(-1\).

For example, take a polynomial relation in \(x,s,Y\) with at most
23,437 terms. Each term stores a signed 64-bit coefficient and three
unsigned 64-bit exponents, totaling 5,999,872 bits with zero padding.
For fixed \(s\), substitute for \(x\) as above and clear the common
denominator \(2^{(m-1)d_x}\), with \(d_x<2^{64}\) the largest exponent
of \(x\). Since \(2s+1<2^{29}\), the sum of absolute Gaussian
coefficients has binary logarithm below
\(15+64+(m-1+29)2^{64}<2^{92}\). Multiplying by the conjugate
doubles this upper bound and gives degree below \(2^{65}\) in \(Y\).
The result qualifies whenever the specialized relation is nonzero.
This permits choosing the terms after seeing the input.

The probability of any successful label with two cheap positions
separated by \(500\le r\le122500\) is **below \(2^{-740}\)**.
This bounds the joint event over the input draw. It requires no
estimate of prime density.

### Resultants

For fixed \(s\), \(p=n_s(x)\) is strictly increasing. A nonzero integer
of binary logarithm at most \(H\) can have at most \(H/2^{28}\)
such prime divisors. Exclude draws where a successful prime divides a
listed leading coefficient. The union probability is at most
\(2^{6000000+24+29+97-28-K}=2^{-6245878}\).

With two cheap positions, pick a primitive irreducible integer factor
\(F\) carrying the first root and the listed polynomial \(Q\) at the
second. There are fewer than \(2^{65}\) factor choices. The integer
\[
                 A=\operatorname{Res}_T(F(T),Q(2^a T^{2^r}))
\]
vanishes modulo \(p\). For any listed polynomial \(P\), its Mahler
measure satisfies \(\log_2\mathcal M(P)\le\log_2\|P\|_1\le2^{97}+65\).
Multiplicativity and the root factorization give
\(\|F\|_1\le2^{\deg F}\mathcal M(F)\le2^{\deg F}\mathcal M(P)\).
Hadamard's inequality on the Sylvester matrix gives, if \(A\ne0\),
\[
 \log_2|A|<2^{65+r}2^{98}+2^{65}(2^{98}+2^{65+r})<2^{r+164}.
\]
Sum over labels, positions, pairs of descriptions, factor choices,
the \(2^r\) possible bit blocks and at most \(2^{r+136}\) primes.
Since \(\sum_{r=500}^{122500}4^r<2^{245001}\), the probability is below
\(2^{24+29+12000000+65+136+245001-K}=2^{-745}\).

### Why the resultant cannot vanish over the integers

Use the absolute logarithmic Weil height in bits, equal to the binary
logarithm of the primitive minimal polynomial's Mahler measure divided
by the degree. The product formula gives \(h(z^k)=|k|h(z)\) and
\(h(z/w)\le h(z)+h(w)\) for nonzero algebraic numbers.

A nonzero algebraic number of degree \(d\) that is not a root of
unity satisfies \(h>1/(8d^3)\). A nonintegral number has height at
least \(1/d\) from its leading coefficient. Otherwise choose a prime
\(4d<\ell<8d\) by Bertrand. If \(h<1/(\ell d^2)\), every conjugate
of each power with exponent \(k,\ell k\), \(1\le k\le d\), has
magnitude below two. The two integer power sums are congruent modulo
\(\ell\) by Frobenius and differ by less than \(4d\), hence agree.
Newton identities make the conjugate multiset invariant under raising
to \(\ell\). Iteration forces a root of unity.

If \(A=0\), a root \(\alpha\) of \(F\) gives a root
\(\beta=2^a\alpha^{2^r}\) of \(Q\). Both have height below \(2^{98}\).
Here \(\alpha\ne0\) because \(Y_t\) is a unit. For any two conjugates
\(\alpha_1,\alpha_2\), the corresponding \(\beta_i\) are roots of \(Q\).
If \(\alpha_1/\alpha_2\) were nontorsion, its degree below \(2^{130}\)
would give height above \(2^{-393}\). Then
\(h(\beta_1/\beta_2)>2^{r-393}>2^{99}\), impossible.

Thus for \(D=\deg F\), \(\alpha^D=\zeta\,\mathrm{Norm}(\alpha)\)
where \(\zeta\) is a root of unity in \(\mathbb Q(\alpha)\).
Since \(h(\beta^D)<2^{163}\), the rational norm must be
\(\pm2^u\). An odd prime in its reduced numerator or denominator
would contribute at least \(2^r\) bits after taking the power.
Also \(|aD+2^r u|<2^{163}\) forces \(-D\le u\le0\).
Absorb the sign into \(\zeta\). Its order \(q\) satisfies
\(\varphi(q)\le D\), hence \(v_2(q)\le66\).
By Gauss's lemma \(F\) divides \(2^{-uq}T^{Dq}-1\) over the integers.
Evaluating at \(Y_t\bmod p\) now forces \(v_2(DJ_t-u)\ge m-67\),
contradicting the prefix restriction.

## Cost and checks

Outside the exceptional input set, every 122,501 consecutive positions
at a successful label contain at most 500 cheap states. At least
\(332192877-2712\cdot500=330836877\) positions require larger
descriptions. If six million lanes write the same width per position,
and every record under six million bits decodes to a listed relation,
writing these positions once costs over **47.17 years** at
\(10^{12}\) bytes/s. A single shared record, arbitrary internal
representations and algorithms that omit these writes remain open.

The replay checks the integer bounds and 76,410 scaled prefix cases.
At 15 small FLINT-certified primes, direct modular powering reproduced
411 prefix states. FLINT's 1,494 nonzero resultants matched Gaussian
norms computed by independent integer squaring and were divisible by
the corresponding primes. The final one-bit transition supplied a
zero-resultant control outside the gap range.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_binary_checkpoints.py
~~~
