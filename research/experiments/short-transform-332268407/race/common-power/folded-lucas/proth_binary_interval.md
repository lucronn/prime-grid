# One 52-bit coefficient for 8,388,608 prime candidates

The candidates can be arranged so every position in a single arithmetic
progression represents a distinct, already screened Proth candidate.
A single coefficient modulo \(50331707^2\) identifies one or two primes
by a quadratic equation. A second method handles any number of primes
using at most 23 exact interval counts and a final individual check.
Both methods require an efficient way to extract a distant coefficient.
The direct algorithms tested here still cost at least one modular power
per candidate or expand an impractically long recurrence.

[Replay](proth_binary_interval.py) · [Earlier Gaussian screen](proth_binary_gaussian.md)
· [Earlier two-hit argument](proth_binary_syndrome.md)

## An interval with no missing positions

Take
\[
 K=2^{23},\quad N=6K-1,\quad L=\operatorname{lcm}_{1\le i\le N,\ (i,6)=1}i,\quad
 h=L^2,\quad m=186964201,\qquad Y=2^m h .
\]
For \(0\le j<K\) set
\[
 A_j=6j+5,\quad d_j=Y+A_j,\qquad n_j=d_j/A_j=1+Y/A_j .
\]
The bit lengths of \(L,h,Y\) are 72,614,321, 145,228,641 and
332,192,842. An independent prime-power sieve gives
\(\log_2 L\approx72614320.2231703\). The replay uses interval
arithmetic on the leading 96 bits of both endpoints to bound the
lengths at **100,000,002 through 100,000,009 decimal digits**.

Every \(A_j\) divides \(L\), hence \(L\mid h/A_j\) and \(h/A_j\)
is odd and below \(2^m\). Since \(Y\equiv A_j\equiv2\bmod3\),
\(n_j\equiv17\bmod24\). Thus 2 and 3 are excluded, and \(n_j\)
is 1 modulo every other prime through 50,331,647. The \(n_j\) are
pairwise coprime since a shared prime must divide a nonzero difference
of the \(d_j\), whose magnitude is below \(N\).

Define \(E=Y/2,\ F=3^E+1,\ Z=YF\). The three conditions
\[
 n_j\text{ prime},\qquad n_j\mid F,\qquad d_j\mid Z
\]
are equivalent. At a prime \((3/n_j)=-1\). Euler's criterion
raised to the odd \(A_j\) gives the middle condition. Any prime
dividing \(F\) must be 1 modulo \(2^m\), by the order of 3.
Two such factors, counting multiplicity, would exceed \(n_j<2^{2m}\).
Finally cancel \(A_j\) and use \(\gcd(n_j,Y/A_j)=1\).
For an independent certificate check
\(3^{(n_j-1)/2}\equiv-1\bmod n_j\) by Proth's theorem.

## A weighted coefficient and a direct decoder

For a set of consecutive indices \(I\), use the finite product
\[
 P(x,t)=\prod_{j\in I}(1-tx^{d_j}).
\]
For the full interval this is the finite q-Pochhammer product
\((t x^{Y+5};x^6)_K\). Its formal inverse exists because its
constant term is one. Take \(Q=50331707\), a prime congruent to
3 modulo 4. Evaluate the following coefficient in \(\mathbb Z/Q^2\)
with \(I=[0,K)\), differentiating before substitution:
\[
 C=[x^Z]\left.-\frac{xP_x+6tP_t}{P}\right|_{t=1+Q}.
\]
Expanding each geometric series gives
\[
 C=\sum_{j:\ n_j\ {\rm prime}}(d_j+6)(1+Q)^{Z/d_j}
   =\sum_{j:\ n_j\ {\rm prime}}(d_j+6)(1+Q Z/d_j)\pmod{Q^2}.
\]
The quotient in the expansion is integral on hits. Its reduction
modulo \(Q\) only requires multiplication by the inverse of \(d_j\).

The replay and an independent sieve computed
\(Y\bmod Q^2=164543670125341,\ E\bmod(Q-1)=0,\ Z\bmod Q=17153092\).
Put \(c=(Y+5)/6\bmod Q=9818043\), using the modular inverse of 6.
Every \(d_j\equiv6(c+j)\) is invertible. For at most two hits,
the least residue of \(C/6\bmod Q\) is the ordinary sum of \(c+j+1\)
over those hits. The possible ranges are disjoint.

| Prime count | Low residue | Recovery |
|---:|---:|---|
| 0 | 0 | Require the entire value to vanish |
| 1 | 9,818,044–18,206,651 | Subtract \(c+1\) |
| 2 | 19,636,088–36,413,302 | Subtract \(2(c+1)\) for the index sum \(s=i+j\) |

In the two-hit case subtract \(2(Y+11)+6s\) from \(C\) modulo
\(Q^2\) **before** dividing the result by \(Q\). Call the quotient
\(H\). Then
\[
 H/Z-2=(c+i)^{-1}+(c+j)^{-1}\pmod Q.
\]
The right side is nonzero since \(0<2c+s<Q\). Hence the product
\((c+i)(c+j)=(2c+s)/(H/Z-2)\) is known modulo \(Q\).
The discriminant is \((i-j)^2\). Take a square root by exponent
\((Q+1)/4\) and use the smaller of the two residues, since \(K<Q/2\).
Combined with the ordinary sum this recovers both indices. Recompute
the coefficient from those indices and individually verify candidates.
Three or more hits may alias. The synthetic pair \(0,K-1\) produces
125,236,427,476,296. The actual coefficient remains unknown.

For any multiplicity use
\[
 [x^Z]\left.-tP_t/P\right|_{t=1}\pmod{2^{24}} .
\]
Each prime in the interval contributes one, so this is the exact
count. Ask only about the left half at each split. Retain it if the
answer is positive, otherwise retain the right half. After 23 steps,
the survivor is the first prime if one exists. If all answers are zero
the last position still needs verification. The queried lengths total
at most \(K-1\).

## Independent characteristic-three formulation

In \(\mathbb F_{3^{46}}\), take \(\alpha\) of prime order
\(\ell=(3^{23}+1)/4=23535794707\). The coefficient
\([x^Z](-xP_x/P)|_{t=\alpha}\) is a sum of tags
\(a_j=\alpha^{Z/d_j\bmod\ell}\) on prime indices, because \(d_j=1\bmod3\).
Here \(Y\bmod\ell=19223942141,\ E\bmod46=0,\ Z\bmod\ell=14912089575\).
The \(d_j\) are distinct units modulo \(\ell\), giving distinct tags.

Conjugation \(a\mapsto a^{3^{23}}\) takes each tag to its inverse.
A sum \(v=a+b\) of distinct tags cannot vanish since \(\ell\) is odd.
It cannot have norm one since that would give \((a/b-1)^2=0\) in
characteristic three. It determines \(ab=v/\bar v\), hence the two
quadratic roots. The 73-bit version needs a lookup from tags to labels.
The 52-bit version above recovers the indices by arithmetic alone.

## What happens when extracting the coefficient

The replay used two literal rational-function algorithms on small
inputs. For the 52-bit version multiply numerator and denominator
by \(P(-x,t)\) at each step, keeping the requested even or odd
subsequence. Since every \(d_j\) is odd, the new denominator is
\(P(x,t^2)\). In characteristic three multiply by \(P^2\), then
select a ternary subsequence and cube the denominator coefficients.
A generic step still processes one index digit. Here \(Z\) itself
has more than \(Y/2\) ternary digits.

A jump past \(k\) ternary digits illustrates the difficulty.
Write \(B=3^k,\ r=Z\bmod B\). For each original stream
\(1/(1-tx^{d_j})\), retaining terms at \(r+Bv\) gives
\[
 \frac{t^{u_j}x^{b_j}}{1-t^B x^{d_j}},\qquad
 u_j=[r/d_j]_B,\quad b_j=(u_jd_j-r)/B.
\]
The constant term of the original stream can be removed for the
positive target index. The 52-bit summand also has the factor \(d_j+6\).
At \(k=E\) we have \(r=Y\), and the remaining coefficient index
is \(Y<d_j\). Only \(b_j=Y\) contributes. Computing
\(b_j=[-Y3^{-E}]_{d_j}\) separately still needs about 332 million
full-width squarings per label. Even one dense modulus for ordinary
simultaneous reduction needs over 348 decimal TB, since it contains
the product of the pairwise coprime \(n_j\), each above \(2^{332192815}\).

Two limits apply to the proposed shortcuts.

* **Grouping by a common affine shift.** At \(k=16\), \(r=31591766\)
  is a unit modulo 3. All \(u_j\) are distinct since equality implies
  \(3^{15}\mid i-j\) and \(K<3^{15}\). No three \((j,b_j)\) are
  collinear. For three increasing indices take the cyclic differences
  \(c_i\) of the other two, so \(\sum c_i=\sum c_i i=0\).
  Collinearity would imply
  \(Y\sum c_i u_i=-\sum c_i u_i A_i\). The right side has magnitude
  below \(2KBN<2^{80}\), forcing both sums to vanish. This gives
  \(\sum c_i u_i=\sum c_i i u_i=0\), forcing all three \(u_i\) equal.
  Thus representing these individual numerator shifts by affine
  pieces requires at least 4,194,304 pieces after only 16 trits.
* **Linear compression of the whole coefficient stream.** In the
  73-bit version each denominator has \(d_j\) simple roots because
  \(3\nmid d_j\). A root shared by two denominators would have order
  divisible by \(\ell\) and dividing \(|d_i-d_j|<\ell\).
  Every pole survives in the sum, also after any ternary section since
  the numerator monomials are nonzero there and \(t^{3^k}\) still has
  order \(\ell\). The reduced denominator degree is exactly
  \(\sum d_j\), a lower bound on the order of any eventual linear
  recurrence for the whole stream. These arguments leave open a direct
  calculation of the one target coefficient.

## Checks and coverage

The replay checked 1,422 candidates in 135 scaled batches by FLINT,
individual Proth congruences and the modular jump. There were 77 empty
batches, 45 singletons, 11 pairs and two triples. Both decoders
recovered every set of size at most two. The left-half rule found
a prime in all 58 nonempty batches. Five small batches also used
literal polynomial arithmetic with both coefficient formulas,
including \(Y=7040\) where 1,409 and 641 are both prime.
The full-size tests cover setup and synthetic decoding. In addition
to 2,052 generated boundary and random pair checks, an independent
implementation passed 6,106 zero, single and pair checks.

For a conditional estimate choose a finite set of primes \(p>N\)
and model \(Y\bmod p\) by independent uniform nonzero residues.
Each \(p\) forbids one distinct residue per label. Choose the set so
the marginal survival rate is at least \(\lambda=1.20\cdot10^{-7}\),
then independently thin survivors to this rate as in the
[shared-residue model](proth_binary_density.md).
For \(j\le7\), the joint survival ratio to independent marginals
at \(p\) is
\[
 \frac{1-j/(p-1)}{(1-1/(p-1))^j}\in
 [1-2\binom j2/(p-1)^2,1].
\]
The lower bound follows by truncating the binomial expansion after
the quadratic term and using \((1-1/(p-1))^j>1/2\).
The product loses at most \(2\binom j2/(N-1)\) by integral comparison.
Applying the [seven-term lower bound](proth_binary_syndrome.md#modeled-coverage)
gives **0.55257388** for one or two primes under this model.
The fixed batch's actual prime count and the cost of any fast
single-coefficient algorithm are unknown. This probability supplies
no annual discovery estimate without such an algorithm.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u proth_binary_interval.py
~~~
