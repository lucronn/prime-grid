# Recovering a small factor from 199 exact sign readings

Given the signs for one prescribed split of \(M=2^p-1\), the
[decoder](prefix_factor.py) recovered all **53 archived prime factors
above \(2^{84}\)** with a common search bound \(B=2^{114}\).
It used 199 signs per factor and at most four matching denominators
per transcript. The replay generated those signs **using the known
factor**. Computing them cheaply on an unknown input remains open.
[Transcripts and results](prefix_factor.json)

For a product of two distinct primes, this sign is the
[optimal interference decision](keep_square.md). A general archive
parent can have more prime factors. In that case this calculation
assumes access to the specific pair of roots associated with the chosen
split. The aggregate quantum measurement can contain additional terms.

## Oracle and decoder

Suppose \(p\) is an odd prime, \(q\le B=2^b\) is a prime divisor of
\(M\), and \(r=M/q\) is coprime to \(q\). Let
\[
 h\equiv-1\bmod q,\qquad h\equiv1\bmod r,\qquad
 h=1+ur,\quad u=-2r^{-1}\bmod q.
\]
Choose \(s\) uniformly from 1 through \(S=2^{b+8}\). Check
\(\gcd(M,s)\) first. Every nontrivial result is a proper factor
under the size condition below. For a prefix length \(\ell\ge b+2\),
assume \(p>2b+\ell+8\). The oracle supplies \(\ell-1\) signs
\[
 \operatorname{sgn}\!\left[
   \cos(2\pi t/M)\cos(2\pi ht/M)
 \right],\qquad t=s2^j,\quad 0\le j\le\ell-2.
\]
Since \(4tq<M\), the first cosine is positive and the second has
the sign of \(\cos(2\pi ut/q)\). Indeed the distance of \(ut/q\)
from either quarter turn modulo 1 is at least \(1/(4q)\), while
the shift \(t/M\) is smaller. For a known \(q\), the replay computes
\(r\bmod q\) as \(((2^p\bmod q^2)-1)/q\). It never constructs the
prize-sized \(M\).

Let \(\|v\|\) denote distance to the nearest integer. The first bit
after the binary point of \(y=\|hs/M\|\) is zero. A positive reply
means the next two bits at positions \(j+1,j+2\) are equal, and a
negative reply means they differ. Starting with zero therefore yields
\(K=\lfloor 2^\ell y\rfloor\). Folding preserves all signs by evenness
and periodicity. Set \(x=(K+1/2)/2^\ell\). Then
\[
 |x-\|su/q\||\le 2^{-\ell-1}+s/M < 2^{-\ell}.
\]
The last inequality follows from the size condition. Thus \(q\)
appears among the denominators \(1<d\le B\) for which
\(|x-n/d|\le2^{-\ell}\) for some integer \(n\).

## Counting candidates without traversing the progressions

The order of 2 at \(q\) is \(p\). Hence \(q=1\bmod 2p\), and 2 is
a square modulo \(q\) because its order is odd. The supplementary
law for 2 gives \(q=\pm1\bmod8\). The denominators to inspect are
therefore in the union of two progressions of step \(8p\), starting
at \(1+2p((-p)\bmod4)\) and \(1+8p\).

Put \(P=2^{\ell+1},\ U=2K+3,\ V=2K-1\). The number of matching
numerators for \(d\) is
\[
 \left\lfloor Ud/P\right\rfloor
  -\left\lfloor(Vd-1)/P\right\rfloor.
\]
It is 0 or 1 because the interval has width \(2d/2^\ell<1\).
Summing over each progression segment uses two
[Euclidean floor sums](../folded-lattice/check.py). Recursively
bisect nonempty segments, merge the sorted streams and inspect at
most 64 denominators. Checking \(\gcd(d,(2^p\bmod d)-1)\) validates
any returned factor, even if the replies are wrong. For the archive,
the two progressions together contain more than \(1.54\cdot10^{25}\)
integers per input.

With cap \(C\), bisection for the two streams uses
\(O((C+1)b)\) floor sums, each with \(O(\ell)\) Euclidean divisions
after the first reduction. The small gcd checks use binary
exponentiation with \(O(\log p)\) modular products. The oracle
cost is separate.

## Probability bound

Consider a matching denominator \(d\) with \(q\nmid d\) when \(q\nmid s\).
The triangle inequality gives
\[
 \|dsu/q\|\le 2d/2^\ell.
\]
Because \(du\) is invertible modulo \(q\), at most
\(2\lfloor 2dq/2^\ell\rfloor\) **nonzero** residues of \(s\)
can satisfy the condition. Each occurs at most \(\lceil S/q\rceil\)
times. Thus the joint probability of a match and \(q\nmid s\) is at
most \(4d(1+1/256)/2^\ell\). When \(q\mid s\), the initial gcd
already succeeds.

Only smaller denominators can crowd out \(q\) in ascending order,
and none is a multiple of \(q\). By Markov's inequality, the
probability of missing a proper factor is bounded by the following
expression, with \(\mathcal D\) the union of the two progressions through \(B\).
\[
 \frac{4(257/256)}{64\cdot 2^\ell}\sum_{d\in\mathcal D} d .
\]
This overcounts by including larger denominators in the numerical
sum. It requires no independence among their events. The code sums
the two arithmetic series exactly and uses the smallest \(\ell\ge b+2\)
making the bound at most 1%. At \(b=114\) it gives \(\ell=200\)
on all 53 exponents, with worst bound below **0.634%**.

## Checks

The [orbit archive](orbit_product.json) identifies all 3,895 pairs by
a hash of the sorted list. The replay rechecks primality and divisibility
of the 53 selected pairs. For reproducibility each multiplier comes
from the low 122 bits of the SHA-256 digest of the UTF-8 string
formed by appending the decimal exponent to `prefix-factor-v1:`,
then adding one. These are fixed control inputs. The probability
bound above concerns a uniformly sampled multiplier.

The decoder receives just \(p,b,s\) and the signs. Across the 53
transcripts it used 10,547 replies, 11,130 floor sums, 53 initial gcds
and 53 denominator gcds. The lists contained 66 matches in total.
The first candidate in each list yielded the recorded prime divisor.
Here \(t\le2^{320}\), so the combined square label is the ordinary
integer \(z=t^2\le2^{640}\). These are chosen queries. An average
accuracy guarantee for random measured labels could miss all of them.

* Direct scans checked 96 lists against the floor-sum counts and ordering.
* On four small parents, 336 signs across 28 trials matched direct modular
  evaluation using the explicit root \(h\), including multipliers divisible by \(q\).
* At \(p=179,\ b=26\), 262 denominators matched. The first 64 suffice
  to recover 359. An all-positive transcript on the prime \(2^{127}-1\)
  returned no factor.

Run from this directory to rebuild all transcripts in memory and
compare them to the recorded results.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B prefix_factor.py
~~~
