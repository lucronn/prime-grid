# One polynomial per shared Proth power

A single integer polynomial of degree at most four can certify the
product of all selected primes by squaring its roots **83,066,438**
times and evaluating once at minus one. This requires a suitable
starting polynomial. The exact readout passed 24 reduced batches
covering 72 prime occurrences in 192 label trials, with 18 distinct
primes. Forming one polynomial at every step of an ordinary chain
used **223,650 bits** versus **225,408** for combined residues,
saving less than 0.8%.

A [direct construction from the grid](grid_parallel_pelldiskmiddensepade.md)
now supplies the folded input from one power of three. It recovered
the correct prime product on 66 reduced batches. The cost of
carrying the coefficients through the remaining squarings still
exceeds that of separate tests in the measured comparisons.

For a randomized valid Proth base on the [dense grid](grid_parallel_pelldiskmiddense.md),
even writing just the largest coefficient of an arbitrary degree-at-most-32
relation at every step costs **over 1.51 years** at 320 GB/s with
probability above \(1-10^{-9}\). Full dense degree-32 frames cost
over 49.93 years. This allows repeated factors, variable widths,
unlimited computation and a different relation at each step.
The result concerns explicit writes for the entire chain. A fixed
base such as three, a direct terminal calculation, and a chain with
skipped states are outside its scope.

[Replay](grid_parallel_pelldiskmiddensejointtest.py) ·
[Earlier full relation bases](grid_subset_relations.md) ·
[Common rational values](grid_parallel_pellseed.md)

## Test and terminal readout

Use \(q=332192812\), \(N_j=1+2^q k_j\), \(k_j=1+30j\), \(0\le j<2^{27}\).
Of the [remaining 15,202,085 candidates](grid_parallel_pelldiskmiddensereuse.md),
take any subset of at least 9,156,169. This size comes from the
[fixed sampling model](grid_parallel_pelldiskmiddensedraw.md).
The statement below is simultaneous over all such subsets, including
choices after the base is known. Let L be the subset's least common
multiple.

Choose u uniformly with \(4(q+32)+128\) random bits, or 166,096,438
bytes. Form
\[
 y_t=(3u^2)^{2^t}\bmod L,\qquad 0\le t\le q-1.
\]
At a prime \(N_j\) with \(N_j\nmid u\), three is a nonsquare and
\(y_{q-1}^{k_j}=-1\bmod N_j\). A passing congruence proves primality by
[Proth's criterion](grid_parallel_pelldiskmiddenseproof.md).
Handle \(N_j\mid u\) separately using the original base three.
The estimated cost below grants this check for free.

A nonzero integer polynomial \(F_t\) satisfying
\(F_t(y_t)=0\bmod L\) is a relation for frame t. At a prime position
the final relation must satisfy
\[
 N_j\mid\operatorname{Res}_X(F_{q-1}(X),X^{k_j}+1).
\]
Thus one row of a relation basis suffices for a necessary test, allowing
false positives. Every proposed prime still needs a proof.

On six grids at exponents 20 through 40 in steps of four, use the
first eight labels per grid avoiding all primes through 127. Four
seed draws per grid included one nonunit modulo L and no \(N_j\mid u\).
The replay calculated every power directly and by squaring, then
took the first reduced row of the [existing basis](grid_subset_relations.py)
at degree four. It compared the terminal readout with FLINT primality
and the Proth test at every label. All 696 adjacent resultants of
\(F_t(X),F_{t+1}(X^2)\) were nonzero multiples of L. The bit count
charges five slots at the maximum magnitude width per frame and
ignores signs. Computing the relations here needs the residues as
inputs, so the comparison measures space.

## A sufficient test from one earlier polynomial

Let \(s=83066437\). The [odd-multiplier descent](suffix.md#divisor-exclusion)
at multiplier width 32 and descent length 1,139 excludes any proper
divisor greater than one of a label that is \(1\) or \(-1\bmod 2^s\),
since \(q=1\bmod3\). Given a polynomial P of degree at most D with
content coprime to L, apply the following operation r times modulo L:
\[
 P(X)=A(X^2)+XB(X^2),\qquad
 P_{\rm next}(X)=A(X)^2-XB(X)^2,\qquad
 r=s-1+\lfloor\log_2 D\rfloor .
\]
This gives \(P_{\rm next}(X^2)=P(X)P(-X)\). Write G for the last
polynomial. For any odd K, a prime p dividing L and
\(\operatorname{Res}(G,X^K+1)\) divides a prime label only.

Indeed the two polynomials have a shared root z in the algebraic
closure modulo p, even if the degree of G drops, because the second
polynomial is monic. Every such z has an ancestor \(\alpha\) with
\(P(\alpha)=0,\ \alpha^{2^r}=z\), by taking square roots backwards.
The initial polynomial is nonzero modulo p. Thus \(\alpha\) lies in
a field of size \(p^f\) with \(1\le f\le D\). Its multiplicative
order has two-adic valuation \(r+1\), since \(z^K=-1\) and K is odd.
Lifting the exponent gives
\[
 r+1\le v_2(p^f-1)
 \le\max(v_2(p-1),v_2(p+1))+\lfloor\log_2 D\rfloor .
\]
This forces one of the two excluded residues. Thus p must equal
the entire label. A prime label cannot divide any other label by
the index difference. In particular, every prime detected is
genuine even for an untrusted polynomial containing extra roots.

For completeness, any one of the following initial conditions works.

* Require \(P(y_{q-1-r})=0\bmod L\) and test each position with
  \(K=k_j\), or take their common odd least common multiple.
* Fold the odd exponent into the root. Require
  \(P(y_{q-1-r}^{k_j})=0\bmod N_j\) for every prime position.
  Now K is one, so \(\gcd(L,G(-1))\) yields the exact product of
  the prime labels. This input can be constructed using all labels
  on a pairwise coprime batch by CRT followed by taking a polynomial
  relation. On a general batch it suffices to satisfy each constraint
  modulo the part of the label coprime to the other labels, since
  prime positions are isolated. The storage bound below concerns
  the original states before this folding.

In both cases handle \(N_j\mid u\) separately as above. The replay
uses the degree-four reduced row at \(q-1-r\), and checks a second
choice \((X-y_{q-1-r})(X+1)(X^2-3)\) with an extra minus-one root
and a nonsplit quadratic at each prime. All 384 individual readouts
agreed with FLINT. The folded version returned the exact product on
all 24 batches. The smaller examples take s large enough that
\((2^s-1)^2>\max N_j\), which also excludes both signs since the
complementary divisor has the same sign modulo \(2^s\). The
calculation leaves the cost of generating a suitable input and
updating it across the full modulus unresolved.

Choosing an unrelated random polynomial is ineffective. Even
granting that every survivor is prime, a monic degree-four P with
a uniform constant term modulo L, independent of its other
coefficients, has probability below \(2^{-249126350}\) of detecting
any of them with the folded readout. At a prime label all
\(2^r\) roots of \(X^{2^r}+1\) already lie in the prime field
because \(r+1\le q\). Each root specifies one constant residue.
Summing the resulting upper bounds over fewer than \(2^{24}\)
labels gives \(2^{24+r-q}\). This leaves structured choices of P.

## A large part of L avoids short orders

Let D be the degree cap and c the maximum allowed multiplicity of
each cyclotomic factor per frame. For \(p^a\parallel L\), write
\(p=1+2^e d\) with d odd. All p exceed \(T=71582789\).
Put \(C=15202085,\ S=C(q+32)\). The sum of the log sizes in bits of
all prime powers in the least common multiple of the full survivor
list is at most S. In any allowed subset,
\[
 \log_2 L > 9156169q-27\cdot 2^{27}.
\]
Indeed a common prime divides the index difference. Since \(2T>2^{27}\)
and \(T^2>2^{27}\), such a prime has at most two positions and
contributes just one duplicate layer of at most 27 bits.

Use the following constants. The second row requires the cyclotomic
part to be squarefree. Other factors may repeat in either row.

| D | c | b | E | Odd-order elements A | Probability bound \(\theta\) | Loss cap \(\lambda\) |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 32 | 14 | 70,000 | 337 | 0.021 | 0.03 |
| 256 | 1 | 18 | 78,000 | 21,771 | 0.084 | 0.10 |

**Small odd part.** Suppose \(d<2^b,\ e>E\) and write \(q=ae+r\),
\(0\le r<e\), using a here only for the quotient. For \(p\mid N_j\)
the following integers are zero modulo p:
\[
 d^a+(-1)^a k_j 2^r,\qquad
 d^{a+1}2^{e-r}+(-1)^{a+1}k_j .
\]
Use the first integer for \(r\le e-34\), and the second only for
\(r>e-34\). In the first case \(k_j2^r<2^{e-2}\).
In the second case \(e-r\le33\).
Since \((\lfloor q/E\rfloor+1)b+34<E\) and \(k_j<2^{32}\),
the chosen integer has magnitude below \(2^e\) and must vanish.
The second cannot vanish by parity. The first can
vanish only if \(r=0,\ a\) is odd and \(k_j=d^a\). For \(d=1\)
this gives \(k_j=1\). For \(d>1\) the only possible odd divisors
of q below 32 are 1 and 7. The exceptional positions thus number
fewer than \(J= \lfloor 2^b/30\rfloor+1000\), allowing all
\(k_j<2^b\) and all seventh powers below \(2^{32}\).
Discard their entire contribution at cost at most \(J(q+32)\) bits.

The first layer for the remaining small d has total log size at most
\[
 U=2^{b-1}\left(E(E+1)/2+bE\right)
\]
by summing over all possible e and odd d. Repetitions of a
cyclotomic factor will cost up to \(cU\).

**Other losses.** Call an odd order m small when \(\varphi(m)\le D\).
The number \(A=\sum_{m\ {\rm small}}\varphi(m)\) in the table follows
by counting through \(2D^2\), since \(\varphi(m)^2\ge m/2\)
by multiplication over prime powers. Thus \(p>2D^2\).

Charge a prime as bad if \(p\mid u\). For \(d\ge2^b\), also charge it
when the odd part of the order of \(3u^2\bmod p\) is small.
For \(d<2^b\) with \(p^2\mid L_{\rm full}\), charge it if the odd
part of the order modulo \(p^2\) is small. For uniform u locally,
conditional on a unit, the odd-order projection is uniform because
squaring permutes that cyclic subgroup. In the first case the
additional probability is at most \(A/2^b\). In the second case
the subgroup has order dp, and a small order cannot contain p.
This has probability at most \(1/p\). Thus each bad event has
probability below \(\theta\) under its uniform local law.

Give each prime the weight \(w_p=\log_2(p^{v_p(L_{\rm full})})\).
The probability that the total bad weight exceeds \(\lambda S\)
is at most
\[
 \frac{\theta/C^3+3\theta^2/C^2+2^{-128}}{(\lambda-\theta)^4}.
\]
Indeed center the indicators at their local means. Under independent
uniform residues the fourth moment of the weighted sum is bounded
by \(\theta(q+32)^3 S+3\theta^2(q+32)^2 S^2\), retaining only single
fourth powers and paired second powers. Each product of four centered
indicators uses a modulus at most \(2^{4(q+32)}\) by CRT. The uniform
bit draw increases its expectation by at most \(2^{-128}\). Split
into complete periods and a remainder of relative size at most
\(2^{-128}\). The independent expectation of each product is
nonnegative and the product itself is at most one. Normalize by
\(S^4\) and use Markov. The replay obtains \(8.73\cdot10^{-10}\)
and \(1.40\cdot10^{-9}\) respectively, rounded up.

At each uncharged prime, the odd part of the order persists throughout
the squaring chain. A cyclotomic factor \(\Phi_n\) of degree at most D
has \(n<p\). Its roots modulo p have exact order n, so only one
distinct such factor can vanish. If it vanishes modulo a prime power
the order there divides n, hence its odd part is small. Consequently
at a good large d the cyclotomic contribution is zero, and at a good
small d each occurrence contributes at most one p. The factor X is
a unit there.

After these losses, the remaining log weight on any allowed subset is
at least
\[
 B=9156169q-27\cdot2^{27}-J(q+32)-cU-\lambda S.
\]
It exceeds \(2.2470\cdot10^{15}\) and \(2.1344\cdot10^{15}\)
respectively. This uses each retained power with its multiplicity.

## Transport between relations

Write \(h_t\) for the maximum coefficient bit length.
On a window of W states discard at each prime up to the sum of the
valuations of all polynomial contents in that window. The loss is
at most \(\sum h_t\) bits. Each retained p layer can now be allocated
at each state to a primitive irreducible noncyclotomic factor f other
than X, using at most \(v_p(f(y_t))\) layers for that factor occurrence.
Make these assignments independently at every state, keeping the
same set of layers. Consecutive assignments f and g give an edge.
When
\(R_{fg}=\operatorname{Res}(f(X),g(X^2))\ne0\),
the layers using that pair at p number at most \(v_p(R_{fg})\) by
the integral Bézout identity for the resultant.

For degrees d and e the product over complex roots gives
\[
 |R_{fg}|\le 2^{de} M(f)^{2e} M(g)^d
\]
with M the Mahler measure. Multiplicativity and
\(\log_2 M(F_t)\le h_t+\log_2(D+1)/2\le h_t+5\)
therefore bound all the nonzero edges on this transition by
\(D^2+15D+2D h_t+D h_{t+1}\) bits, even summing across every
factor pair.

When \(R_{fg}=0\), a root of f squares to a root of g. The absolute
logarithmic height \(H(f)=\log_2 M(f)/d\) doubles along the edge.
Take \((D,\ell,s,W)=(32,1031,14,63)\) or
\((256,65537,23,72)\). Every factor in play has \(H(f)>2^{-s}\).
Here is an elementary justification.

For a primitive irreducible polynomial \(f=a\prod_i(X-\alpha_i)\)
of degree d put \(g=a^\ell\prod_i(X-\alpha_i^\ell)\).
It has integer coefficients and \(g=f\bmod\ell\), by the symmetric
polynomial identities for powers and Frobenius. More explicitly its
coefficients come from the resultant of \(f(T)\) and \(X-T^\ell\).
The powered conjugates are distinct because a nontrivial quotient
of two conjugates of order \(\ell\) would have degree \(\ell-1\)
while their joint degree is at most \(d(d-1)\). They are disjoint
from the original conjugates since a power equal to a conjugate
would imply a root of unity by iterating the conjugacy.
The nonzero resultant of f and g is divisible by \(\ell^d\)
by subtracting f from g in the Sylvester matrix. The two nonzero
integer discriminants have magnitude at least one. Applying Hadamard
to the Vandermonde matrix on all 2d roots gives
\[
 \ell^d\le |\operatorname{Res}(f,g)|\sqrt{|\mathrm{disc}(f)\mathrm{disc}(g)|}
 \le (2d)^d M(f)^{(1+\ell)(2d-1)}.
\]
This proves \(H(f)\ge\log_2(\ell/(2d))/((1+\ell)(2d-1))>2^{-s}\).

If \(h_t+5<2^{48}\) throughout the window, no retained layer can
use only zero-resultant edges, because \(W-1=48+s\) doublings
would exceed the height cap. Counting at least one nonzero edge
per layer gives
\[
 \sum h_t\ \ge\
 \frac{B-(W-1)(D^2+15D)}{3D+1}.
\]
A larger individual width already exceeds this bound. Multiplying
by \(\lfloor q/W\rfloor\) and dividing by the number of bits
written in a year at 320 GB/s gives the costs below.

| Degree cap | Minimum bits per window | Years, largest coefficient | Years, D+1 slots |
|---:|---:|---:|---:|
| 32 | 23,165,739,602,702 | 1.5130 | 49.9301 |
| 256 | 2,775,633,886,286 | 0.1586 | 40.7667 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensejointtest.py
~~~
