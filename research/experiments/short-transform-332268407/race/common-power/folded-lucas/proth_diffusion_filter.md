# Finding one Proth candidate from 19 adaptive parity answers

A decoder can narrow 4,798,585 eligible labels to at most 11 using
19 cumulative XORs of **unmasked** intervals. The probability model
below gives a **50.20658%** lower bound on returning a list containing
a prime. The critical open problem is computing the XORs at prize
size. The measured runs use supplied bits or small examples. The
discovery percentage and the one-year budget both require an efficient
exact evaluator. [Decoder and numerical checks](proth_diffusion_filter.py)

## What each answer must supply

Write \(m=332192807,\ T=2^{26},\ n_t=1+(2+3t)2^m\) for \(0\le t<T\).
Each number is 17 modulo 24 and nonsquare. Let
\[
 R_t=\tfrac12\tau(n_t)\bmod 2,\qquad G(X)=\sum_{t=0}^{T-1}R_t X^t.
\]
The bit counts positive two-square representations modulo two with
the odd coordinate first. It equals one precisely for
\(n_t=p^{4a+1}u^2,\ p\) prime and \(p\nmid u\). Every prime passes.
Every composite pass has a repeated factor. Check each finalist until
\(3^{(n_t-1)/2}\equiv-1\bmod n_t\) proves primality, then repeat
independently. [Two-square identity and proof](proth_eta.md)

The first \(T\) terms of \(S_2^{(m-3)/2}(E_6^3/E_1)\) give \(G\),
where \(E_d=\prod_{j\ge1}(1-X^{dj})\) and \(S_2\) selects indices
\(4t+2\). Over \(\mathbf F_2\) a probe covering \(b\) original labels
from either end asks for a single coefficient,
\[
 \text{left}(b)=[X^{b-1}]\frac{G}{1+X},\qquad
 \text{right}(b)=[X^{T-1}]\frac{(1+X^b)G}{1+X}.
\]
The [52-bit decoder](proth_eta.md) recovers two hits at once. The
[256-bit histogram](proth_eta_histogram.md) uses fixed outputs. The
19-query procedure needs only one qualifying label and chooses the
next coefficient using earlier answers. Its execution time depends
on how much arithmetic the coefficients can share.

## Which labels can contribute

The [archive](proth_diffusion_cm.md) contains 62,309,839 proven
composites, \(A=4798585\) eligible labels and \(S=440\) unresolved
special cases. Both surviving groups were sieved through
\(B=17183108573\). At \(Z=2^{28}\) the
[small-prime power check](proth_eta.md) proved that all other raw
bits vanish except possibly those with square small-prime part.
There were 6,389,977 such labels, including 5,827,164 whose small-prime
part was one. At the other \(D=562813\) labels the small-prime part
is a nontrivial square. Removing it preserves the raw bit since
its divisor count is odd and the cofactor is coprime. The cofactor
loses at most 48,670 bits.

Among the original 5,827,164 survivors, prior checks establish raw
zeros for the [algebraic and earlier exclusions](proth_eta_products.md)
and the [next interval through 34 bits](proth_eta_band34.md). The
decoder replay verifies even parity for all 93 subsequent exclusions.
Thus the only potential contributors are \(A,S,D\). The decoder uses
the eligible bitmap to choose endpoints. It can operate without
knowing the locations of the \(D\) labels.

## Rank search

Choose left or right by a fair coin. In that order partition the
eligible ranks into blocks with sizes
\[
 a_1=A-11(2^{18}-1)=1915012,\qquad
 a_i=11\cdot2^{19-i},\quad 2\le i\le19.
\]
Probe the cumulative XOR through the last eligible label of each
block until the first odd answer. Include all intervening original
labels. The first endpoints in the two directions are \(t=26777263\)
and \(t=40316226\), giving disjoint intervals.

The preceding answer was zero, with the empty prefix initialized to
zero. Bisect in eligible rank, keeping a zero and a one at opposite
ends. This works even when the prefix parity changes many times. Stop
once the bracket covers at most 11 eligible labels. After the \(i\)th
block probe, \(a_i\le11\cdot2^{19-i}\), so the remaining bisections
fit in 19 total queries. If every block endpoint gives zero, return
an empty list.

Assume provisionally that raw hits coincide with primes in \(A,S\)
and prime cofactors in \(D\). Either of two events suffices for success.

* Some eligible block has odd parity and all outside labels are zero.
* The first eligible block has odd parity and all outside labels in
  its probed interval are zero. Every later probe then lies inside it.

## Probability assumptions

The archive is deterministic. The following bounds on unknown prime
events are model assumptions. Use independent comparison variables
with the same marginals. For the eligible group assume
\(l=182\cdot10^{-9}\le p_i\le u=183\cdot10^{-9}\). Use \(p_i\le u\)
for the special group and \(p_i\le v=151\cdot10^{-9}\) for prime
cofactors in \(D\). The estimates \(e^\gamma\log_2 B/(m+28)\)
and \(e^\gamma 28/(m-48670)\) motivate these scales. The bound on
special cases is a separate assumption.

For \(j\le13\) distinct labels assume joint probabilities in
\[
 \left[\left(1-\frac{\binom j2}{Z-T-j-1}\right)\prod_i p_i,
              \ \prod_i p_i\right].
\]
At a prime \(q>Z\) the multipliers give distinct nonzero roots for
the common power. If conditioning has ruled out at most \(T\) residues
and \(w\ge q-1-T\) units remain, the shared-residue model gives a local
joint-to-product ratio \((1-j/w)/(1-1/w)^j\). Its loss is at most
\(\binom j2/[w(w-j)]\) by the binomial bounds. Summing over all
integers \(q>Z\) using \(w(w-j)\ge(w-j+1)(w-j)\) gives the stated
allowance. This motivates the assumption for fixed inputs.

To transfer a success indicator \(f\) from the independent comparison,
expand its multilinear polynomial through degree 12. Each degree-\(j\)
coefficient is an alternating difference bounded in magnitude by
\(2^{j-1}\) for \(j\ge1\). On any configuration with \(r\) hits let
\(g(x)\) be the expected \(f\) when each hit is independently retained
with probability \(x\). The 13th derivative sums mixed differences
over ordered tuples, so \(|g^{(13)}|\le2^{12}(r)_{13}\) using a falling
factorial. Taylor's remainder at one is bounded by
\(2^{12}\binom r{13}\). For both laws the expected binomial moment is
at most \(\lambda^{13}/13!\) if the sum of marginals is at most
\(\lambda\). Combining both remainders and the lower-degree differences
gives an absolute probability error at most
\[
 \epsilon(\lambda)=\frac{(2\lambda)^{13}}{13!}
 +\sum_{j=2}^{12}\frac{2^{j-1}\lambda^j\binom j2}{j!(Z-T-j-1)}.
\]

## Composite passes

For each rough number and prime \(q>X\) assume the probability of
square divisibility is at most \(1/[q(q-1-T)]\), as for a uniform
lift after excluding up to \(T\) residues. Use \(X=B\) for \(A,S\)
and \(X=Z\) for the rough cofactors in \(D\). For \(X\ge2^b\),
bounding the primes in \((x,2x]\) by \(2x/\log_2 x\) via
\(\binom{2x}{x}<4^x\) gives the summed bound
\[
 L(X,b)=\frac{2}{X-T-1}\left(\frac1b+\frac1{b+1}\right).
\]
Take \(x=2^j X\) and bound all \(j\ge1\) denominators
\(\log_2 x\) below by \(b+1\). Write \(L=L(B,34)\). The chance of
any eligible composite pass is at most \(AL=3.25120\cdot10^{-5}\)
up to rounding.

For a count \(F\) of eligible composite passes, additionally assuming
product upper bounds on square events at distinct primes gives
\(\mathbb E\binom F2\le\binom A2 L^2=5.28514\cdot10^{-10}\) rounded
up. One prime above \(B\) cannot divide two labels. A further optional
refinement assumes the same product bound for distinct squares at
one label, another factor \(1/q^2\) for fourth powers, and a conditional
prime probability at most \(u\) for \(n_t/q^2\) given \(q^2\mid n_t\)
when \(q\le2^{128}\). That division loses at most 256 bits. Counting
one square with prime cofactor, two distinct squares, fourth powers
and larger squares then gives
\[
 \Pr(F>0)\le A\big(uL+L^2/2+L/B^2+L(2^{128},128)\big)
 <5.95\cdot10^{-12}.
\]
The discovery calculations only use the single-square bound.

## Conditional discovery and time budgets

Filtering every eligible label individually gives the modeled floor
\(1-(1-l)^A-\epsilon(Au)-AL=0.5824137022\) rounded. For the adaptive
procedure, in the independent comparison the probability of odd parity
in block \(j\) is bounded below by \(p_j=(1-(1-2l)^{a_j})/2\) since
all rates are below one half. The chance of an odd block is at least
\(P=1-\prod_j(1-p_j)=0.5362019575\) rounded. Write
\(z=(1-v)^D(1-u)^S=0.9184523172\) rounded. The actual independent
probability \(z'\) of zero outside hits is at least \(z\). Since the
two first intervals are disjoint, the product of their outside-zero
probabilities is at least \(z'\). Their average is at least
\(\sqrt{z'}\). The first block receives this improvement over the
all-outside-zero condition. Thus the two sufficient events together
give a comparison lower bound of \((P-p_1)z+p_1\sqrt z\).
After charging the joint error and every possible remaining repeated
factor, the modeled floor is
\[
 (P-p_1)z+p_1\sqrt z-\epsilon((A+S)u+Dv)
 -(A+S)L-DL(Z,28)=0.50206582199\ldots
\]
The comparison term is 0.50249165148, the joint allowance about
\(8.40\cdot10^{-7}\) and the square allowance about 0.000424990.

Using [the T4 estimate](proth_diffusion_cm.md) of 2,256,001 seconds
per proof or repeat, 1,000 seconds of setup and a 365-day year,
one attempt and one repeat leave 5.63145 seconds per eligible bit
for direct filtering. Eleven attempts and one repeat leave 4,462,988
seconds for the adaptive evaluator, averaging **234,894 seconds per
answer** over 19 answers. These are target costs.

Within a model allowing only binary feedback before terminal
pass/fail tests, 19 answers are minimal at this budget. Even granting
13 terminal attempts, 18 answers address at most \(K=13\cdot2^{18}\)
labels across all leaves after fixing any random coins. At each leaf
the sequence of failures determines all possible attempts until the
first success. The modeled probability of a prime anywhere in that
union is at most \(1-(1-u)^K+\epsilon(Ku)=0.46401047\) rounded.
Richer feedback from arithmetic would change this argument.

### Allowing more time for each answer

A second schedule permits 23 cumulative XORs and just one
finalist. Split the first 2,701,434 eligible ranks evenly into
two blocks of 1,350,717. Use the remaining block sizes
\(2^{20},2^{19},\ldots,2,1\). These sum with the first two to
4,798,585. Each block meets its bisection capacity
\(2^{23-i}\) after query \(i\). The first left and right
endpoints on the archived bitmap are 18,888,414 and 48,202,571,
so the first intervals are disjoint. The same proof gives
\(P=0.5458581549\) and a conditional discovery floor of
**0.5086685785**. Balancing the first two blocks matters. Filling
the second one to capacity and leaving 604,282 ranks in the first
would give only about 0.49756 by this bound.

With one terminal trial and one independent replay, the modeled
budget allows **27,022,998 seconds** across the queries, averaging
**1,174,913 seconds** or 13.60 days each. For this schedule the
replay checked another 138 supplied singleton cases at the start,
midpoint and end of each block in both directions. The
[weighted coefficient calculation](proth_diffusion_scalar.md)
implements a query and exercises both schedules with reduced
parameters and actual small candidates. Raising it to prize
size remains the missing step.

## Replay

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_filter.py
~~~

The replay checked 256 small numbers by direct two-square counts and
factorization, including eight composite passes. A separate scaled
Proth counterexample beyond 40-bit trial division has
\(q=2^{61}-1,\ h=574226494297925900367779066372547412076\) and
\(1+h2^{149}=77071375422072569526566432829730108106459840513\,q^2\).
Both factors are prime. The raw bit is one and the Proth proof fails.
This multiplier lies outside the archived family.

All 8,192 combinations of 12-bit vectors and orientations passed the
small decoder checks, including 2,432 cases meeting the sufficient
events. On the actual eligible bitmap, 114 supplied singleton cases
exercised both directions and all block boundaries with at most 19
queries. The updated single-thread replay including the 23-query
schedule took 1.47 CPU seconds and 1.73 seconds elapsed with about
114 MB peak resident memory.
