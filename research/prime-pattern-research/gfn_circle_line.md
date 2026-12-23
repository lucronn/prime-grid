# Pointwise theta filters at one fixed shift-four input

## Protocol before the small checks

Use the [shift-four grid](gfn_shift_four.md#inventory-and-the-shared-calculation)
and the [44-bit survivors](gfn_progression_holdout.md#holdout-results).
At the single target \(N=X^2+1\), test whether a short
sum of functions of the residues of \(a^2+b^2-N\)
can select the circle pointwise. Allow signed accumulation,
removal of the known boundary points, the complete wheel,
all known dyadic zeros, a valuation check and a gcd-one
restriction. Require the combined mask at zero to be one.

Predict total scalar period length above \(2^{69000000}\)
for exact isolation and above \(2^{29000000}\) with at
most half a unit of total absolute leakage. The proof
should work on interior ordered pairs at the fixed target.
Reject on any failed line congruence, primitive subset,
rank bound or lower bound on the surviving dimension.
Evaluate the physical inequalities with integers.

Use scaled lines with odd D from five through 97 coprime
to three, two-part from 2 to 16, powers 2 and 4 of D,
and odd wheels 3, 15 and 105. Check all first 128 steps
within the line, pairwise differences on short consecutive
index intervals, and exact echelon ranks of signed
periodic matrices. Require a nonprimitive deletion,
overlapping periods, and a demonstration of why small
signed scalar error alone does not imply small absolute
leakage. Compare exact circle counts with primality
verdicts on fourth powers of even bases 4 through 96
with the same 32 cutoff as the [one-job study](gfn_single_tag.md#literal-evaluator-and-next-question).
These are arithmetic controls, with no learned
selector, target labels or accelerator use.

## One circle and the class of filters

Fix any of the 3,271,642 surviving bases. Put
\[
 X=(16D)^{2^{22}},\qquad N=X^2+1,\qquad v=\nu_2(X).
\]
Every prime divisor of N is 1 modulo \(2^{24}\), by
the order of \(16D\) at that prime. Jacobi's two-square
formula gives \(4\tau(N)\) signed ordered representations.
There are no axis points since \(X^2<N<(X+1)^2\).
Consequently exactly \(\tau(N)\) positive ordered pairs
have norm N. A prime has just the known boundary pairs
\((X,1),(1,X)\), while a composite has interior pairs.
Restricting to primitive pairs gives \(2^{\omega(N)}\)
positive ordered pairs. In the Gaussian integers one
assigns each split prime power wholly to one of its two
conjugates to avoid a common rational prime. The four
units account for the four quadrants. This yields the
same primality criterion because [proper powers are
excluded](gfn_third_prefix.md#exact-criterion).

Consider any finite sum over scalar residue tables
\[
 F(k)=\sum_j f_j(k\bmod m_j),\qquad k=a^2+b^2-N.
\]
The tables can depend on this individual target. Require
\(F(0)=1\) and zero on all admitted off-circle pairs for
the exact version, over any field. For real or complex
tables also consider an error allowance
\(\sum_{a,b:\,k\ne0}|F(k)|\le B\), summed over admitted
pairs after combining all tables. The protocol takes
\(B=1/2\). Removing both known boundary pairs is allowed.
The bound needs only the primitive positive interior
pairs specified below. In particular it applies after
the following parity, wheel and valuation checks.

## A line of admitted offsets at one target

Use the [wheel and bit bounds](gfn_all_positions.md#finite-rank-in-odd-characteristic)
with W equal to the product of the distinct odd primes
through 5,000, the prime 12,289 and all progression primes
through 44 bits. The grid gives
\[
 \log_2W<3157899,\quad v\le41943040,\quad
 2^{166096403}\le X<2^{166596420},\quad 3\nmid X.
\]
Define
\[
 h=3\cdot 2^v,\quad Z=4\cdot 2^vW,\quad
 U=\left\lfloor {X\over 4hZ}\right\rfloor\ge 2^{79052418}.
\]
For \(1\le t\le U\) put \(a=X-Zt,\ b=1+hZt\).
Then \(1<b<a<X\), with a even and b odd, and
\[
 R(t)=a^2+b^2-N=Zt\big((1+h^2)Zt-2(X-h)\big).
\]
The bracket is a unit modulo three since \(3\mid h,Z\)
and \(3\nmid X\). Hence none of these pairs lies on
the circle. Their coordinates agree with \((X,1)\)
modulo W and \(2^{2v}W\mid R(t)\). In fact
\[
 \nu_2(X^2-a^2)=\nu_2(b^2-1)=v+1+\nu_2(Zt)
\]
by factoring the two differences of squares and using
\(2^{v+2}\mid Z\). Thus comparing the valuations of the
two nonzero terms also retains the line.

## Retaining primitive pairs

Write \(C=1+hX\). Since \(b+ha=C\), a common prime
divides C. It is odd, coprime to X and coprime to Z
because \(b\equiv1\bmod Z\). For each \(p\mid C\)
with \(p\nmid Z\), a common factor p occurs exactly at
\(t\equiv XZ^{-1}\bmod p\), a nonzero class.

Use indices from \(0,\ldots,U\) with \(t=i-j\) for
exactness. For the error bound use \(0,\ldots,
\lfloor\sqrt U\rfloor\) with \(t=(i-j)^2\).
In either case the forbidden differences modulo p
are contained in a pair \(\pm r\) for some nonzero r,
or the constraint is empty. Choose the classes
\[
     2jr\bmod p,\qquad 0\le j<(p-1)/2.
\]
No difference is \(\pm r\). Translate the chosen
classes independently and uniformly for each prime.
By averaging, some surviving index set I has fraction
at least
\[
 2^{-\omega}\prod_{p\mid C}(1-1/p)
 \ \ge\ {2^{-\omega}\over \omega+1},\qquad \omega=\omega(C),
\]
since the j-th distinct prime is at least \(j+1\).
This existence argument requires no list of the primes
of C. We have \(C<2^{208539462}\) and \(\omega<10^7\),
since \((10^7)!>(10^7/e)^{10^7}>2^{210000000}\).
The loss is therefore less than 10,000,024 bits.

## Rank of the restricted translates

For \(d=1\) or 2 the sequence \(f(t)=F(R(t^d))\) on
all integer t is a sum of sequences with periods
dividing the \(m_j\), by integrality of the polynomial.
The shift operator annihilates f when substituted into
\(\operatorname{lcm}_j(T^{m_j}-1)\). This polynomial
is monic with nonzero constant term. Its recurrence
determines each translate in both directions from
\[
    H=\deg\operatorname{lcm}_j(T^{m_j}-1)\le \sum_j m_j
\]
consecutive entries, also in characteristics dividing
some periods. Hence \(M_{ij}=f(i-j)\) restricted to I
has rank at most H.

For exact masks take \(d=1\). Positive differences
give admissible primitive off-circle pairs, so M is
triangular with unit diagonal. Thus
\[
           H\ge |I|>2^{69052394}.
\]
For bounded absolute leakage take \(d=2\). Each row
contains any positive squared step at most twice.
Distinct positive steps give distinct pairs, hence
\(\|M\|_F^2\le |I|(1+2B^2)\). The trace bound
\(|\operatorname{tr}M|^2\le\operatorname{rank}(M)\|M\|_F^2\)
follows from the singular values and Cauchy–Schwarz.
It yields
\[
 H\ge {|I|\over1+2B^2}>2^{29526184}\qquad(B=1/2).
\]
This includes nonnegative masks with aggregate leakage at
most one half. For signed masks a small final scalar error
can coexist with large absolute leakage.

## Checks and cost

The [checker](gfn_circle_line.py) enumerated 119,800
positive abscissas over 37 equally screened small inputs.
Both circle criteria matched FLINT on all 16 primes and
21 composites. Direct divisor counts agreed throughout.
On scaled lines 1,478 of 29,333 interior positions were
nonprimitive. The run checked 27,588 pairs of indices
and 135 cycle constraints. All 234 finite-field ranks
satisfied the recurrence bound with overlapping periods.
In 65 small examples the mask assigned weight 1 to
residue zero and a negative weight to one other class
in proportion to their frequencies. The signed sum on
the sampled primitive line vanished with absolute mass
at least two. These examples test the scope of the bound.

Run on one M4 CPU thread with the local cached environment

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_circle_line.py
~~~

Two runs agreed, taking 0.15 CPU seconds each, 0.17–0.19
wall seconds and at most 30,310,400 bytes resident.
The rank result is deterministic. The small checks supply
arithmetic controls only. There is no fitted model,
holdout enrichment estimate or independent target-scale
implementation. The bound measures explicit period
dimension. It gives no lower bound on the cost of
applying a succinct large period, the number of moduli,
or procedures with other prefilters that discard this
line. No savings are credited against the [search,
proof and independent replay budget](gfn_single_tag.md#annual-sensitivity-for-one-deterministic-proof).
The next separate question is whether an evaluator can
use signed cancellation over the complete admitted domain
while computing only the final scalar.
