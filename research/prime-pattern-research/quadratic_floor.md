# Two nearby quadratic floor sums

## Protocol · 2026-12-16

The [binary cutoff](binomial_projector.md) reduces a
derivative to the parity of units modulo sign. Pair
each such unit with its inverse. On \(N=k2^n-1\),
\(n=332192807,\ 1\le k\le 2^{28},\ k=1\bmod3\),
there are no roots of minus one. After removing the
trivial root of one, test whether the remaining parity
detects every composite. Seek a calculation using
only integer products, shifts and parity.

* For \(b=\lceil\log_2 N\rceil,\ L=3b-2,\ C=\lfloor
  2^L/N\rfloor,\ t=x^2-1\), take the XOR of bit \(L\)
  of \(Ct\) and \((C+1)t\). Sum over the complete
  half interval \(0\le x<k2^{n-1}\) in characteristic
  two, handling negative \(t\) using floor division.
  Prove the test or falsify it. Compare with division
  by \((N+1)^2\) after multiplying by \(N+2\) with and
  without a shift by \(N+1\). Look for exact reductions
  in precision via periodicity or cancellation at the
  last bit. Check what breaks at \(L=2b\).
* Assess the cost of evaluating each floor parity as a
  function of the binary digits of \(x\). Set \(n=2h+1\),
  \(T=2^h,\ M=2^{\lfloor h/2\rfloor}\). At the split
  between low and high digits, try the submatrix
  \(x=a+2kTj\) with \(M/4\le a\le3M/8\) and
  \(j=\lceil T/(2a')\rceil\) indexed by the same
  range of \(a'\). Test for a triangular minor of
  dimension at least \(2^{83000000}\) on every target
  entry. Analyze the XOR separately. Search for
  direct ways of summing that avoid materializing
  either bit sequence. Account for the cost of
  finding nonzero entries in a sparse representation.
* At all odd \(7\le N<1024\), compare every index
  in the half interval with modular squaring and count
  errors of the short-precision variant, both pointwise
  and after the XOR sum. Compare total root counts
  against independent factorization. Check the proposed
  minor by literal entries for \(h=12,13,16,17,20\)
  and \(k=1,4,7,64\). Include independent elimination
  and check each bit and their XOR.
* Use the earlier deduplicated grid restricted to odd
  \(7\le n\le11,\ k=1,4,\ldots,64\) for direct
  summation. Compare the two exact implementations,
  modular root scanning, uniform and TF997 on common
  TF64 survivors, charging all scans, Lucas proofs
  and U replays. Use [the priced TF28 supply](eta.md)
  with one setup day and a 75-day reserve. Require an
  actual method of computing the parity within the
  available selection time before crediting any gain.
  These are reused controls. No new large sieve,
  target vector, GPU work or reserved holdout.

### Refinements after the first run

The individual triangular minors were nonsingular and
their XOR zero. Try two folds at \(2^n\), routing each
low digit back with multiplier \(k\), and measure the
joint test on the same 25 survivors. For the odd
representatives \(x=2u+1\), divide by eight in the
shifted expression. Check the permutation of triangular
numbers modulo \(2^{n-1}\), the reflected lift formula
and possible repeated low words. Check nontrivial
root-support disjointness between survivors and the
minimum distance bound on the Boolean degree of each
nonempty aligned block. The benchmark pays for complete
scans, except for the modular early-exit control.

## Exact pointwise comparison

Let \(Y=N+1=k2^n\). Each odd prime power has exactly
two square roots of one since it must divide one of
\(x-1,x+1\). Thus the interval \(0\le x<Y/2\)
contains \(2^{\omega(N)-1}\) roots by CRT and pairing
signs. Removing \(x=1\) gives **odd parity exactly
on numbers with at least two distinct prime factors**.
For \(N=3\bmod4\) these are precisely the nontrivial
fixed points of inversion on units modulo sign, since
a prime factor three modulo four rules out \(x^2=-1\).
The [TF28 inputs](eta.md) have no proper powers by
the [dyadic argument](dyadic.md), so zero parity there
is primality. This exception matters on other inputs.

For \(x\ge2\), write \(t=x^2-1=qN+r,\ 0\le r<N\).
In the prescribed half interval \(0<t<N^2/4\).
Since \(2^L>N^3/4\), multiplying by \(C\) and \(C+1\)
then dividing by \(2^L\) brackets \(t/N\) strictly
within \(1/N\). The two floors are \(q-[r=0]\)
and \(q\), respectively. At \(x=0\) both give
minus one and at \(x=1\) both give zero. Hence
bitwise XOR at the selected bit gives precisely the
nontrivial roots. At \(L=2b\) the bracketing can
cross an extra integer even without a root. The
first counterexample in the run is \(N=29,x=12\),
where \(143/29\) is just below five.

There is a cheaper exact alternative. Write
\(t=Yv+u,\ 0\le u<Y\), using Euclidean remainders.
Then
\[
 \left\lfloor\frac{(Y+1)t+eY}{Y^2}\right\rfloor
   =v+\left\lfloor\frac{v+u+e}{Y}\right\rfloor
   \quad(e=0,1).
\]
This comparison selects \(v+u=Y-1\), exactly the
positive multiples of \(N\) in range. For \(t=-1\)
the sum is \(Y-2\). Splitting at \(2^n\) first leaves
one division by the small multiplier \(k\).

**Two folds suffice without division.** Set
\(H=2^n,\ f(t)=\lfloor t/H\rfloor+k(t\bmod H)\).
Then \(Hf(t)=t\bmod N\), read as a congruence.
For \(0<t<N^2/4\),
\[
  0<f(f(t))<k^2/4+k+k(H-1)=kH+k^2/4<2N
\]
on TF28. Test \(f(f(t))=N\) after skipping \(x=0,1\).
The same bound holds in the toy comparison since
\(k\le64\) and \(H\ge128\). The cost per position
is a square, shifts, additions and two multiplications
by small \(k\). The required sum still has \(Y/2\)
positions per candidate.

## Cancellation and rank

Take \(T=2^h,\ M=2^{\lfloor h/2\rfloor}\), so \(T=M^2\)
or \(2M^2\), and \(N=2kT^2-1\). At the proposed minor,
\[
 x=a+2kTj,\qquad j=\lceil T/(2a')\rceil,\qquad
 t=2kj^2 N+R,\quad R=2kj^2+4kaTj+a^2-1.
\]
For \(M\ge64\), \(M/4\le a,a'\le3M/8\), the columns
are distinct since the unrounded values at consecutive
indices differ by more than one. Also \(j\le 2T/M+1<T/2\)
with room for \(a\), so \(x<kT^2\).
Here \(j^2/T<9,\ a^2/(2kT)<1\) and
\(2aj\le3T/2+3M/4\), giving \(0<R<2N\).
Now
\[
 R-N=2k[j^2+T(2aj-T)]+a^2 .
\]
At \(a\ge a'\) this is positive. Otherwise
\(2aj-T<2a-T/a'\le(3/4-8/3)M\), making it negative.
Thus both individual bits have the same unit lower
triangular minor of dimension **\(2^{83048198}+1\)**
at the target. Their XOR on the entire minor is zero.

Consequently separate, exact linear representations
across this low/high digit split are infeasible. There
can be no such universal bound on the joint bit. Its
support is empty on a prime and a singleton on a product
of two distinct primes. Still, three limitations apply
to explicit representations of that support.

* On any nonempty aligned \(2^{n-1}\)-point block of
  a TF28 input, there are at most \(2^{\omega(N)-1}\)
  hits. A nonzero multilinear Boolean function of
  degree \(d\) on \(m\) bits has weight at least
  \(2^{m-d}\). Induct on the bits. If the last bit
  occurs, the difference across its two values has
  degree at most \(d-1\) and each nonzero difference
  gives at least one hit. Otherwise the weight doubles.
  Thus the required degree is at least
  \(n-\omega(N)\ge320328778\), since every prime
  divisor exceeds \(2^{28}\). A sparse Walsh expansion
  over the complex numbers also needs at least
  \(2^{320328778}\) characters, by Parseval and the
  bound on each unnormalized coefficient by the weight.
  This need not prevent a compact high-degree circuit.
* Across the TF28 positions, zero-pad each half interval
  to a common length. Distinct candidates are coprime
  since a common factor would divide the multiplier
  difference, smaller than every surviving prime factor.
  Their nontrivial supports are disjoint. Otherwise
  \(N_k N_l\) divides a positive \(x^2-1<N_k N_l\).
  Thus the rank of the full matrix of joint bits with
  one column per candidate is exactly the unknown
  number of composites.
* A supplied linear digit program for the zero-padded
  joint bit would also yield a factor on each composite.
  Given \(v A_1(x_1)\cdots A_b(x_b) w\), form the spans
  of suffix column vectors from right to left using
  both choices of each bit. Starting at \(v\), choose
  a bit whose new row is nonzero on the corresponding
  suffix span. If the support is nonempty, such a choice
  always exists. The resulting hit exposes
  \(\gcd(x-1,N)\) strictly between one and \(N\).
  For width \(w_0\), elementary elimination costs
  \(O(b w_0^3)\) field operations. This observation
  concerns an explicit program with free input bits,
  not an algorithm returning only total parity.

### Trying odd representatives instead

The odd list \(x=2u+1,\ 0\le u<Y/2\) represents
each sign pair once, with \(x=N\) an extra nonroot.
Then \(t=8T_u,\ T_u=u(u+1)/2\). The shifted floors
can divide the denominator and shift by eight because
\(Y\) is divisible by eight. The same digit-sum test
holds since \(0<t<NY\) on positive inputs and
\(v+u_{\rm rem}<2(Y-1)\), where \(u_{\rm rem}=t\bmod Y\).

Set \(P=2^{n-1}\). The triangular values on \(0\le a<P\)
permute the residues modulo \(P\). Indeed
\(2(T_a-T_b)=(a-b)(a+b+1)\) has exactly one even
factor, which would have to be divisible by \(2P\).
The lifts of each low word in the full \(kP\) interval
are represented by
\[
 u=a+2Pc,\qquad -\lfloor k/2\rfloor\le c\le
 \lfloor(k-1)/2\rfloor,
\]
reflecting negative \(u\) to \(-1-u\). These give
disjoint consecutive blocks of \(P\) covering the
interval, and preserve the low word. At a hit
\[
 0=2k^2 T_u=(ka+c)(k(a+1)+c)\pmod N.
\]
Two lifts \(c\ne d\) would force
\(N\mid(c-d)(k(2a+1)+c+d)\). The first factor is a
unit by TF28, while the second is strictly between
zero and \(N\). Thus no two roots can cancel within
a low word. This leaves a short quadratic congruence
on each of \(P\) possible words.

## Checks and cost

Run [python3 -B quadratic_floor.py](quadratic_floor.py).
The 131,322 indices at 509 odd inputs agreed with
the root and factorization criteria. There were 439
nontrivial roots and 17 proper prime powers. The
\(2b\)-bit variant made 6,148 point errors, all
false hits, and changed parity on 264 inputs. All
75,924 entries of 20 pairs of individual minors had
the predicted values and ranks. All joint minors vanished.

The 54 distinct grid inputs left 25 TF64 survivors,
19 of them prime. Each screen and TF997 gave all
19 and no composites, a factor of 1.316 in full-test
count. At 449,920 half-interval positions, times
including generation, Lucas tests and replay were
0.111 ms uniform, 0.187 ms TF997, 14.38 ms modular
early exit, 42.06 ms dyadic, 52.12 ms shifted and
39.70 ms folded. The six nontrivial hits had disjoint
supports. All 11,392 low words passed the triangular
checks. Six nonempty blocks all had full Boolean
degree. Apple M4 and Python 3.14.6, 0.47 s wall,
0.45 s CPU and 22.14 MiB peak RSS for the final run,
plus 0.24 CPU seconds for the first comparison.

Even one operation per femtosecond would allow fewer
than \(2^{75}\) positions per year. A single input
has at least \(2^{332192806}\) positions. Retire
the explicit scans and separate natural-order bit
programs. No gain over the [325,150 T4-year uniform
estimate](eta.md). A direct scalar still needs to fit
2.64558 seconds at all 7,766,338 positions for the
[conditional 68.83614% model](binomial_probe.md)
with the stated setup, proof and replay allowances.
