# Can binary sections extract the parity of the small divisors?

## Protocol · December 21, 2026

The [binary marker](gfn_divisor_marker.md) costs too much by
literal enumeration. Try power-of-two sections of its restricted
Lambert sum. Fix the coefficient cutoff at the square root
of the target, even when querying other indices. Determine
which denominators actually cancel. Prove or disprove that an
exact linear representation reading the index bits can stay
within the reduced budget. Cover every choice of how many
known low zeros to remove. Preserve the 40-bit census residues
of the requested N.

Independent pilot blocks at cutoffs from 3,232 through 65,568
suggested using intervals where the square diagonal is absent.
A block containing one square lost a rank. Test the following
before generalizing to the target.

* Check full and reduced pole counts by binary polynomial gcd
  on small progression sums, including composite denominators
  and denominators removed by a fixed wheel. Compare a
  direct coefficient implementation at scaled GFN targets.
* On additional small intervals check the quotient cutoff,
  matching of all low and high index pairs, diagonal correction,
  and rank by binary elimination. Require both coprime and
  screened-out terms, several low-bit section depths including
  ones where the stride does not divide the cutoff, plus a
  failing control for ignoring the diagonal.
* Establish the physical width, wheel and rank bounds using
  integer inequalities. Require the argument to apply on a
  finite interval containing the index of interest. Restrict
  any conclusion to methods that actually need those other
  coefficients. No primality inference from an auxiliary index.

## Target coefficient

Let \(A=2^{24},\ X=B^{2^{22}},\ N=X^2+1\) on the
[odd](gfn_disjoint_grid.md) or [shift-four](gfn_shift_four.md)
grids. Since \(X^2<N<(X+1)^2\), exactly one divisor in
each complementary pair lies at most X. Every divisor of N
is one modulo A. The binary test \(T_2(N)=2\bmod4\) therefore
asks for a one at index \(X^2/A\) of the following sum over
\(\mathbb F_2\)
\[
 F(z)=\sum_{\substack{1\le a\le X\\a=1\bmod A}}
             \frac{z^{(a-1)/A}}{1-z^a}.
\]
For every \(s=A2^h\mid X^2\) keep indices divisible by
\(2^h\), discarding h known trailing zeros of the index.
The resulting coefficient at t is
\[
 c_s(t)=\sum_{\substack{a\le X\\ a=1\bmod A}}[a\mid 1+st]\pmod2,
 \qquad 0\le t\le X^2/s .
\]
Each summand is periodic with period a and one active residue
\(-s^{-1}\bmod a\), interpreted as zero for a equal to one.

Fix an odd W coprime to N and restrict to
\(1+st=N\bmod W\). Divisors not coprime to W disappear.
For \(t=r+Wj\) a retained term still has period a, now
with active residue \(-(1+sr)/(sW)\bmod a\).
The physical W is the product of all odd primes through
5,000, the character prime 12,289 and all 4,882 progression
primes below \(2^{40}\). The order condition and the completed
census make N a unit. The 5,551 primes give a 195,187-bit
product. This fixes the full candidate residues at all these
primes, beyond just requiring that they miss.

## Which periods survive?

For a finite set S of retained odd denominators, put
\[
 D(S)=\sum_{\substack{d\ge1\\\#\{b\in S:d\mid b\}\ {\rm odd}}}
                  \varphi(d).
\]
The corresponding rational sum is proper with squarefree
reduced denominator of degree exactly D. Indeed, each
\(1-z^b\) has simple roots, and at a root of order d all
participating b have the same active exponent modulo d.
The derivatives there agree since b is odd. The common
nonzero residue survives precisely an odd multiplicity.
This also proves invariance under any invertible change of
the index modulo every retained b. It is essential to remove
the wheel nonunits before changing stride.

Over a splitting field, the coefficient at index j is
\(\sum_{\lambda}\alpha_\lambda\lambda^j\) for D distinct
nonzero roots with nonzero coefficients. The order of
each divides a member of S. The square matrix obtained
at \(j=j_0+i+wj'\), \(0\le i,j'<D\), is nonsingular for
any power of two w. It factors into two Vandermonde matrices
on \(\lambda\) and \(\lambda^w\) with nonzero diagonal
weights. Frobenius preserves distinctness. This describes
the periodic sum. Applying it to the entire infinite series
alone would leave a finite-prefix loophole.

## A finite interval after all known zero sections

Write \(n=1+st\) and
\(\theta_s(t)=[n=u^2,\ u=1\bmod A,\ u>0]\).
For \(n\le X^2\), the parity of **all** positive divisors
one modulo A is \(\theta_s(t)\), by pairing divisors.
Those above X correspond to complementary divisors below
\(n/X\) in the same class. Take \(T=1\bmod A\), with
\(T+A\le X\). On the entire interval
\[
                 TX<n\le (T+A)X
\]
this gives the exact formula
\[
 c_s(t)+\theta_s(t)=\sum_{b\in S}[b\mid n]\pmod2,\qquad
 S=\{1\le b\le T:\ b=1\bmod A,\ (b,W)=1\}.
\]
The right side here only needs to hold on the prescribed
wheel residue. The strict lower and weak upper endpoint
handle the transition at each new complementary divisor.
This argument uses \(s\mid X^2\), even when \(s\nmid X\).

On that interval consecutive square hits are separated by
at least \(\sqrt{TX}\) in t. For \(h=0\), eligible positive
roots are one modulo A. For \(h\ge1\), a root u one
modulo A has \(v_2(u+1)=1\), hence \(s\mid u^2-1\)
requires \(u=1\bmod s/2\). The increment in the square
divided by s is then at least u.

Use only exponent inequalities, with
\[
 X\ge 2^{166096403},\quad s\le 2^{83886080},\quad
 k=20400000,\quad T=2^k+1,\quad w=2^{41080000}.
\]
The upper bound on s uses \(v_2(B)\le10\), the lower
bound on X the [validated strip width](gfn_symmetric_carry.md).
The interval contains at least \(\lfloor AX/s\rfloor
\ge 2^{82210347}\) consecutive indices. Within it choose
two consecutive blocks each of length \(w^2\) starting at
a multiple of \(w^2\). Even three lengths fit, including
the alignment loss. Since \(2w^2<\sqrt X\), at least one
of the two blocks has no diagonal hit. The same construction
therefore works before or after explicit diagonal subtraction.

For every positive m,
\(\varphi(m)/m\ge1/(\omega(m)+1)\ge1/(1+\log_2m)\).
In fact the j-th distinct prime is at least \(j+1\), so
the product telescopes to this lower bound. There are
\(2^{k-25}\) values one modulo A in the upper half of
\([1,T]\). Each W consecutive terms cycles through all
wheel residues. Complete cycles cover at least half the
terms, and the retained fraction within a cycle exceeds
\(2^{-14}\). Every retained b in this half has
\(\varphi(b)>2^{k-26}\) and is its own only multiple in S.
Thus
\[
 \boxed{2^{40799934}=2^{2k-66}<D(S)<2^{2k}},\qquad WD(S)<w .
\]
For the upper bound sum b over the full progression. The
wheel bit length is well below \(41080000-2k\).

In the clean block starting at offset o let r be the least
nonnegative residue of \(X^2/s-o\bmod W\). Take
\[
 t=o+(r+Wi)+wWj,\qquad 0\le i,j<D(S).
\]
The low part is below w and the high part stays in the
same block. All entries meet the prescribed residue. The
period argument on this finite rectangle yields binary
rank D for the actual coefficients. A binary matrix with
odd determinant is also nonsingular over characteristic zero.

**Consequence.** Consider an exact evaluator required to
return these coefficients for every admissible t through
the specified endpoint. Suppose that at the indicated bit
split its result is a sum of R products of functions of
the high and low bits separately. Then \(R\ge D(S)\).
This includes exact linear state updates reading binary
digits in either direction with position-specific matrices,
and linear recurrences admitting a representation
\(u^\top M^t v\). It requires exact binary output over
\(\mathbb F_2\) or exact 0 and 1 in characteristic zero.
The rank is a bound on linear dimension. A nonlinear
state machine, an implicit arithmetic formula, approximate
scores or modular output after a threshold need separate
arguments.

In particular the auxiliary indices are smaller than the
GFN target and generally have no GFN form. The rank supplies
no lower bound for an evaluator asked only for
\(t=X^2/s\), a changing cutoff, or a finite list of powers.
A query-specific cancellation is still a possible route.

## Controls and cost

The [driver](gfn_lambert_rank.py) checked 464 rational
sums against binary polynomial gcd, with 444 reductions in
degree from the product of the denominators. Direct divisor
counts agreed on 47 small GFN targets under all 227 valid
section choices. Twenty-five targets passed the binary test.

For 50 additional pairs of finite blocks with enough
room for alignment, the square-corrected ranks agreed
on all 100 blocks and all 27,574 individual entries.
The wheel deleted terms on 27 cases and the stride failed
to divide X on 12. Thirty pairs met the sufficient spacing
inequality. Six of the other 20 pairs contained a diagonal
entry in both blocks, falsifying the first implementation's
unconditional clean-block assumption. A separate check at
\((A,T,X,s,W,w)=(4,5,3232,64,1,4)\) has raw ranks three
and four, corrected ranks both four. The first small test
generator also admitted a stride not dividing \(X^2\),
caught by its assertion and fixed before measurement.

An independent prime-researcher verified the finite split
and unit restrictions, with eight smaller cases including
three wheel choices. No candidate-scale enumeration was
performed. Including both failed controls and the completed
run, one low-priority M4 thread used 2.21 CPU / 2.35 wall
seconds, peak RSS 74,153,984 bytes. The final run alone
used 1.08 CPU seconds. No GPU or cloud work.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_lambert_rank.py
~~~

This blocks a small exact digit-linear representation of
the restricted prefix. Credited savings on the [prior full
budgets](gfn_phase_transfer.md) are zero, or 1.0000×.
