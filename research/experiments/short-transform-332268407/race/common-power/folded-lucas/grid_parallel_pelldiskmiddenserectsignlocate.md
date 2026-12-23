# Counting primes with three consecutive positions

The [shared elliptic test](grid_parallel_pelldiskmiddenserectsignbatch.md)
can be replaced by a parity computation with the same prime locations
and no elliptic coordinates. A second formula recovers the count
modulo 2,821,109,907,456, enough for an exact result over the
[4,734,622 survivors](grid_parallel_pelldiskmiddenserectsign.md).
The [replay](grid_parallel_pelldiskmiddenserectsignlocate.py) found
all four primes in 13 reduced examples by both methods.

The direct parity computation visits more than
\(2^{332242940}\) positions over the current mask. The sparsity
estimate below rules out finding enough events by uniform sampling
on a small budget. Fast summation remains open.

## The three-position rule

Write \(N=X^2-X+1,\ X=A^D(sq)^M,\ M=1679616\). Every prime
divisor p satisfies \(p=1\bmod M\). Every composite has at least two
**different** prime divisors. Indeed an even power would be a square
strictly between consecutive squares. If \(N=p^e\) with e odd,
then \((N-1)/(p-1)\) is odd, so \(p=1\bmod 2^{403D}\), excluded by
the [single-divisor argument](grid_parallel_pelldiskmiddenserectsign.md#why-a-single-sign-proves-primality).

On the cycle of residues modulo N call a position a unit when its
gcd with N is one. Let \(\gamma_d\) count forward gaps of length d
between consecutive nonunits. Set a bit to one, then for every
\(1\le a\le(N-1)/2\) toggle it whenever the three positions
\(a-1,a,a+1\) are **nonunit, unit, nonunit**. The result is exactly
the prime bit. Equivalently,
\[
                [N\text{ prime}]=1-(\gamma_2/2\bmod2).
\]
Reflection pairs all such triples, since the only fixed center is
zero and is a nonunit. Thus the half-cycle gives precisely half
of \(\gamma_2\). If the bits are packed in the order of the existing
survivors, the output takes 591,828 bytes.

For the proof, let \(U_j\) count runs of j units with a specified
starting position ranging over the cycle, with \(U_0=N\). For
\(0\le j\le M+1\) the Chinese remainder theorem gives
\[
 U_j=\prod_{p^e\parallel N} p^{e-1}(p-j).
\]
Exactly j starting residues modulo p are forbidden. Inclusion-exclusion
gives \(\gamma_2=U_1-2U_2+U_3\). At a prime the gap count is zero.
At a composite both \(U_1\) and \(U_3\) have at least two even
factors, whereas \(U_2\) is odd. Thus \(\gamma_2=2\bmod4\).
This proof also applies to odd inputs whose distinct prime divisors
are all above three and which are not proper prime powers.

For any two positions with nonzero separation at most \(2^{40}\),
the four joint counts are determined by \(N,U_1,U_2\), since the
separation is a unit. Modulo 256 those three values are
\(1,0,(-1)^{\omega(N)}\), with \(\omega\) counting distinct prime
divisors. All odd values of \(\omega\) give the same pair counts.
The third position removes this ambiguity. The analogous comparison
modulo four already occurs at \(13\) and
\(1047553=13\cdot61\cdot1321\), where \(U_0,U_1,U_2\) agree and
\(U_3\) is respectively two and zero.

## An exact aggregate with quadratic weights

For a divisor \(m>1\) of M define
\[
 H=N-\frac1m\sum_{d=1}^m(m+1-d)\gamma_d
   =\frac{(m+1)U_1-U_{m+1}}m .
\]
To see the equality, a gap d contributes \(d-1\) starts to \(U_1\)
and \(\max(0,d-m-1)\) starts to \(U_{m+1}\). Summing the gap lengths
gives N. At a composite, both run counts in the numerator are
multiples of \(m^2\) since each local factor is divisible by m.
Consequently H is an integer divisible by m. At a prime H equals N.

For arbitrary integer weights \(w_i\), indexed by survivor, this gives
\[
 \sum_i w_i (H_i N_i^{-1})^2
       =\sum_{i:\ N_i\ \mathrm{prime}} w_i\pmod{m^2}.
\]
One can take \(m=M\) and weights one for the exact count. Weights
equal to the position index then locate a singleton. These formulas
use no assumption on the number or distribution of primes.

## Sparsity and scale

Let \(B=2^{40}\). For the current mask, the number of distinct prime
divisors is at most \(J=8447652\) because every prime divisor exceeds
B and \(\log_2 N<337906080\). Distinct prime divisors are spaced
at least M apart. Thus
\[
 \sum_{p\mid N}\frac1p
 \le \frac1B+\frac1M\log(1+M(J-1)/B).
\]
For a gap of length \(d\le M\), two different primes must divide
its endpoints. Each ordered pair \(p,r\) covers \(N/(pr)\) possible
starts. The union bound gives
\[
 \gamma_d/N\le \left(\sum_{p\mid N}1/p\right)^2
   <2.456\cdot10^{-12},\qquad
 \sum_{d=1}^M\gamma_d/N<4.126\cdot10^{-6}.
\]
For example even a billion uniformly drawn centers on a survivor
have less than 0.246% probability of seeing a gap of length two.
This limit applies to observing the triples directly.

For a squarefree product of exactly two primes the count is exactly
two on the cycle. There is just one toggle on the half-cycle, and it
requires \(a^2-1\ge N\) since the two endpoints together are divisible
by N. No initial segment below \(2^{166121459}\) can contain that
toggle at the full size. This is conditional on the stated factor
structure. A method that jumps to the contributing positions could
bypass the scan length.

## Reduced checks

Use \(X=2^k c\) for \(2\le k\le10\), positive odd \(c<65\),
\(c^2+c<2^k,\ X\le1024,\ X\ne2\bmod3\). Each prime divisor equals
one modulo six. The same exclusion of proper prime powers holds.
Both the half-cycle rule and the quadratic aggregate with \(m=6\)
were checked by scanning 2,535,961 positions. The 13 numbers include
\(36673=7\cdot13^2\cdot31\). Direct FLINT primality and independent
run counts from the small factorizations gave the same results.
The prime positions are 1, 2, 8 and 9 in the replay order, giving
weighted sum 20.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignlocate.py
~~~
