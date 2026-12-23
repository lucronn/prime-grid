# Reading a prime signal after one diffusion step

The arithmetic calculation below ruled out **593 more 100-million-digit
candidates**. The new list has 55,922,148 proven composites and
11,186,716 unresolved candidates. All 593 exclusions came from
verified trial divisors. A second implementation recovered the same
indices and factors. [Replay and updated mask](proth_cm58wrapkernel.py)

On this list a reverse diffusion sampler saves 17.31% of proposals
on average. It takes 3.64 times the CPU time of drawing indices and
checking the existing mask in the measured implementation. The two
methods give exactly the same prime odds per accepted candidate.

## Multiplication diffusion

Fix an odd integer \(n>1\). Let \(g_x=\gcd(x,n)\). Multiplying a
residue \(x\) by a fresh uniform residue gives transition probabilities
\[
 B_{xy}=\frac{g_x}{n}[g_x\mid y].
\]
The matrix has one distinct row per divisor \(g_x\) of \(n\).
Grouping by these divisors in increasing order gives an upper
triangular transition matrix. The chance of staying in a given
class is \(\varphi(d)/d\) for \(d=n/g_x\). Its diagonal is
positive, hence the rank of \(B\) equals the number of divisors
of \(n\). All nonzero eigenvalues come from this restriction since
the image is constant on each class. Thus at integer \(t\ge1\)
\[
 \operatorname{Tr}B^t=\sum_{d\mid n}(\varphi(d)/d)^t
       =\prod_{p^a\parallel n}(1+a(1-1/p)^t).
\]

A one-step measurement avoids estimating a long walk. Write
\(e_n(u)=\exp(2\pi i u/n)\), \(F_{xy}=e_n(xy)/\sqrt n\) and
\(K_{xy}=[xy=0\bmod n]/\sqrt n\). Summing the character over the
\(g_x\) multiples of \(n/g_x\) shows \(KF=B\). Take
\[
 v_y=e_n(y^2)-e_n(y),\qquad
 u=Kv=BF^*v,\qquad R(n)=\sum_{x=1}^{n-1}|u_x|^2 .
\]
For \(g_x=1\) the only allowed \(y\) is zero, so \(u_x=0\).
For \(g=g_x>1\) write \(y=jn/g\). The linear part sums to zero
and the quadratic part gives
\[
 \boxed{\quad n|u_x|^2=
   \left|\sum_{j\bmod g}e_g((n/g)j^2)\right|^2
   =g\gcd(g,n/g).\quad}
\]
In the square of the modulus, substitute the difference and sum
of the two indices. This is invertible for odd \(g\).
Character orthogonality proves the last equality. In particular
\(|u_0|^2=1\) on every input.

Collecting the other terms by \(d=n/g\) yields
\[
 R(n)=\sum_{\substack{d\mid n\\1<d<n}}
          \frac{\varphi(d)}{d}\gcd(d,n/d).
\]
This vanishes on primes. On a composite with two distinct
prime factors \(p,q\), those two divisors alone give
\(R(n)\ge2-1/p-1/q\). For \(n=p^a,\ a\ge2\) the term
at \(d=p\) is \(p-1\). Thus \(R\ge4/3\) for every odd composite
and \(R>1.999999997\) for composites in the new pool. The
repeated-factor term matters. The separate [quadratic sum](proth_cm58wrapkernelgauss.md)
uses phases in both coordinates and has a different prime threshold.

## The cost of reading the signal

Every nonzero coordinate away from zero supplies a proper factor
by a single GCD. Sampling \(x\) with probability
\(|u_x|^2/(1+R)\) would factor an odd composite with probability
at least \(4/7\) in one draw. This requires sampling from the
output distribution. Evaluating an individual coordinate is
cheap but locating the nonzero coordinates is the original
factor search. A related [endpoint sampler](proth_cm58wrapfastwalk.md)
can skip arbitrary numbers of multiplication steps given the factors.

The same signal permits an exact group readout. Use the
[integer weights and Newton decoder](proth_cm58wrapgate.md)
with 24 count bits and twelve 30-bit fields. Each weight is
less than \(2^{384}\). For any subset of the current list, form
\[
                 J=\sum_i \frac{w_i}{1+2^{412}R(n_i)} .
\]
The difference from the sum of the prime weights lies in
\([0,2^{24+384-412})=[0,1/16)\). Computing \(J\) to absolute
error at most \(1/4\) and rounding gives the exact prime count
in the low 24 bits, plus all indices for a count of at most
twelve. An affordable evaluation of this aggregate remains open.

For a direct sampling bound take \(N=11186716\), \(H=948967414\),
\(M=332192807\). The live integers
\(n_i=1+29(3073+6i)^2 2^M\), \(0\le i<2^{26}\), are pairwise
coprime. Indeed a shared prime above \(H\) would have to divide
the difference or sum of two distinct multipliers, each smaller
in magnitude than \(H\). Let \(q_i\) be the chance that a uniform
\(x\) from \(1,\ldots,n_i-1\) has positive mass. By the union bound
\(q_i\le\sum_{p\mid n_i}1/p\). In the band \((L,2L]\) with
\(L=H2^j\), the product of its primes divides
\(\binom{2L}{L}<2^{2L}\). Each prime costs at least \(29+j\)
bits and contributes at most \(1/L\). For the tail charge at
most \(N(M+63)\) bits for the product of all live integers.
Consequently
\[
 \sum_i q_i\le W=
 \sum_{j=0}^{19}\frac2{29+j}+
 \frac{N(M+63)}{49H2^{20}}<1.139469 .
\]

Allow any adaptive choice of label and any stopping time, charging
one probe for each fresh uniform row tested. Credit the first
success on label \(i\) by \(1/q_i\), with zero credit if \(q_i=0\).
Each probe earns at most one unit of credit in conditional
expectation. To exclude \(h\) distinct labels the realized credit
must reach \(h^2/W\) by Cauchy–Schwarz. A 50% chance of reducing
the whole list to twelve by this rule therefore costs at least
\((N-12)^2/(2W)>5.49\cdot10^{13}\) probes in expectation.
If each draw reads a fresh full-width residue at 320 GB/s, that
traffic alone exceeds 225 years. This bound concerns uniform
individual probes and the task of clearing the list. It allows
other approaches, including sparse arithmetic and a ranking that
finds a prime without clearing the list.

## Full-size check of the sparse calculation

Start with the [previous mask](proth_cm58wraprange.md), sieved
through \(H_0=947918838\). Evaluate all nonzero rows with
\(H_0<x\le H=H_0+2^{20}\) on that mask. Such an \(x\) must
itself be prime since \(x<2H_0\). For each prime \(p\) in
the interval solve
\[
           s^2=-(29\cdot2^M)^{-1}\pmod p,\qquad s=3073+6i .
\]
At most one label is possible per prime. Retain only live indices,
then independently compute \(n_i\bmod p^2\) before any removals.
This amounts to an ordinary sieve by trial factors. The unnormalized
mass \(n_i|u_p|^2\) is \(p\) at each hit because all 593 have
\(p^2\nmid n_i\).

| Quantity | Result |
|---|---:|
| Primes in interval | 50,713 |
| Primes with roots | 25,437 |
| Incidences before checking the previous mask | 3,546 |
| Distinct new composites | 593 |
| Sum of unnormalized masses | 562,428,039,967 |
| First index in order and divisor | 129,368 and 948,403,073 |
| Last index in order and divisor | 67,027,701 and 948,458,551 |

The replay uses a segmented Eratosthenes sieve and FLINT modular
square roots. A separate run used a 30,030 wheel, deterministic
Miller–Rabin bases 2, 7 and 61 in this range, quadratic reciprocity
and Tonelli–Shanks on \(-58\), scaling the roots by
\((58\cdot2^{(M-1)/2})^{-1}\). Both runs produced these SHA-256
digests for sorted pairs of little-endian unsigned 32-bit
(index, divisor) and the new byte-per-index mask respectively.

~~~text
aa2e6279ec752abc0f5eca77e7ae914cd9bfd1a6675f56ffde186605912e19c4
ca950ee0e59c5494797e99f5399a071421068958d5c37056f6a5183ff7448d89
~~~

## Timings and search estimate

Direct complex matrix multiplication checked 5,114 coordinates,
68 ranks and 204 traces on odd moduli through 127 and five larger
controls. The smallest positive squared norm was \(22/15\).
On 73 Proth inputs below 25,001 with binary exponents 3 through 13
and residue 17 modulo 24, the exact norm, divisor formula,
base-three Proth test and FLINT agreed on all 29 primes and 44
composites. The decoder recovered the prime indices in all seven
batches. Median time for all 73 decisions was 30.166 ms for the
norm, 0.109 ms for stopping at the first odd nonunit through the
square root, and 0.022 ms for Proth. These timings describe the
small controls.

The [reverse diffusion sampler](proth_cm58wrapcondition.md)
was rerun on the updated byte mask. Each method samples with
replacement. The table shows the median CPU time per 2,048
accepted draws across three runs. Setup for the common four-prime
rectangle took a further 0.109 ms.

| Method | Expected proposals per acceptance | Median CPU ms |
|---|---:|---:|
| Draw raw index, check mask | 5.99898 | 4.752 |
| Direct residue wheel | 4.96081 | 7.595 |
| Reverse diffusion | 4.96081 | 17.302 |

Each live index has the same number of generating paths, so every
accepted draw is uniform. The [earlier learned diffusion ranking](proth_cm58wraptorus.md)
had 501 hits against 474 paired controls on smaller numbers, with
a one-sided exact probability of 0.19134 under the null.

Using the previous independent model with mean 1.78825,
2,300,000 seconds per T4 test, one replay and 1,000 setup
seconds, the new estimate for 50% is **4,336,106 trials**,
down 230, or **316,243 T4-years**. At twelve independent
equal-quality attempts, the required factor in prime odds is
approximately 371,982. A selected prime would still require the
full proof and independent verification.

The full replay took 1.990 internal CPU seconds, 2.67 seconds
elapsed and 213,827,584 peak resident bytes. The new interval
accounted for 0.444 CPU seconds. The independent verification,
development runs and other experiments were additional. All
computations used low-priority CPU threads with no GPU or Colab.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapkernel.py --mask
~~~

