# Diffusion and Euler controls for the first logarithmic comparison

The [logarithmic search](proth_cm58wraplogtrace.md) starts by comparing
two progressions. I tested two ways to reduce the noise from small
primes. Exact subtraction of known Euler factors helped on all four
small problems. With those controls in place, both forms of diffusion
increased the error on the three larger problems, at equal character
budgets. The limiting estimate for one of the walks gave 134 correct
signs in 256 possible starting blocks at exponent 17.

At exponent 332,192,807 the bound below caps the chance of reading the
correct sign of a nonzero first comparison at **53.4%** for specific
randomly translated averages, even granting the controls for free.
This covers diffusion on nested subgroups. It assumes uniform random
starting characters and a fixed linear filter. It leaves deterministic
evaluation of the logarithmic sum and adaptive methods open.

## Reduced experiments

Each estimate gets 512 character readings. The first two columns of
errors use independent draws with replacement, first raw and then
with all Euler factors for primes up to B subtracted. The remaining
three use those controls and a random translate of the same 512
characters. The errors are root mean square over the entire distribution
of the estimator, in units of the scaled comparison.

| m | B | True split | Raw | Controlled | Lazy walk | Nested heat | Full block | Correct full blocks |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 11 | 2,047 | 0.00210331 | 6,075 | 0.284 | 0.0312 | 0.171 | 0.0135 | 2 / 4 |
| 13 | 8,191 | −0.01950732 | 97,199 | 0.524 | 0.637 | 0.659 | 0.484 | 10 / 16 |
| 15 | 16,384 | 0.20596331 | 1,555,184 | 2.890 | 4.171 | 3.906 | 3.518 | 30 / 64 |
| 17 | 16,384 | 0.00022129 | 24,882,950 | 46.521 | 66.217 | 61.016 | 55.158 | 134 / 256 |

Write \(P_j\) for averaging all characters modulo \(3\cdot2^j\)
by multiplication into the starting character. The block is \(P_9\).
After \(P_2\) there are 128 cyclic positions in this block. The lazy
walk takes 1,024 steps there, with probabilities \(1/4,1/2,1/4\)
for the two neighbors and center respectively. The printed lazy result
uses Fourier multipliers and agrees with literal stepping on a test
coset. The nested heat kernel uses \(P_2\) followed by the product
of \((I+P_j)/2\) for j from 3 to 9. Each factor is exactly
\(\exp[-(\log 2)(I-P_j)]\) because \(P_j^2=P_j\).

The [replay](proth_cm58wraplogstrata.py) computes the small distributions
by FFT. It includes controlled prime powers through \(2^{64}\), leaving
an absolute error below \(2^{-64}\) before scaling and rounding.
For \(B<2^m\) the exact mean removed is zero. A contributing power
would have odd exponent and base 1 modulo \(2^m\). An independent
FLINT prime sum over multipliers below 60,000 checks the signs with
an omitted tail bounded by \(1/60000^2+1/(3\cdot60000)\). The
recorded run used one low-priority thread, 0.126 internal CPU seconds,
0.66 seconds elapsed and 106,168,320 peak resident bytes.

## Filters and guarantees at the target

Let \(M=332192807,\ Q=2^M,\ u=1+2Q,\ D=3Q\).
A draw is a uniform character \(\psi\bmod 2D\) with
\(\psi(1+D)=-1\). Allow a fixed probability distribution on characters
\(\eta\bmod D\). Its response to a unit n is
\(A(n)=\mathbb E_\eta\eta(n/u)\), with division in the unit group.
Average the logarithmic observation over that distribution exactly.
After taking out the Euler factors for \(p\le B\) and restoring their
true means, the random part of a draw is
\[
 \Re\sum_{p>\max(3,B),\ a\ge1}
       \frac{A(p^a)\psi(p^a/u)}{a p^{2a}} .
\]
The restored estimator has mean \(\mu\), the true signed comparison
divided by \(Q^2\), with \(|\mu|<Q^{-2}\).

Assume \(0\le B\le2^{80}\) and some prime
\(\max(3,B)<p<2^{85}\) has \(|A(p)|\ge1/32\). A specific witness is
\[
 p_* = 1+22\cdot2^{80}=26596368031521841843535873 .
\]
The replay verifies primality by base-three Proth and FLINT. Every
character of order dividing \(2^{79}\) takes value one on \(p_*/u\).
The ratio is 1 modulo 3 and 1 modulo \(2^{81}\). On units congruent
to 1 modulo 4, powers of 5 generate the group and
\(v_2(5^{2^j}-1)=j+2\), so the ratio is a \(2^{79}\)-th power.
Any sequence of diffusion steps whose shifts have this order bound
therefore preserves the witness with response one.

* For all such B and filters, reaching root mean square error
  \(2^{-114}\) on the scaled split by averaging t independent draws
  requires **\(t>2^{1328771102}\)**.
* For \(1\le t\le2^{1328770840}\) the sign success probability,
  counting ties favorably, is **below 0.534** if \(B\ge2^{67}\).
  The same bound holds for smaller B when the filter is a mixture of
  uniform subgroup averages, every subgroup contains the mod-3 sign
  character, and every surviving uncontrolled prime exceeds 32.
  For example this includes any mixture of \(P_j\) for
  \(5\le j\le81\) even with \(B=0\). It includes nested heat kernels
  with \(2\le j\le81\) after \(P_2\) when \(B\ge32\).

The sample counts concern independent translates of a fixed filter.
A complete sum over the \(Q\) distinct starting characters without
replacement is already exact. The sign bound concerns the first
comparison alone. It does not give the probability of finding a prime
in either branch.

## Proof

Set \(T=2^{134}\). Terms at distinct integers \(1<n\le2^{\lfloor M/3\rfloor}\)
have zero means and pairwise orthogonal real parts under the random
translate. Indeed the character average vanishes unless its argument
is 1 modulo D. Equal frequencies require \(n=m\bmod Q\) and inverse
frequencies require \(nm=1\bmod Q\), which rules out all cross terms
and the inverse diagonal on this interval. Each real part of a
unit phase has variance \(1/2\). Thus the prime terms through T alone
have standard deviation
\[
 \sigma=\left(\tfrac12\sum_{\max(3,B)<p\le T}
          |A(p)|^2 p^{-4}\right)^{1/2}>2^{-176}
\]
by the witness assumption. The centered terms above T have norm in
mean square, taking the square root, at most
\[
 \left(\tfrac12\sum_{n>T}n^{-4}\right)^{1/2}
     + 2^{-\lfloor M/3\rfloor}
 \le (6T^3)^{-1/2}+2^{-\lfloor M/3\rfloor}<2^{-201}.
\]
Here the last term bounds the absolute tail past the orthogonality
interval. Adding lower prime powers can only increase the squared
norm before this tail. Each draw therefore has standard deviation
above \(2^{-177}\). The scaled sample mean has root mean square
error above \(2^{2M-177}/\sqrt t\), giving the first claim.

For the sign result, the extra conditions control the powers through T.
When \(B\ge2^{67}\), none occur. For the subgroup mixtures above,
only odd powers survive because \(u=2\bmod 3\). For odd a,
\(u^a=u\bmod D\) and an odd power of a root of unity of
2-power order is one only if the root is one. Thus
\(A(p^a)=A(p)\) for each odd a. Orthogonality bounds the standard
deviation of the remaining powers through T relative to \(\sigma\)
by \(32^{-4}/(3\sqrt{1-32^{-8}})\), using the geometric series
over odd \(a\ge3\). Including the centered upper tail, the total
relative standard deviation is below \(2^{-20}\).

Normalize the sum of the t draws by \(\sigma\sqrt t\).
The normalized true mean has magnitude below
\(2^{-2M+176}\sqrt t\le2^{-18}<0.00001\). Let X denote the normalized
sum of just the prime terms through T. Except on a set of probability
at most \(2^{-40}/0.00009^2\), Chebyshev's inequality bounds the
difference between the normalized restored sum and X by 0.0001.

### Matching the prime moments

The first \(d=2470000\) moments of X coincide with those of
\(W=\sum_i a_i\cos\theta_i\), where all angles are independent and
uniform, the coefficients are the normalized prime amplitudes repeated
over the t draws, and \(\sum_i a_i^2=2\). In a moment expansion for
one draw, two products of primes must agree modulo Q because
\(u=1\bmod Q\). Each product is at most \(T^d<Q\). Unique
factorization makes their prime multiplicities identical, including
the counts of u factors in the denominators. Exactly the same
terms survive with the independent angles. Independence across
draws gives the joint claim.

For an independent cosine the moment generating series is
\(\sum_{k\ge0}(a_i^2 z^2/4)^k/(k!)^2\), bounded coefficientwise by
\(\exp(a_i^2 z^2/4)\). Their product is bounded coefficientwise by
\(\exp(z^2/2)\). Taylor expansion through degree \(d-1\) with
the matched even d-th moment bounding the remainders gives
\[
 |\phi_X(v)-\phi_W(v)|\le
   2\frac{(v^2/2)^{d/2}}{(d/2)!}
   \le 2(ev^2/d)^{d/2}.
\]
Convolve both variables with independent centered normal noise of
standard deviation \(\tau=0.0035\). By Fourier inversion the difference
of their cumulative probabilities at any point is at most
\[
 \frac{2(e C^2/d)^{d/2}}{\pi d}+\frac{e^{-g}}{\pi g},
 \qquad C=930,\quad g=(\tau C)^2/2.
\]
This integrates the characteristic function difference times
\(e^{-\tau^2 v^2/2}/(\pi v)\) for positive v, using the bound 2
above C. The two errors together are below 0.000301.

### Concentration near zero

Write Z for an independent standard normal, \(h=0.00875\) and
\(r=h+0.0001\). By symmetry, the upper probability for
\(W+\tau Z\ge-r\) is one half plus half the probability of the
interval \([-r,r]\).

If any \(a_i\ge1\), conditioning on all the other variables gives
a shifted arcsine law. An interval of length \(2r\) gets maximum
mass at an endpoint of the support, so the excess over one half
is at most \(\arcsin(\sqrt r)/\pi<0.0300\).

Otherwise use \(|J_0(x)|\le(1+x^2)^{-1/4}\) for the characteristic
function of a uniform cosine. For \(0\le x\le6/5\), the alternating
series gives \(0<J_0(x)\le1-z+z^2/4\le e^{-z}\) with \(z=x^2/4\).
For \(x\ge6/5\), put \(y=\sqrt{x}J_0(x)\). Its differential equation
is \(y''=-(1+1/(4x^2))y\), hence
\(y'^2+(1+1/(4x^2))y^2\) is decreasing. At one it is below
0.74 by the interval check in the replay. Thus
\(|J_0(x)|^2\le0.74/x\le1/\sqrt{1+x^2}\) in this range.
Concavity of \(\log(1+s v^2)\) in s and \(\sum_i a_i^2=2\)
give \(|\phi_W(v)|\le(1+v^2)^{-1/2}\). Integrating this with the
Gaussian factor over \([0,1],[1,1/\tau],[1/\tau,\infty)\) bounds the
density by \((1-\log\tau+e^{-1/2})/\pi\). The excess probability is
at most r times this bound, below 0.0205.

Finally,
\[
 \Pr(X\ge-0.0001)\Phi(h/\tau)
   \le\Pr(X+\tau Z\ge-r)
\]
by independence, where \(\Phi\) is the standard normal distribution
function. The same inequalities apply to \(-X\). Adding the
Chebyshev error, the replay obtains an upper bound of 0.53371563
rounded up, using interval arithmetic.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogstrata.py
~~~
