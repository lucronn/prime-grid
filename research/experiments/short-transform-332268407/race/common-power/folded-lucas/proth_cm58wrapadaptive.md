# Adaptive observations of a randomized pooled Proth power

A predictor can choose its next projection from earlier answers,
switch moduli and combine observations across several squarings.
For the hidden-input experiment below, even an optimal predictor
of the next quotient's parity has essentially a fair coin's
success probability at the stated budgets. This includes diffusion
models using these observations. The restriction concerns recovering
a residue of a randomized intermediate state. The actual fixed
seed, richer observations and direct evaluation of the final GCD
remain open. In fact the final GCD is constant in this experiment.
[Replay](proth_cm58wrapadaptive.py)

## Experiment

Use the [pooled construction](proth_cm58wrappooled.md) on the
[11,187,444 survivors](proth_cm58wraptorus.md) with \(M=332192807\),
\(s_i=3073+6i\), \(k_i=29s_i^2\) and \(n_i=1+k_i2^M\).
Write \(H=GB\) for the product of the labels, with the prime
labels in \(G\) and composite labels in \(B\). The sieve ensures
pairwise coprimality. Fix \(0\le a<G\) matching \(3^{k_i}\)
modulo each prime label, with \(a=0\) when \(G=1\).

Let \(x=a+Gy\) for uniform \(0\le y<B\), optionally conditioned
on \(\gcd(x,B)=1\) as specified below. Put
\(X_j=[x^{2^j}]_H\), using least nonnegative residues.
The composite coordinates alone vary. Every choice preserves
\[
                   \gcd(H,1+X_{M-1})=G .
\]
At a prime label this follows from Euler's criterion and
\(n_i\equiv17\bmod24\). If a prime \(p\) of a composite
label divided \(1+X_{M-1}\), the order of \(x\bmod p\)
would be \(2^M\). Thus both \(p\) and \(n_i/p\) would be
one modulo \(2^M\), impossible since \(n_i<2^{2M}\).
This definition of the distribution may use the unknown prime
set. It serves as a test of hidden-state propagation.

## Bound

Allow at most \(2^b\) distinct leaf transcripts. Each is an
intersection of at most \(m\) observations. One observation
constrains
\[
             [v X_j+w]_H,\qquad 0\le j<t,
\]
to an interval and one residue modulo \(d\) with \(\gcd(d,H)=1\).
The parameters, including \(j\), may depend on preceding answers.
This includes high and low bits, digits at varying coprime bases,
and leading bits of \(\lfloor X_j^2/H\rfloor\) since this
quotient is monotone in \(X_j\). Charge for fully refined
transcripts when an observation denotes a union of cells.

Choose a target modulus \(L\ge2\), coprime to \(H\), and predict
\(X_t\bmod L\), both as functions of the transcript. With
\(\sigma_{-\alpha}(B)=\sum_{d\mid B}d^{-\alpha}\), success is at most
\[
 \mathbb E[1/L]+1/B+
 2^b(1+\ln B)^{m+1}\sigma_{-(1-\eta)}(B)B^{-\eta}.
\]

| Target | Law of \(x\bmod B\) | Hypothesis | \(\eta\) |
|---|---|---|---:|
| \(t=1\) | Uniform | Odd \(B>1\) | \(1/2\) |
| \(t=12\) | Uniform among units | All prime factors of \(B>1\) exceed \(2^{28}\) | \(1/50\) |

Fixing independent random coins and averaging gives the same
bound for randomized strategies. Conditioning on a transcript
that reveals \(X_{t-1}\bmod L\), a guess for the quotient
\(Q=\lfloor X_{t-1}^2/H\rfloor\bmod L\) corresponds bijectively to
a guess for \(X_t\bmod L\), since \(X_t=X_{t-1}^2-HQ\bmod L\).
Otherwise refine each leaf by the previous residue, adding one
observation and at most \(L\) subleaves there. In particular
parity costs one extra bit. Earlier quotient residues can likewise
be obtained from pairs of adjacent state residues, charging for
the refined observations.

## Fourier proof

For a constraint at time \(j\) let
\(r_0=[v a^{2^j}+w]_G\). Then
\[
 [vX_j+w]_H=r_0+G[G^{-1}(v x^{2^j}+w-r_0)]_B.
\]
The condition becomes membership in one arithmetic progression
of step \(d\) inside \([0,B)\) for the bracketed coordinate.
The same reduction applies to the target, using \(v=1,w=0\)
and step \(L\).

Write \(e_B(z)=\exp(2\pi\mathrm{i}z/B)\). A progression indicator
has normalized Fourier coefficient at nonzero \(h\) of magnitude
at most \(1/(2\|dh\|_B)\) by geometric summation, where
\(\|\cdot\|_B\) is distance to the nearest multiple of \(B\).
Since the step permutes residues, the absolute sum off zero is
at most \(\sum_{r=1}^{(B-1)/2}1/r\le\ln B\), integrating the
convex reciprocal over unit intervals centered at the integers.
Including the constant term costs at most \(1+\ln B\).
For any \(g\mid B\) the sum on nonzero multiples of \(g\) costs
at most \(\ln(B/g)/g\) by the same argument.

Keep the target's constant Fourier term times the **actual**
leaf probability. That coefficient is at most \(1/L+1/B\).
For each nonzero target frequency \(h\), expansion of all the
observations leaves complete means of
\[
             e_B\left(\sum_{j=0}^t c_j x^{2^j}\right),
             \qquad c_t=hG^{-1}\bmod B,
\]
up to a constant phase. The mean has magnitude at most
\((B/\gcd(h,B))^{-\eta}\) as proved below. For the target
indicator \(T\),
\[
 \sum_{h\ne0}|\widehat T(h)|\gcd(h,B)^\eta
 \le\sum_{g\mid B}g^\eta\sum_{h\ne0,\ g\mid h}|\widehat T(h)|
 \le(1+\ln B)\sigma_{-(1-\eta)}(B).
\]
Multiplying by the observation norms and summing the errors
over leaves gives the bound.

### Complete means

For one step, square the magnitude of the mean and difference
the quadratic polynomial at shift \(u\). The average in \(x\)
vanishes unless \(2c_1u=0\bmod B\). These shifts have fraction
\(\gcd(h,B)/B\), giving the desired square root.

For twelve steps use the [local cancellation argument](proth_cm58prefix.md)
with powers \(1,2,\ldots,2^{12}\) restricted to powers of two.
Divide the modulus and all coefficients by their joint GCD.
The remaining conductor is at least \(B/\gcd(h,B)\), and
reduction of uniform units has equal fibers. By CRT it suffices
to bound the local mean at each exact prime power \(p^e\) of
the conductor by \(p^{-e/50}\). The local polynomial \(F\)
has a unit coefficient, absorbing the unit CRT multiplier.

* For \(e=1\) the additive polynomial Weil bound, removing the
  zero input, gives \(4096\sqrt p/(p-1)\le p^{-1/50}\).
  The polynomial has degree at most \(4096<p\) and is nonconstant
  modulo \(p\). The ratio decreases with \(p\), and the replay
  checks the comparison at \(2^{28}\).
* For \(e\ge2\), set \(f=\lfloor e/2\rfloor\). Average over
  shifts \(p^{e-f}z\) with \(z\bmod p^f\). Terms beyond linear
  vanish modulo \(p^e\), so the inner mean vanishes unless
  \(F'(x)=0\bmod p^f\).
* A unit root \(\alpha\) of \(F'\bmod p\) has multiplicity
  \(d\le12\). For the at most thirteen surviving monomials,
  the first corresponding Taylor coefficients at \(\alpha\)
  give a nonsingular matrix. Scaling out powers of \(\alpha\)
  and factorials reduces the determinant to Vandermonde on the
  distinct exponents \(2^j-1\le4095<p\).
* Put \(r=\lceil f/12\rceil\). At most \(d\) classes modulo
  \(p^r\) above \(\alpha\) can contain solutions. Otherwise
  choose \(d+1\) such solutions \(x_i\) in distinct classes.
  Their order-\(d\) divided difference of \(F'\) is
  \[
       \sum_i F'(x_i)\big/\prod_{j\ne i}(x_i-x_j).
  \]
  Each term vanishes modulo \(p\), since its denominator has
  valuation at most \(d(r-1)<f\). The divided difference of
  an integral polynomial is an integral polynomial in the nodes.
  Setting all nodes equal to \(\alpha\bmod p\) gives the
  nonzero degree-\(d\) Taylor coefficient, a contradiction.
* Summing multiplicities gives at most 4095 classes. Their
  fraction among units is bounded by
  \(4095p^{-r}/(1-1/p)\le p^{-r/2}\le p^{-e/50}\), since
  \(e\le24r+1\le25r\). The first comparison is weakest at
  \(r=1,p=2^{28}\).

## Prize-scale numbers

Conditionally on at most twelve prime labels in this frozen set,
\[
  3716384752449720<\log_2 B<3716389130324280.
\]
These follow from exponents \(M+28\) and \(M+63\) bounding
each label's binary logarithm. All prime factors exceed \(2^{29}\),
so the number \(w\) of distinct factors is at most
\((\log_2 B)/29\). Summing over distinct integers gives
\(\sum_{p\mid B}p^{-1/2}\le2\sqrt w\), hence
\[
 \log_2\sigma_{-1/2}(B)
 \le\frac{2\sqrt w}{(1-2^{-14})\ln 2}<33000000.
\]
This also bounds the smaller \(\sigma_{-49/50}(B)\).
Use \(\log_2(1+\ln B)<52\) and allow 100,000 observations,
plus one more observation and bit to translate quotient parity.

| Target quotient | Transcript budget, decimal TB | Negative error exponent before \(1/B\) | Excess over \(1/2\) including \(1/B\) |
|---|---:|---:|---:|
| First | 232.274 | 338,024,755 | Below \(2^{-338000000}\) |
| Twelfth | 9 | 2,327,656,848,889 | Below \(2^{-2327000000000}\) |

Transcript budget means the base-two logarithm of the maximum
number of leaves, expressed in bytes. General memory requirements,
runtime and prime-selection probabilities lie outside this bound.

## Checks

At \(M=13\), use \(s=13\) and \(s=1\), giving prime
\(G=40148993\) and \(B=237569=353\cdot673\).
Enumerate every seed and check the final GCD. Observe initial
parity, the upper-half bit of an adaptively scaled and shifted
state, and the previous residue modulo 3 or 5 chosen from the
first two bits. The middle observation uses time zero for the
first step and time five or eight by initial parity for the twelfth.
Choose the most common quotient residue in each of 16 leaves.

| Target | Inputs | Optimal hits | Reference \(\sum 1/L\) | Excess probability |
|---|---:|---:|---:|---:|
| First | 237,569 | 64,257 | 63,351.6667 | 0.00381082 |
| Twelfth, units | 236,544 | 86,438 | 63,713.0667 | 0.09607064 |

The small factors fall below the twelve-step hypothesis. At
\(M=395\) use prime index 54 and the eight known semiprimes
from the [gate control](proth_cm58wrapgate.py). Here \(B\)
has 3,642 bits and sixteen distinct prime factors above \(2^{28}\).
With three observations and sixteen leaves the analytic error
before \(1/B\) is below \(2^{-19}\), using \(1+\ln B<2^{12}\)
and \(\sigma_{-49/50}(B)<2\). All 64 simulated unit seeds
preserved the prime GCD and passed the quotient correction check.
The simulations check arithmetic. Resolving that small statistical
excess requires far more samples.

The replay took 1.400 internal CPU seconds, 1.69 seconds elapsed
and 32,456,704 peak resident bytes on one low-priority thread.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_cm58wrapadaptive.py
~~~
