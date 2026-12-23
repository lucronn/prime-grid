# Can a grid of known prime pairs produce a larger prime?

Even with free verified prime inputs and perfect selection among all 45
pairs of ten inputs, the probability of finding a prime in the grid below
is **less than 0.033643%**. A 50% chance needs at least **66,880 positions**
in a fixed menu. That gives a necessary pool size. A selector could test
fewer positions if it could identify a prime in the pool cheaply.
[Interval calculations and reduced replay](grid_prime_extension_check.py)

## The grid and its certificate

Fix \(P=2^{136279841}-1,\ Y=2^{26},\ W=\prod_{p\le Y}p\) over primes,
\(D=49553701,\ T=2^D\). Draw each input \(x_i\) independently and uniformly
from the primes in \([T,2T)\), with replacement. Before the draws select a
menu of triples \(i<j,\ 1\le c\le Y\), all indices and coefficients integral.
At position \((i,j,c)\) form
\[
 N=1+cWPx_ix_j.
\]
All grid positions equal one modulo every prime through Y. W has 96,805,570
bits, giving \(10^{100000000}<2^{332192811}<N<2^{332192841}<P^3\).
The prime P is already certified. [GIMPS verification](https://www.mersenne.org/primes/?press=M136279841)

Write \(k=(N-1)/P\). A producer can supply \(u=z^k\bmod N\) for a uniform
\(1\le z<N\). Verify \(u^{2^{136279841}}=u\bmod N\) by 136,279,841 squarings
and require \(\gcd(N,u(u-1))=1\). Then u has order P at every prime
divisor of N. Apply the single-prime [discriminant check](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime)
to \(k,P\). This proves primality on acceptance. For prime N the chance
of missing with a uniform base is \(1/P\). The producer still has to
compute the power with k up to 195,913,000 bits.

## Joint count for a prime input and a prime output

Fix a position and condition on the other inputs. Write \(x=x_i\)
and \(g=cWPx_j\). For \(Z=2^{\lfloor D/2\rfloor-128}\), every prime \(p\le Z\)
dividing g lies in W. The two primes \(x,1+gx\) must both exceed Z. Thus
\(x(1+gx)\) must avoid zero modulo every prime \(p\le Z\), excluding \(t_p=1\)
residue when \(p\le Y\), and \(t_p=2\) otherwise.

Use [Selberg's upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
with \(\alpha(p)=t_p/p,\ h(p)=t_p/(p-t_p)\), extended multiplicatively
to squarefree integers. Write \(G=\sum_{d\le Z,\ d\text{ squarefree}}h(d)\).
Summing the square of the divisor weight over the T integer inputs gives
\[
 \#\{x\in[T,2T):x,1+gx\ \text{prime}\}
 \le T/G+Z^2(1+\log Z)^2 .
\]
Indeed, each pair \(d,e\) contributes at most
\(\prod_{p\mid [d,e]} t_p\le\tau(d)\tau(e)\) residue classes by CRT.
Each has counting error at most one, the weights have absolute value
at most one and \(\sum_{d\le Z}\tau(d)\le Z(1+\log Z)\).

The denominator admits the lower bound
\[
 G\ \ge\sum_{\substack{ab\le Z\\(b,W)=1}}\frac1{ab}
 \ \ge\frac{(\log Z)^2}{2C},\qquad C=W/\varphi(W).
\]
For the first inequality, group terms by the product of distinct primes
dividing \(ab\), drop the size constraint within a group and use
\((1-1/p)^{-t_p}-1\le h(p)\) for the nonempty local choices.
For the second, allowing b to contain primes of W increases the sum by
at most C, by removing the W-supported part of b. The unrestricted sum
dominates \(\int_1^Z \log(Z/t)\,dt/t\) by harmonic summation.

The input interval contains at least
\(T(1-0.15/\log^2 T)/\log(2T)\) primes by subtracting the bounds for
\(\theta(2T)\) and \(\theta(T)\). Both endpoints are composite.
[Dusart, Theorem 5.2](https://arxiv.org/pdf/1002.0442)
The [directed product](grid_order_new_theta36_screenyield.py) gives
\(C<32.09838475883\). Dividing the joint count by the prime input count
bounds the conditional probability by
\[
 \frac{\log(2T)}{1-0.15/\log^2 T}
 \left(\frac{2C}{(\log Z)^2}
       +\frac{Z^2(1+\log Z)^2}{T}\right)<7.47612\cdot10^{-6}.
\]
The union bound applies even when positions share inputs. For 731
positions the chance stays below 0.54651%. With one coefficient per pair,
366 inputs provide at most 66,795 positions, hence at least 367 inputs
are necessary for 50%. These bounds cover any ranking within the fixed
menu. They also apply to attempts with a fresh uniform input each time
if the other prime and coefficient are decided before that draw. An
individually chosen pair of published primes has no such sampling law.

## A general obstruction to guaranteed extensions

Take any fixed finite list of rational functions of finitely many prime
inputs with rational coefficients. There are arbitrarily large tuples of
distinct primes on which **none of the functions gives an integer prime
larger than every input**. This holds even if the inputs must each lie in
a prescribed reduced residue class modulo a fixed M. The selector may
inspect the whole tuple before choosing the formula.

Write each nonzero function in lowest terms \(f/g\) over integer
polynomials. If f is a monomial, every prime dividing an integer output
divides the constant coefficient of that monomial or is an input prime.
Take all inputs larger than the absolute values of these coefficients.

For every other f choose a variable t in which at least two exponents
occur. Specialize the other variables to nonzero integers so both
corresponding coefficients survive and the resulting univariate f and g
are coprime over the rationals. This is possible because they are coprime
over the rational function field in the remaining variables by Gauss's
lemma. Clearing a Bézout identity there gives a nonzero polynomial in the
remaining variables to preserve along with the two coefficients. A finite
product of nonzero polynomials cannot vanish everywhere on the integer
lattice.

Write the specialized \(f=t^e h(t)\) with \(h(0)\ne0\) and h nonconstant.
Infinitely many primes divide values of h. For any finite excluded set
of primes with product A, the integer
\(h(h(0)Am)/h(0)\) is one modulo A and unbounded in absolute value.
Choose a fresh prime \(\ell\) dividing a value of h, avoiding M,
\(h(0)\), the specialized nonzero constants, the specialized Bézout
constant and earlier choices. This supplies a tuple of unit residues
modulo \(\ell\) where f vanishes and g is nonzero.

Combine all residue requirements coordinate by coordinate by CRT. Dirichlet's
theorem supplies distinct primes in these classes above all chosen constants
and primes. At this tuple each integral value from a nonmonomial numerator
is divisible by its assigned smaller prime. Zero and undefined values
cannot supply the desired prime either. This proves the obstruction for
fixed menus, including bounded compositions with exact divisions. It leaves
open success at a specific tuple, growing menus and variable exponents.

## Reduced replay

With \(P=2^{19}-1,\ W=6,\ c=1\), choose 256 batches of ten primes from
\([2^{15},2^{16})\) using a fixed seed. On 11,520 positions the supplied
base-two witnesses and discriminant check agreed with FLINT primality
in every case. There were 885 accepted positions and six empty batches.
One empty batch had inputs 51,329, 35,363, 43,223, 51,151, 33,647, 52,583,
40,289, 52,181, 34,439 and 44,087. The toy experiment checks the proof
procedure. The full-size probability bound comes from the sieve above.

```sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_prime_extension_check.py
```

