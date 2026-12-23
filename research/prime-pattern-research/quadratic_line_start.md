# Generating the candidate from a real representation

## Protocol · 2026-12-18

Test a designed spacing law outside the
[uniform-spacing obstruction](quadratic_real_companion.md).
Use
\[
 K=2^{83048208},\quad A=2K^2-1,\quad
 D=2(K+1)^2-1,\quad r=K^2+(K+1)^2,\quad
 c=b-K,\quad d=r-c^2,\quad N=A^2-2d^2 .
\]
Take \(b\) in \([-K/4,-K/8)\) and require
\(v_2(d)=55365475\). The line supplies a
real witness cheaply. Investigate whether it
improves prime density or the proof budget.

1. Prove local root counts, including primes
   of \(AD\), and use both gcd filters
   \((A,d)=(D,c)=1\). Check roots by exhaustive
   reduction through 127 in every residue of
   \(K\). Check when a whole prime square is
   forced, including merged roots. Count the
   dyadic roots independently.
2. Sieve directly in \(b\). For each odd prime
   through \(2^{25}\) having any roots choose
   one admissible residue from zero through four.
   Use a segmented modular power, count all
   exceptions, check every forbidden residue
   needed to choose the new class, and bound
   the product width. No full-size product or
   power. Check both gcd losses, endpoint
   margins and distinctness. Verify the construction
   in full at small powers before pricing.
3. Compute the generic large-prime local product
   with the even characters modulo 16. Bound
   the finite product and tail independently
   of the unknown large prime factors of \(AD\).
   Use a small direct product as control. Compare
   equal-rate test counts and hardware prices to
   the one-direction and original laws at the
   same sieve depth and replay charges. Estimate
   the number of distinct integers supplied,
   the proof paths, sampling, rejection and any
   unpriced setup. Retire direct sampling if even
   the favorable local model misses a tenfold
   gain. Test any additional exact pretest from
   the supplied real witness against conventional
   gcd, order and residue information.

Use the shifted parameter \(c=b-K\) for the five
small residue choices. The zero choice gives
\(-D^2\) and can be shared at all ordinary primes.
For the character computation use the ratio to
the original singular factor and the Gauss log
formula for the even quartic character. Cross-check
by a partial character sum with a tail bound.
For the small integer controls use \(K=2^e\),
\(8\le e\le17\), \(h=e-6\), all \(b\) in the
declared interval, and a miniature wheel at 31.
Compare the exact ordinary and primitive filters,
the real generator, Jacobi symbols on every
retained value and both prime and composite labels.

## Parameter law and supply

For \(h=55365475,\ B=2^{25}\), take both classes
\[
 b=2^{h-1}\pm1\bmod2^h .
\]
These are exactly the residues with \(v_2(d)=h\)
because \(d=1-b^2\bmod 2^{h+1}\) and one of
\(b\pm1\) has valuation one. Before the odd
wheel this leaves \(2^{27682731}\) parameters.
The interval gives \(0<d<3K^2/4\) for this \(K\).
Thus \(2K^4<N<4K^4\), above the decimal threshold.
The label increases strictly in \(b\), and the
positive candidate decreases strictly.

The quartic has the useful identity
\[
 N=-D^2+4rc^2-2c^4 .
\]
At an odd prime \(p\) where two is nonsquare,
a root would require \(p\mid A,d\), impossible
since \(p\mid A\) itself implies two is square.
For split \(p\) write \(t^2=2\). Then
\[
 c^2=r\pm A/t=(\rho K+1)^2/\rho,\qquad
 \rho=2\pm t.
\]
The product of the two numerators before squaring
is \(D\). Both \(\rho\)'s are squares exactly at
\(p=\pm1\bmod16\), by splitting in the real
sixteenth cyclotomic field. Call these primes
fully split. The other two split classes are
7 and 9. Since \(D-A=2(2K+1)\) and
\(2A=-1\bmod 2K+1\), \(A,D\) are coprime.

| Odd prime | Fully split roots | Roots at 7 or 9 modulo 16 |
|---|---:|---:|
| \(p\nmid AD\) | 4 | 0 |
| \(p\mid A\) | 2 | 0 |
| \(p\mid D\) | 3 | 1 |

At \(p\mid A\) the two equations coincide with
nonzero right side. At \(p\mid D\) one right
side is zero, and \(p\) splits for two since
\(2(K+1)^2=1\bmod p\). The actual \(K\) is a
square, so \(\rho K=-1\bmod p\) makes \(\rho\)
a square just for \(p=1\bmod4\). Only classes
1 and 7 occur in \(D\). The derivative \(8cd\)
vanishes at the merged roots. In those cases
the original norm or the displayed quartic
forces \(p^2\mid N\). These identities also show
that over the rationals the four roots are a
single orbit. Each \((\rho K+1)/\sqrt\rho\)
recovers \(t\) by its square and then \(\sqrt\rho\).
The polynomial is irreducible for this fixed \(K\).

### Cheap wheel construction

The [segmented census](quadratic_line_start.py)
used all 2,063,688 odd primes through \(B\).
None divides \(A\). Exactly 515,861 have roots.
The only divisors of \(D\) in the wheel are
7 and 7,207. Choose \(c=1\) at those two primes
and \(c=0\) at every other prime with roots.
These values were checked by scalar modular
powers at the exceptions and the constant term
elsewhere. The product of the needed primes
costs at most 12,329,724 bits, summing bit lengths
in the sieve. For either dyadic class the combined
progression has at least \(2^{15353006}\) terms
by interval length and CRT. Constructing the
full product, the residue and the endpoints is
still charged at target size.

Draw uniformly from the union, weighting each class
by its exact integer length, and reject unless
\((A,d)=(D,c)=1\). At primes above \(B\), the
first gcd removes at most two classes, the second
one. The [order estimate](quadratic_dyadic_choice.md)
gives \(\sum_{p\mid A}1/p<0.00003714\).
Every prime of \(D\) splits for two, so the
[split secant estimate](quadratic_fold_sieve.md)
bounds the sum above the wheel by
\[
 0.058664890+(6643856-6283258)/2^{28}<0.0601 .
\]
There are at most \(\lfloor166096418/25\rfloor\)
such primes. Each residue contributes an endpoint
error below the reciprocal progression length.
Acceptance exceeds 0.939, giving over
**\(2^{15353006}\) distinct accepted candidates**
and fewer than 1.065 proposals per draw on average.
Reject previous indices to sample without replacement.
Even 5.2 million indices have negligible birthday
loss. A cap of 128 attempts per draw makes exhaustion
less than \(2^{-480}\) across that many trials.
Uniform integer rejection from a power of two can
use 256 attempts per proposal, for additional loss
below \(2^{-226}\). Distinct values need not be
pairwise coprime. Conditional on an actual finite
pool with \(P\) members and \(k\) primes, sampling
\(m\) without replacement has failure probability
\(\binom{P-k}{m}/\binom{P}{m}\).

## The known witness

In the quotient by \(N\) take \(t=-A/d\), which
satisfies \(t^2=2\) by the first gcd. Put
\(u=2K+1+tb,\ v=b+(t-1)(K+1)\).
Then \(u^2-(2+t)v^2=0\).
The two generators \(u,v\) generate the same
ideal as \(c,t(K+1)-1\), by subtracting \(tv\)
from \(u\), then subtracting that remainder from
\(v\). Simultaneous vanishing modulo a prime of
\(N\) therefore requires \(c=0,\ p\mid D\).
Conversely at such a prime the given root \(t\)
is \(1/(K+1)\) by substitution. This proves
the second gcd tests primitivity. It also makes
\(v\) invertible, so \(\theta=-u/v\) satisfies
\(\theta^2=2+t\). Every prime factor is now
\(\pm1\bmod16\).

The extra root gives cheap identities. Each prime
factor has \((2+\theta\mid p)=(2-\theta\mid p)\)
equal to \(+1\) in the classes \(\pm1\bmod32\)
and \(-1\) in \(\pm15\bmod32\) by the next real
cyclotomic extension. The signs are multiplicative
on these four classes, and \(N=1\bmod32\), so
both Jacobi symbols are automatically positive.
Also \((t\mid N)=-1\) by the
[original reciprocity argument](quadratic_single.md)
and \((1+t\mid N)=-1\) since \(t(1+t)=\theta^2\).
The norm-one unit \((1+\theta)/(1-\theta)\)
has symbol \((-1-t\mid N)=-1\). These checks
therefore pass on every admissible composite too.
The quartic quotient field over the rationals
is the real field \(\mathbb Q(\theta)\), so a
rational function of the parameter cannot supply
an identity for a square root of minus one or
of \(2+\theta\), the latter generating a degree
eight field.

### Proof cost

Here \(v_2(N-1)=2h+1\) since \(v_2(A^2-1)=166096418\).
The [deterministic test](quadratic_single.md) still
requires \(2^{(N-1)/4}=-1\bmod N\), which forces
\(F=2^{2h}\) to divide \(p-1\) for every prime
divisor. Since \(N<2^{332192834}=F^3/2^{16}\),
the same two-factor discriminant check completes
the proof. The real witness has no demonstrated
way to skip this long modular computation.

## Local density relative to the original wheel

Use the original heuristic \(1.34042580\cdot10^{-7}\)
at the same log height. Up through the wheel all
primes are excluded under either law. Above it
the original singular factor is \(p/(p+\chi_2(p))\),
where \(\chi_2=(2/\cdot)\). Let \(\chi\) be the even
quartic character modulo 16 with \(\chi(3)=i\).
Then \(\chi^2=\chi_2\). The generic root count
is \(1+\chi+\bar\chi+\chi_2\). With \(x=1/p\),
the ratio of the new generic singular factor
to the old one is \(|1-\chi(p)x|^2 C_p\), where
\[
 C_p=\begin{cases}
 (1-4x)(1+x)/(1-x)^3 &p=\pm1\bmod16,\\
 (1-x^2)^{-1} &p=7,9\bmod16,\\
 (1+x^2)^{-1} &\text{otherwise}.
 \end{cases}
\]
Above \(B\), \(|\log C_p|<8/p^2\), so the tail
log error is below \(4/(B-1)\) by the odd-integer
integral bound. By the Gauss logarithm formula
for the primitive even character, pairing opposite
residues in the finite Fourier sum gives
\[
 |L(1,\chi)|^2=
 \big(\log^2\cot(\pi/16)+\log^2\cot(3\pi/16)\big)/4
 =0.6926106711675752\ldots .
\]
The cots are \(1+t+\sqrt{4+2t}\) and
\(t-1+\sqrt{4-2t}\). A direct sum through 65,536
checked the result against the character tail.
The finite log of \(\prod_{3\le p\le B}
|1-\chi(p)/p|^2\) is 0.36728690213818
within \(3\cdot10^{-10}\). Use 96-bit balls
below 65,536. Above it retain the first two
log terms with each reciprocal floored in units
of \(10^{-17}\). Flooring costs at most
\(3\cdot2063688\cdot10^{-17}\), and powers three
and higher cost below \(1/65535^2\).

The reciprocal of this finite product times
\(1/|L(1,\chi)|^2\) is 1.00000033759101 before
the combined log allowance 0.000000121. This is
the generic multiplier. For \(p\mid A\) conditioning
on the gcd removes all roots, giving an extra
factor \((1-4/p)^{-1}\) when fully split. For
\(p\mid D\) the primitive gcd removes \(c=0\).
In class 7 there are now zero roots. In class 1
two remain among \(p-1\) classes. The correction
relative to the generic factor is
\((1-2/(p-1))/(1-4/p)\).

For this last correction use primes one modulo
16 only. The prime-researcher estimate uses the
Brun–Titchmarsh inequality in intervals. Among
at most \(k=\lfloor166096418/25\rfloor\) such
factors, the count through \(B+s\) above \(B\)
is at most \(s/16+1\), also
\(s/(4\log(s/16))\) for \(s>16\). Integrate
the count against \(1/(B+s)^2\). With
\(f(t)=\log(1+t)-t/(1+t)\), the reciprocal sum
is below
\[
 \frac1B+\frac{f(1/8)}{16}
 +\frac{f(1)-f(1/8)}{72\log2}
 +\frac{f(12)-f(1)}{84\log2}
 +\frac{k}{13B}<0.045 .
\]
The two exceptional log corrections together
are at most \((2\cdot0.045+4\cdot0.00003714)B/(B-4)\).
Thus the multiplier lies between **1.00000021 and
1.094338** in this local model. This treats the
small change in \(\log N\) as negligible, under
\(2\cdot10^{-7}\) relative to the working height.
These bounds concern a product of local densities.
The actual density in this short interval with
its large coefficient and prescribed residue
classes is unknown.

## Outcome and measurements

At the unrounded sensitivity endpoints, the
equal-rate estimate gives 4,725,323 to 5,171,096
tests for 50%, about **366,178 to 400,722 T4-years**
with one replay. Nine guesses give about
0.000121% to 0.000132%. The projection retains
the conservative old path counts, 6.6899224 ms
per square and 1 ms per doubling, 75 reserve days
and 1 ms per raw index over \(2^{24}\) positions.
That reserve must cover product construction, CRT,
endpoint arithmetic, random bits, rejected samples,
both gcds, duplicate checks, the discriminant,
recovery and retries. None of those target rates
was measured. Even free generation falls far
short of the tenfold milestone at these odds.

The [one-thread replay](quadratic_line_start.py)
checked 138,830 residues through 127, 56 forced
square roots and 1,662 generic local ratios.
The small powers supplied 32,736 points, 144 at
the specified valuation and 94 passing the
miniature wheel. Of these 91 passed both gcds,
19 prime and 72 composite. All five character
checks passed for both groups. Twenty-five points
satisfied the particular small CRT wheel before
the dyadic restriction. The M4 replay used 0.52
CPU seconds, 0.54 wall seconds and 63,832,064
bytes peak. A pilot and mathematical review were
additional. No full-size power, GPU, Colab or
prediction holdout. Retire this line as a direct
density speedup. The supplied roots may still
be used in an algorithm that shares computations.
