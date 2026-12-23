# How often do signs alone release a whole key?

## Protocol before the axis check · December 21, 2026

Take a key and any fixed subset of its opposite-axis partners in
the [shift-four grid](gfn_shift_four.md#inventory-and-the-shared-calculation).
A prime \(q=1+2^{24}k\) can strike \(B=16xy\) only when
\((xy/q)=(-1)^k\). For a given x to have **no** compatible
partner, all its selected y signs must be equal. The analogous
condition holds after switching the two axes. Give the screener
the signs at zero cost. Count the possible omissions over the
actual raw interval \(2^{22}\le k<13\cdot2^{56}\), allowing
all positions passing the 8,192 mask. Report also a conditional
fraction among progression primes using the archived harmonic
mass lower bounds.

Use every opposite-axis subset at once, including subsets chosen
after inspecting the entire progression but held fixed while
counting columns. Work with one representative per distinct odd
squarefree kernel. Test 64, 128, 256 and 512 distinct kernels.
Compare a direct variance using their signs with a fourth moment
using distinct pair characters. Predict fewer than .01 of the
progression primes for every 256-kernel star, fewer than .001
for 512. Reject each bound if it fails on either axis. Also
convert raw partner counts to minimum distinct kernel counts.

* Reconstruct the two original axes independently of the product
  sieve and require the archived SHA-256 hashes. Count pair
  multiplicities by sorting the odd squarefree kernels of pairs.
  Compare global and per-vertex upper bounds on repeated pairs.
  Test all subsets of small synthetic axes before transferring
  the inequalities to the two physical axes.
* Bound character-sum remainders both by elementary Fourier
  completion and smoothed boxes with ratio \(r/K=2^{-j}\),
  \(0\le j\le14\), rounded up in length. Try wheels consisting
  of the first zero through eight odd primes. These are
  simultaneous upper bounds, so keep the smallest. Use integer
  arithmetic for final rounding and small checks including
  colliding kernels, imprimitive products and intervals crossing
  a whole period. Require a counterexample to substituting
  uniform signs on a short interval.
* No 46-bit or product census, target powers, GPU or cloud. Use
  a low-priority offline M4 thread. These counts concern the
  necessity of native keys under a sign rule. They supply no
  labels or eliminations of unresolved prime candidates.

### Follow-up after the two primary thresholds passed

The weak point in the transfer is the distinction between raw
partners and distinct odd kernels. On the first axis, 64 raw
partners guarantee only 27 distinct kernels and the original
prime-frequency bound was .789424. All repeated kernels on
both axes are at most 4,945. If there are at least h repeated
kernel classes, amplify only those using pair and triple
products with the smaller conductors. Otherwise use the
improved lower count for distinct classes. Also test the
stronger event that a **given** key has no partner of the
required sign. Add the individual signs multiplied by the
common key sign and \(-(-1)^k\), so the Fourier spectra
are disjoint even if a conductor repeats. Try to reduce the
64-raw bound below .25 and the 128-raw bound below .04 for
this fixed-key test. Require a direct check of both polarities
and all small color incidence bounds.

## A bound for every partner set

Let \(K=13\cdot2^{56}-2^{22}=936748722488868864\).
The two prime denominators below use the **same** archived
harmonic lower bounds. The raw numerator bounds and the lower
denominator for passing the small-prime mask use only integer
inequalities. The character counts cover every partner set
simultaneously. In particular a final all-miss slate may depend
on the entire screen. The partner set of a given key must be
fixed while counting across columns. When a product can use
another pair, restrict to compulsory presentations or account
for the choice. Picking new incompatible partners in each
column changes the event.

For \(q=1+2^{24}k\) prime, a strike means
\((16xy)^{2^{23}}\equiv-1\bmod q\). Raising to k gives
\((xy/q)=(-1)^k\). As \(q\equiv1\bmod8\), both two and
the reciprocity sign disappear. For an integer y write
\(r(y)\) for its odd squarefree kernel, the product of odd
primes of odd valuation. Then the y sign is
\(\chi_{r(y)}(q)=(q/r(y))\). The Jacobi expression is
periodic for every integer q, including composites.
Each kernel prime is below 8,192, hence every sign is a unit
after the [small-prime mask](gfn_progression_gate.cuh).

Fix x and a partner list. If the sign condition admits no y,
all y signs agree. On this event every distinct pair character
\[
       \chi_g(q),\qquad g=r_i r_j/\gcd(r_i,r_j)^2
\]
equals one. Include the constant character. Conversely two
different partner signs already force one compatible y.
Compatibility alone does not establish a divisor.

### How many distinct characters are forced

The [driver](gfn_discovery_sign_moment.py) reconstructs the
axes by sieving for largest prime factors and restoring order.
Both [axis hashes](gfn_shift_four.md#inventory-and-the-shared-calculation)
matched. It then keeps one copy of each odd kernel.

| Partners | Kernels | Classes of size 1 / 2 / 3 / 4 / 9 | Pairs | Distinct pair kernels | Largest pair multiplicity |
| --- | ---: | ---: | ---: | ---: | ---: |
| x | 2,329 | 2,269 / 56 / 2 / 1 / 1 | 2,710,956 | 2,562,232 | 45 |
| y | 2,333 | 2,276 / 53 / 3 / 0 / 1 | 2,720,278 | 2,585,936 | 45 |

For a set of m distinct kernels color each a-element edge by
the odd squarefree kernel of its product. First take \(a=2\).
The refinement also uses \(a=3\). Let \(c_g\) be its color
multiplicity and \(C_g\) the multiplicity in the entire axis
or specified subfamily. The remaining vertex is unique given
the color and any \(a-1\) vertices. Thus
\[
 c_g\le b_g=\min(C_g,\lfloor\binom m{a-1}/a\rfloor).
\]
Filling \(\binom ma\) edges from the largest capacities first
bounds the required number of colors below. A sharper bound
uses the vertices. For an integer \(\ell\ge1\),
\[
 \binom ma\le \ell\,\#\{g:c_g>0\}+
           \sum_{e\ {\rm selected}} (1-\ell/b_{g(e)})_+ .
\]
Indeed the excess at g is at most \(c_g(1-\ell/b_g)_+\).
At each vertex take the largest \(\binom{m-1}{a-1}\) incident
penalties. Take the m largest vertex totals and divide by a.
This overestimates the sum of edge penalties for **every** set.
Round each penalty up to units of \(2^{-24}\), and try every
positive integer price through the largest capacity.
All sums fit signed 64 bits since the pair calculation has
fewer than \(2400^2\) incidences and the triple calculation
at most \(3\binom{60}3\). The table excludes the constant.

| m | x global | x vertex | y global | y vertex |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 70 | 167 | 70 | 182 |
| 128 | 436 | 1,321 | 473 | 1,465 |
| 256 | 4,314 | 10,425 | 4,917 | 11,092 |
| 512 | 46,855 | 70,313 | 49,210 | 74,725 |

### Incomplete progression and wheel

Take M distinct characters with odd squarefree conductors
\(d_i\le D\) and let F be their sum. Allow one group to have
a common extra multiplier \(-(-1)^k\), requiring distinct
conductors within each group. Suppose \(|F|=M\) at every
position to count. For the pair bound use \(D=H^2\), with
\(H=247389\) or 228725 on the two sides, and take as many
pair characters as guaranteed plus the constant. A simpler
second moment uses just the m original characters with \(D=H\).

On K consecutive k, majorize the indicator by the
convolution of integer intervals of lengths \(L=K+r-1\) and r,
divided by r and shifted so the plateau covers the given
interval. The majorant is nonnegative with total L. Multiply
by the unit mask on the first h odd primes, of density
\(\delta=\prod_{j\le h}(1-1/p_j)\). For each translate of
the long box, inclusion-exclusion bounds the number of
surviving positions by \(\delta L+2^h\). Hence the M diagonal
terms in the weighted square cost at most \(M(\delta L+2^h)\).

For two distinct untagged conductors with gcd g put
\(d=d_i d_j/g^2\). Their product is \(\chi_d(q)\) times the
unit mask at g. Here \(d>1\) and the character is primitive
because d is odd and squarefree. The Fourier coefficients over
a complete period in k have absolute values at most \(1/\sqrt d\)
and zero constant coefficient, by the prime Gauss sums and
the Chinese remainder theorem. The affine slope \(2^{24}\)
is a unit at every relevant odd modulus.

Expand both the wheel and the g mask. Each term requires q
divisible by some odd w. Common factors of w and d give zero.
Otherwise split the two summation boxes into complementary
residue classes modulo w so the required divisibility holds.
For each residue of the first box, exactly one residue of the
second works. The two summations within this pair are again
over consecutive indices, with common affine slope \(2^{24}w\).
For box lengths A and B, Fourier expansion and Cauchy–Schwarz
bound the double character sum by \(\sqrt{dAB}\). Indeed,
delete whole periods at nonzero frequencies. For the remainder
of length \(A'\), Parseval gives squared Fourier norm \(dA'\)
for the unnormalized box transform, at most \(dA\), and the
same applies to B. A second Cauchy–Schwarz over complementary
residue classes gives \(\sum\sqrt{AB}\le\sqrt{Lr}\).
After division by r and summation over mask divisors,
each off-diagonal term costs at most
\[
  2^{h+\omega(g)}\sqrt{dL/r}\le 2^h D\sqrt{L/r}.
\]
The inequality uses \(2^{\omega(g)}\le g\). Products of two
tagged characters have the same bound. For a mixed product
the factor \((-1)^k\) shifts the Fourier frequencies by
one half, since w is odd. They still omit zero, including
when \(d=1\), with period \(2d\) and maximum coefficient
\(1/\sqrt d\). The double sum bound then has an extra two.

With b tagged characters use
\(D'=\lceil D(1+2b(M-b)/M^2)\rceil\). Dividing by \(M^2\)
therefore bounds the number of exceptional positions by
\[
          (\delta L+2^h)/M+2^h D'\sqrt{L/r}.
\]
The program rounds both terms up. The comparison without
smoothing or wheel uses
\(K/M+D'(1+\operatorname{bitlength}(D^2))\).
For this bound sum the geometric progression estimate
\(P/(2\min(j,P-j))\) over nonzero frequencies of period
\(P=d\) or \(2d\), then use the harmonic bound
\(1+\log d\) and expand only the g mask. Integer flooring
of the \(K/M\) term is safe since the other term is integral.
The minimum over these bounds uses no estimated parameters.

### Two denominators and primary results

The number of k passing the 8,192 mask is at least
**111,908,118,201,424,479**. Take the first 12 odd primes
exactly and use inclusion-exclusion through order three on
the rest, a lower bound. With \(s_j\) the elementary symmetric
sum on the remaining reciprocals and n their count, this gives
\[
 K\delta_{12}(1-s_1+s_2-s_3)-
            2^{12}\sum_{j=0}^3\binom nj
\]
before flooring. Each joint divisor condition costs at most
one position of rounding error. For the progression-prime
denominator use the three [archived harmonic lower
bounds](gfn_discovery_survival.md#a-worst-row-drawn-before-the-sample)
on disjoint intervals starting at \(2^{55},2^{59},10\cdot2^{56}\).
The respective masses are at least .09674630136322,
.00760143881745 and .00878699945115 on those events.
Multiplying by each start and summing the integer floors
gives at least **14,199,284,386,071,264** primes. Every
such prime also passes the [Euler gate](gfn_progression_gate.cuh).
Consequently the prime-fraction bounds apply to all post-Euler
positions too, when counting the same Jacobi incompatibility.
No law of independent signs, joint lift hypotheses or random
prime placement enters these numerator bounds.

The numbers below round the two axes' worse fraction upward.

| Distinct partner kernels | Second-moment count ceiling | Pair count ceiling | Fraction of raw k | Fraction of mask | Fraction of primes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 4,789,082,672,440,315 | 1,971,310,474,102,587 | .002104418 | .017615438 | .138831678 |
| 128 | 2,394,545,389,565,227 | 286,330,572,601,339 | .000305665 | .002558622 | .020165142 |
| 256 | 1,197,276,748,127,683 | 43,710,298,422,756 | .000046662 | .000390591 | .003078346 |
| 512 | 598,642,427,408,911 | 8,320,333,249,112 | .000008883 | .000074350 | .000585969 |

The two primary gates passed. At 512 distinct kernels, even
free discovery of all signs releases a given compulsory key in
less than .059% of the prime positions on these events. Smaller
groups and changes of presentation require their own accounting.

## Repeated kernels and a fixed key

At 64 / 128 / 256 / 512 raw partners the minimum numbers of
distinct kernels are 27 / 59 / 185 / 441 for x and
27 / 61 / 189 / 445 for y. This follows by filling classes in
descending order of size. The primary bounds for 64 and 128
raw partners are only .789424 and .172450 of primes.
For the additional fixed-key pass use three refinements.

1. On the incompatible event the m tagged characters
   \(-(-1)^k\chi_{r(x)\oplus r_i}(q)\) are all one, with
   \(\oplus\) denoting squarefree product. Their conductors
   within the tagged group are distinct. Add them to the pair
   characters and the constant using the mixed bound above,
   with D the partner-axis maximum times 247389.
2. There are only 60 and 57 classes that can repeat. If h
   of these classes occur, their pair and triple characters
   have conductors at most \(4945^2\) and \(4945^3\). All
   the triple signs agree, so either amplification is valid.
   Use the same vertex proof on the repeated-class subfamily.
   If fewer than h occur, the number of excess copies is at
   most \(\sum_{i<h}(b_i-1)\) for class sizes \(b_i\) in
   decreasing order. Increase the distinct count accordingly.
   Take the worse of the two cases, then the best such split.
3. Raise the prime count lower bound using the fact that
   primes cannot all cluster at the beginning of a band.

### From harmonic mass to prime count

For \(z=2^{24}\), let \(\mathcal D\) be the odd squarefree
integers through z, \(G=\sum_{d\in\mathcal D}1/\varphi(d)\).
An interval of k of real width u contains at most \(u/G+E\)
progression primes in the three bands, where \(E=2^{46}\).
To verify this Selberg bound, set
\[
 \lambda_d=\frac{\mu(d)d}{\varphi(d)G}
      \sum_{\substack{de\le z,\ (d,e)=1\\e\in\mathcal D}}
           \frac1{\varphi(e)} .
\]
Since \(\sum_{a\mid d}1/\varphi(a)=d/\varphi(d)\), all
\(|\lambda_d|\le1\) by counting the distinct ae in G.
Also \(\lambda_1=1\). Majorize a prime by the square of
\(\sum_{d\mid q,\ d\in\mathcal D}\lambda_d\). The quadratic
sum of rounding errors is at most \(|\mathcal D|^2\le E\).
The main coefficient is
\[
 \sum_{d,e\in\mathcal D}\frac{\lambda_d\lambda_e}{[d,e]}
 =\sum_{\ell\in\mathcal D}\varphi(\ell)
        \left(\sum_{\ell\mid d}\lambda_d/d\right)^2=1/G,
\]
because inversion over multiples gives the inner sum
\(\mu(\ell)/(\varphi(\ell)G)\).
Grouping odd reciprocals by radical yields
\(G\ge\sum_{j\le z,\ j\ {\rm odd}}1/j>8.9\).
For the final inequality take 1 through 15 exactly, then
integrate \(1/x\) with spacing two from 17 through \(z+1\).
Use \(\log(17/16)\le1/16\) and six positive terms for
\(\log2=2\operatorname{atanh}(1/3)\).

If n primes at k at least b have mass at least H then
\(n>E\) in each of these bands since \(bH>E\). Integrating
the cumulative upper count with \(g=8.9\) gives
\[
 H\le\int_0^\infty\frac{\min(n,E+u/g)}{(b+u)^2}\,du
     = E/b+g^{-1}\log(1+g(n-E)/b).
\]
Thus \(n\ge E+(b/g)(\exp(g(H-E/b))-1)\). The driver
retains 16 positive Taylor terms in the exponential minus one
and rounds the lower bound up to an integer in each disjoint
band. The improved total is **16,542,480,790,559,372** on
the same archived events. All rows use this same denominator.

### Results for raw partners

| Partners | Count ceiling for x partners | Count ceiling for y partners | Worse prime fraction, rounded up |
| ---: | ---: | ---: | ---: |
| 64 | 4,080,003,926,084,444 | 3,671,712,211,560,701 | .246638 |
| 128 | 597,513,341,278,838 | 531,780,378,441,475 | .036120 |
| 256 | 73,476,562,904,425 | 67,487,916,116,898 | .004442 |
| 512 | 11,998,954,291,231 | 10,841,860,300,086 | .000726 |

At the original denominator the first two fractions were
.287339 and .042081, both above their gates. Including the
cluster bound brought them below .25 and .04. This transfer
is conditional only on the stated count events. The separate
raw-count ceilings cover arbitrary Jacobi signs generated by
the progression regardless of primality of q. If actual
columns have unequal prices the omitted count must be charged
at the applicable rates.

## Reproduction and impact

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_moment.py
~~~

The importable function
`prime_curve(AXES[0], maximum=512, stride=8, refine=True)`
returns integer upper counts indexed from zero raw x partners
through the requested maximum, and the prime denominator.
Use index one for y partners. Between grid points use the
previous bound since a fixed larger list can only remove
exceptions. With `refine=False` the calculation uses equal
partner signs and the original count floor. The driver
uses stride 64 for the displayed targets. A separate check
at stride eight reproduced the four refined ceilings.

All 4,330 small nontrivial subsets passed direct pair and
triple enumeration. Of 216 progression boxes testing ordinary
and parity-shifted sums, 57 had positive bias, ruling out
exact uniform substitution. For example \(q=1+64k\) at
\(k=0,1,2\) gives signs \(1,0,1\) modulo five. Removing
the nonunit leaves two positive signs. The nine Selberg
checks verified the weights, main term and direct interval
counts at three support cutoffs. These checks and the axis
hashes give internal validation. Independent confirmation
of the new analytic estimates is separate.

The final run took 1.62 CPU / 1.64 elapsed seconds, peak
290,275,328 bytes on one low-priority M4 thread. All seven
timed runs including development and the finer curve used
8.71 CPU / 8.84 summed elapsed seconds, same peak. No cloud
or GPU. The feature needs the odd seed signs at each q,
obtainable by small-prime reduction and quadratic-residue
lookup, then their parities for one or both axes. Even with
free sign generation and aggregation a saving requires all
current partners of a key to be incompatible. No training,
inference or prime labels entered. The [conditional half-odds
campaign](gfn_discovery_survival.md#joint-support-and-revised-50-price)
retains 112,524.691365 / 113,642.000729 T4-years for the
3,600,000 initial survivors, 3,129,803 at 46 bits and
1,562,267 / 1,578,064 primaries with screening, transfers,
retries, recovery, proof, independent replay and audit.
New saving 0%, speedup 1×. Further pricing must handle
the number of keys with small compulsory partner sets and
the actual cost of acquiring signatures on a charged layer.
