# Cyclic reduction of the regular interval readout

Use the [regular readout](proth_diffusion_fareyreadout.md) with
\[
 r=166\,096\,402,\quad D=4^r,\quad M=2r+3,\quad s_i=3073+6i,
 \quad k_i=29Ds_i^2=5D+2^M h_i,\quad n_i=8k_i+1.
\]
The input series counts \(a^2+T_b=k_i\), where \(a>0,\ b\ge0\)
and \(T_b=b(b+1)/2\). Take a regular interval \(I\) of length
\(N=2^m\), \(23\le m\le26\), with start divisible by \(N\).
Write \(K=\max_{i\in I} k_i\) and \(K_0=\min_{i\in I} k_i\).

* An exact cyclic product with eight tags needs length
  \(8(1+\lfloor(2K-K_0)/87\rfloor)\). A second exact fold has
  length close to \(K/3\) with only a single possible wrap, which
  a norm obstruction kills.
* All parity and marked masks vanish on reducing modulo
  \(x^{2^{M+m-1}}-1\). The **exact** orders at one of all nonzero
  linear combinations fall in a window of only 19 positions
  after decimation.
* Even preserving all 17 high bits and imposing the 24-bit trial
  sieve can leave more than \(2^{2301}\) actual raw ones in the
  residue of a single label at shorter periods.

The exact finite products cost exponential space in dense form.
The [affine stream](proth_diffusion_fareymahler.md) has a much
smaller enumeration exponent. [Arithmetic replay](proth_diffusion_fareycyclic.py)

## Two exact finite folds

Retain \(a^2,T_b\le K\) separately. Every requested \(k_i\)
is two modulo three, so require \(3\nmid a,\ b\equiv1\bmod3\).
The square and triangle exponents are now both one modulo three.

For the first fold, all target exponents are 29 modulo 87.
The only possible square residues modulo 87 are
\[
                  A=1,13,22,25,28,52,58,67.
\]
These are exactly the residues one modulo three for which
\(A\) and \(1-8A\) are squares modulo 29. This follows from
\((2b+1)^2+8a^2=8k_i+1\). Give the residues distinct tags
\(j(A)\in\{0,\ldots,7\}\). Pack the two factors separately
by the following substitutions, dropping unmatched classes.
\[
 \begin{array}{ll}
 a^2=87v+A              &\longmapsto 8v+j(A),\\
 T_b=87w+29-A          &\longmapsto 8w-j(A).
 \end{array}
\]
Multiply these Laurent polynomials modulo \(x^{8L}-1\), where
\(L=1+\lfloor(2K-K_0)/87\rfloor\). Read position
\(8(k_i-29)/87\). The low three bits force the tags to match.
Then the original total is \(k_i\bmod87L\); since it lies in
\([0,2K]\) and \(87L>2K-K_0\), it is \(k_i\). A single reverse
mask at the packed positions gives the desired XOR directly.

The second fold uses the ordinary square and triangle indices
after just the modulo-three restrictions. Choose \(P=2^M\ell\)
where \(\ell\) is the smallest integer with
\[
       3P>K,\qquad \ell\equiv1\bmod6,\qquad
       1+24P\equiv29\bmod29^2 .
\]
Its excess above \(K/(3\cdot2^M)\) is at most \(6\cdot29^2\).
The full interval uses \(\ell=195\,909\,568\,233\,829\,129\).
Any error in a sum congruent to \(k_i\bmod P\) must be a multiple
of \(3P\). The only possible wrong total is \(k_i+3P\), and
\[
        8(k_i+3P)+1\equiv29(1+2^M s_i^2)\bmod29^2 .
\]
The valuation at 29 is exactly one since \(M\) is odd and
\(-1\) is a square but two is a nonsquare modulo 29. As \(-8\)
is also a nonsquare, divisibility of \(x^2+8a^2\) by 29 forces
both coordinates divisible by 29. This excludes the wrap even
for the separately truncated factors.

## Exact order of every marked mask

Pack the ordinary parity and the 17 index bits in the vector
\(w(h)=(1,h_0,\ldots,h_{16})\) over the binary field.
Take a nonzero linear functional \(l\) on this space and write
\[
      C_l(Y)=\sum_{i\in I} l(w(h_i))Y^{h_i}.
\]
Reversing at the largest \(h_i\) preserves the order at one.
For every such functional the order is
\[
             N/2+j,\qquad j\in\{0,1,\ldots,16,18\}.
\]
In the original exponent the order is multiplied by \(2^M\)
because \(x^{2^M}+1=(x+1)^{2^M}\). Hence a cyclic reduction
through period \(2^{M+m-1}\) at powers of two annihilates even
the mask before it is multiplied by the other factors.

Indeed, over the dyadic integers,
\[
 h_i=32+261T_{i+\delta},\qquad \delta=1535/3.
\]
Let \(H_j=32+261T_j\). The first \(N\) terms give a permutation
modulo \(N\), by factoring twice a difference of triangles.
Also \(H_{j+N}=H_j+N/2\bmod N\), and the marking is unchanged
by the added half period. Choose \(d\) as the start index plus
\(\delta\), reduced to \([0,2N)\) modulo \(2N\). Thus modulo
\(Y^N-1=(1+Y)^N\), the vector polynomial of the actual block is
\[
 \sum_{a=0}^{N-1} w(a)Y^a+
 (1+Y)^{N/2}\sum_{j=0}^{d-1} w(H_j)Y^{H_j}.
\]
The first term has ordinary order \(N-1\), and for bit \(b\)
the corresponding polynomial is \(Y^{2^b}(1+Y)^{N-1-2^b}\).
All these orders exceed \(N/2+18\).

To read the first 19 coefficients of the second sum around one,
only the low 17 bits of \(H_j\) matter, by binary expansion of
\((1+Z)^{H_j}\). Both data and weights have period \(2^{18}\)
in \(j\) and a full period contributes zero. Hence use only
\(d\bmod2^{18}=87\,893\) terms, independently of the block.
Accumulate the packed weights by exponent modulo \(2^{17}\).
For each binary place add each entry with that bit set to its
partner with that bit clear. The resulting entry at \(j\) is
the weighted sum of \(\binom{H_i}{j}\bmod2\) by Lucas' theorem.
Eliminating the first 19 rows raises rank at exactly 0 through 16
and 18, to the full 18 dimensions. In order of parity followed by
bits 0 through 16, the individual offsets are
\[
        0,2,0,0,0,0,0,2,2,0,0,0,0,2,0,1,0,4 .
\]

For an already decimated **arbitrary** input \(G(Y)\) there is
also a bound on combining different periods. Let \(h_*\) be the
first selected index for the scalar functional. Even exact complete
folds modulo \((Y^{P_j}-1)^{b_j}\), chosen adaptively, do not
determine the scalar for all such inputs if
\(\sum_j b_jP_j\le h_*\). Along the all-zero transcript take
the monic lcm \(V\) of those polynomials. The perturbation
\(Y^{h_*-\deg V} V\) leaves the whole transcript unchanged and
flips the requested bit by its leading coefficient. This argument
uses arbitrary inputs. The next two statements concern aliases
in the actual uncompressed square-and-triangle problem.

## Limits of excluding aliases by local tests

For a target \(k_i\) and any period \(P\le 2^{332\,190\,489}\)
coprime to \(n_i\), consider
\[
     k'=k_i-3Pj,\qquad 1\le j\le2^{2315}.
\]
Since \(332\,190\,489=2r-2315\), these are positive and have
the very same \(\lfloor k'/2^M\rfloor=h_i\). Moreover
\(8k'+1\equiv17\bmod24\). For **any** chosen list of at most
\(2^{100}\) primes, more than \(2^{2301}\) of these aliases are
coprime in \(8k'+1\) to that entire list. Each prime from five
up excludes at most one residue of \(j\), by coprimality.

For each remaining alias the equation \(x^2+8a^2=8k'+1\) has
solutions through every power of every listed prime. For an odd
prime, the two sets of translates of squares intersect since each
has \((p+1)/2\) elements. A nonzero right side ensures at least
one nonzero partial derivative for lifting. At two take \(a=1\)
and use the square root of a unit one modulo eight. These are
local solubility statements. The scalar may still admit cancellation
between admitted terms.

### The explicit sieving inequality

Let \(J=2^{100}\) and take one forbidden class at each of at most
\(J\) different primes \(p\ge5\). Their reciprocal sum \(S\)
satisfies
\[
   S\le2^{104/512}\log(513)-5/6+1/16<6.5 .
\]
For primes through \(2^{104}\), bound the full sum before removing
two and three by \(2^{104/512}\log\zeta(1+1/512)\), using the Euler
product and the integral bound \(\zeta(1+1/512)\le513\).
The tail costs at most \(J/2^{104}\).

In any interval of \(X=2^{2315}\) consecutive integers, truncate
inclusion-exclusion at depth 23 for a lower bound. Each intersection
has density the reciprocal of the product, with a rounding error
below one in its count. The truncated density is at least
\[
 \prod_p(1-1/p)-S^{24}/24!
 \ \ge\ \exp(-5S/4)-S^{24}/24! >2^{-12}-2^{-14}>2^{-13}
\]
by the next Bonferroni bound and \(p\ge5\).
Total rounding costs less than \(2J^{23}=2^{2301}\), giving
strictly more than \(2^{2301}\) survivors.

## Actual odd aliases that survive the known trial cutoff

Suppose \(P\le2^{166\,094\,025}=2^{r-2377}\), with odd part
below \(2^{15}\) and \(\gcd(P,n_i)=1\). There are more than
\(2^{2301}\) distinct \(k'\) satisfying the following conditions.

* \(k_i-D<k'<k_i\), \(k'\equiv k_i\bmod 3P\), and
  \(\lfloor k'/2^M\rfloor=h_i\).
* Every prime factor of \(8k'+1\) is above \(2^{24}\).
* The actual raw coefficient is one in both
  [binary products](proth_diffusion_fareyternary.md).

Take the first 96 primes \(p\equiv17\bmod24\) above \(2^{50}\),
all below \(2^{51}\). For each odd part below \(2^{15}\) the
replay removes powers of three and computes every requested
Legendre sign pattern on its other prime divisors. It intersects
96-bit masks of matching primes for all sign choices. The 9,956
nonempty prime sets all have witnesses for every pattern, the
last first witness at position 92.

Choose \(p\) matching \(n_i\) on those primes. Then
\(pv^2\equiv n_i\bmod24P\) has a solution. At two the ratio
is one modulo eight, at three it is one modulo three and at all
other odd primes dividing the modulus it is a nonzero square.
Lift and combine by CRT. Keep \(v\) in one such progression with
\[
               \sqrt{(n_i-8D)/p}<v<\sqrt{n_i/p}.
\]
This interval has length greater than \(2^{r-57}\), by subtraction
of squares, \(\sqrt p<2^{26}\) and \(\sqrt{n_i}<2^{r+33}\).
The step is \(24P<2^{r-2372}\), giving at least \(2^{2315}\)
consecutive progression positions. Sieve \(v\) by every prime
through \(2^{24}\) and by \(p\). Primes dividing the step
already miss the entire progression, so the same inequality
applies. For each survivor \(8k'+1=pv^2\) has \(p\) to exponent
one and every other exponent even. Hence \(\tau(8k'+1)/2\)
is odd. Both products are complete here since \(k'<k_i\le K\).

These are genuine wrong-index coefficients in the original
cyclic folds. Requiring the exact low residue \(5D\bmod2^M\)
would remove them. Recovering just that section efficiently
remains the main difficulty.

## Checks

The two exact folds agreed with divisor counts at all 72 reduced
indices. There were 1,112 direct Hasse coefficient checks. At
\(r=48,s=7,P=160\) a concrete alias used
\(p=1125899906842769,\ v=894093671\), and the independent divisor
count was six. The one-thread low-priority replay used 0.2787
internal CPU seconds, 0.64 elapsed, and 51,642,368 peak resident
bytes. Development probes were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareycyclic.py
~~~
