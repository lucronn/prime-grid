# Size of rational representations of the shared power

For the [common exponent](proth_cm58wraplcm.md), replacing one
residue by a numerator and denominator saved **under two bits
per step on average** in the three reduced tests. A size bound
for the actual base three covers a larger representation class,
including four integer coefficients in a quadratic field and
extra scale factors. On the original large batch at least one
coefficient in **every 49 consecutive states** needs 30.74 TB
or more in ordinary binary.

The search for witnesses proved another **852 candidates
composite**. The new mask has 12,818,246 live labels. For the
updated large batch, if any of its labels is prime, at least
6,753,333 states require a coefficient of this size under the
scale restrictions below. This result concerns explicitly
stored coefficients of each power. Compressed integer circuits,
skipping states or extracting the GCD directly are outside it.
[Replay and updated mask](proth_cm58wrapheight.py)

## Representation and modulus

Write \(M=332192807,\ U=(M-1)/2,\ s_i=3073+6i\) and
\(n_i=1+29s_i^2 2^M\). Use \(a\) selected survivors under a
prime-factor cutoff \(Y\) on \(s_i\) and the common odd exponent
\(D\). Consider
\[
 R_j=3^{D2^j},\qquad 0\le j<M,\qquad w_i=58s_i 2^U,\quad
 w_i^2=-58\bmod n_i.
\]
For \(w=\sqrt{-58}\), allow a representation
\[
 R_j=\lambda_j P_j(w_i)/Q_j(w_i)\pmod{n_i}
 \quad\text{for every selected }i,\qquad
 P_j,Q_j\in\mathbb Z[w].
\]
Each uses two integer coordinates in the basis \(1,w\). All
denominators must be units in the corresponding rings.
The rational scale \(\lambda_j\) may use signs and integer
powers of the primes in a set \(S\) containing 2 and 29.
Require the absolute numerator and denominator of
\(\lambda_j^2/\lambda_{j+1}\) in lowest terms to be at most
\(2^{L/8}\), with
\[
 L=a(M+28)-29\cdot2^{27},\qquad b=\lfloor L/8\rfloor-4 .
\]

The LCM of the selected labels exceeds \(2^L\). Each label
exceeds \(2^{M+28}\). Every shared prime exceeds \(2^{26}\)
by the sieve, so the [overlap identity](proth_diffusion_fareysharing.md)
forces it to divide \(3073+3(i+j)<2^{29}\). No such prime
occurs at three labels, since two signs would have to agree,
forcing it to divide a nonzero difference of indices. Two
labels share at most one such prime, to minimum valuation one,
and a fixed sum of indices allows at most one such pair.
There are fewer than \(2^{27}\) sums. This proves the LCM bound
even when labels have repeated prime factors.

## Adjacent small representations must agree over the field

Call a state small when all four absolute coefficients are below
\(2^b\). Put \(u_j=P_j(w)/Q_j(w)\) in the imaginary quadratic
field. If two adjacent states are small, with
\(\lambda_j^2/\lambda_{j+1}=g/h\), then
\[
 T=hP_{j+1} Q_j^2-gP_j^2 Q_{j+1}
\]
vanishes at every \(w_i\bmod n_i\). Its integer norm is
divisible by every \(n_i\). The ordinary complex absolute
values of \(P_j,Q_j\) are below \(2^{b+3}\), so
\[
 |T|^2<2^{2(1+L/8+3(b+3))}<2^L.
\]
Consequently \(T=0\) and \(u_{j+1}=(g/h)u_j^2\) exactly.

If \(u_j\) has nonzero real and imaginary parts, put
\(z_j=u_j/\bar u_j+\bar u_j/u_j\). The rational number \(z_j\)
has denominator below \(2^{4b+12}\), using \(N(P_j)N(Q_j)\)
as an unreduced denominator, and \(z_{j+1}=z_j^2-2\).
Write \(u_j\) as a rational multiple of \(x+yw\) with
\(x,y\) nonzero coprime integers. Then
\[
 z_j=2(x^2-58y^2)/(x^2+58y^2).
\]
The denominator \(x^2+58y^2\) has at most one factor of each
of 2 and 29, and is at least 59. Hence some other prime must
divide it. This prime survives reduction and admits a square
root of \(-58\), so is at least 17 by checking 3, 5, 7, 11, 13.
The reduced denominator squares exactly at each step. After
48 squarings it exceeds \(2^{4\cdot2^{48}}\), impossible since
\(4b+12<4\cdot2^{48}\) for the batches below.

If \(u_j\) is real or purely imaginary, its square is rational,
with numerator and denominator in absolute value below
\(2^{2b+6}\) since \(u_j^2=\pm N(P_j)/N(Q_j)\). Remove all
factors in \(S\) from the absolute reduced numerator and
denominator. The larger remainder squares at every exact step.
If greater than one it is at least nine, because \(u_j^2\)
is a rational square or \(-58\) times one and 2 and 29 are
in \(S\). This contradicts \(2b+6<3\cdot2^{48}\) after 48
steps. The only possible 49-state small run consists entirely
of real or purely imaginary \(u_j\) with \(u_j^2\) supported
on \(S\). Call such states exceptional. To use \(u_j^2=v/d\)
locally, clear \(dP_j^2=vQ_j^2\). The local unit condition on
\(Q_j(w_i)\) forces \(d\) to be a unit at every label.

## Eight witnesses on the original batches

Start from the [12,819,098-label mask](proth_cm58wrapguide.md).
For \(S=(2,29,5,7,11,13,17)\), the following eight indices
belong to both original selected batches. Each has the indicated
prime divisor. Let \(q=169913\), \(c_p=(p-1)/q\). The projected
base \(2^{c_p}\) has order \(q\) at every witness. In each row
find the unique \(l_p(v)\bmod q\) with
\(v^{c_p}=2^{c_p l_p(v)}\bmod p\). The script verifies every
equality by direct powering.

| Prime | Index | Weight |
|---:|---:|---:|
| 70,343,983 | 36,825,416 | 135118 |
| 91,753,021 | 50,532,919 | 56907 |
| 180,447,607 | 32,168,815 | 114077 |
| 319,436,441 | 46,566,659 | 94988 |
| 346,962,347 | 18,571,637 | 123624 |
| 400,994,681 | 33,601,087 | 99847 |
| 422,403,719 | 6,769,084 | 133027 |
| 479,494,487 | 50,870,177 | 91977 |

The weighted sum of the eight projections is zero on each
member of \(S\) and one on 3. The sign maps to zero since
\(c_p\) is even. The matrix with columns \(S,3\) has determinant
69,906 modulo \(q\), verified independently. An exceptional
state would have \(R_j^2\) supported on \(S\). Its projection
is \(D2^{j+1}\ne0\bmod q\) because \(D\bmod q\) is 112790
or 56225. Thus the original batches have no exceptional states.

## After removing the witnessed composites

Take \(S\) to be all primes through the new cutoff \(Y\).
Allow every exponent in \(\lambda_j\) to have absolute value
at most \(L\), with the same adjacent scale bound. Suppose there
is at least one prime label \(p\) in the selected batch. Then
\(3^D\) has order exactly \(2^M\) at \(p\) by Euler's criterion
and oddness of \(D/(29s_i^2)\).

For each exceptional \(j\le M-3\), \(R_j^4\) is represented at
\(p\) by a positive rational product of powers in \(S\). Each
exponent has magnitude below \(4L+2(2b+6)<6L\). Their orders
\(2^{M-j-2}\) are distinct powers of two. All subset products
are distinct, since raising an equality to half the largest
order in the symmetric difference would give \(-1=1\bmod p\).
For \(r\) such states, all subset sums of the exponent vectors
must therefore be distinct and
\[
 2^r\le(12LM+1)^{|S|}.
\]
Add two for the last two states. Each disjoint block of 49
states without a large coefficient consumes 49 exceptions.

| Batch | \(Y\) | Selected | Maximum exceptions | Forced large states | Minimum TB per large state | Write years |
|---|---:|---:|---:|---:|---:|---:|
| Original | 71,341 | 4,968,938 | 0 | 6,779,445 | 25.79 | 17.32 |
| Original | 169,657 | 5,923,746 | 0 | 6,779,445 | 30.74 | 20.65 |
| Updated, with a prime | 71,359 | 4,968,599 | 582,635 | 6,767,555 | 25.78 | 17.29 |
| Updated, with a prime | 169,709 | 5,923,342 | 1,279,502 | 6,753,333 | 30.74 | 20.57 |

The last two columns round down. Time charges only one write of
one \(b+1\)-bit coefficient per forced state at 320 GB/s.
The lower bound applies specifically to that storage pattern.

## Numerical comparison and updated mask

The prototype chooses between a centered integer and two rational
approximants near the Euclidean numerator/denominator crossing,
keeping unit denominators. Every state represents the exact
residue. Bits count magnitude only, and exclude arithmetic
scratch space. Three-run median CPU times include constructing
the first power and all subsequent states. FLINT modular powers,
direct Proth tests, and independent primality checks agreed.

| Exponent | Labels | Mean plain bits | Mean total fraction bits | Plain ms | Fraction ms |
|---:|---:|---:|---:|---:|---:|
| 127 | 4 | 619.24 | 617.46 | 0.298 | 9.253 |
| 127 | 12 | 1859.84 | 1858.42 | 2.694 | 54.596 |
| 311 | 8 | 2711.41 | 2710.20 | 7.029 | 299.647 |

The witness search used primes \(p=2cq+1\) with prime
\(169659\le q\le171881\), \(2^{26}<p<12\cdot 2^{26}\).
It retained hits on live labels with \(s_i\) smooth through
71,341. The union with the [128 phase witnesses](proth_cm58wrapphase.md)
has 852 distinct fresh labels. All passed a direct modular check.
The result is **54,290,618 proven composites and 12,818,246
unresolved labels**. The SHA-256 for the byte-per-label mask is
~~~text
98c62ec56c3f2b8f5f0a7d74427624103bcfd61355015bb95dedd66d45396872
~~~

Reapplying the [selection rule](proth_cm58wraplcm.md) to that mask
gives 4,968,506 tests for the central 50% threshold and 5,923,288
at mean 1.5. The first sufficient smooth cutoffs give modeled
probabilities of one to eight primes of 0.5000064480 and
0.5000031613 at the respective assumptions. The unknown prime
locations may follow a different distribution.

The timed replay used 4.375 internal CPU seconds, 5.20 elapsed,
208,830,464 peak resident bytes and one low-priority thread.
Pilots and independent checks were additional. No GPU or Colab
time was used.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapheight.py
~~~

