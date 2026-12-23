# What a short list of sums can tell us about the prime grid

These indices refer to the original 8,924,558 [shift grid](grid_affine_word_shifts.md)
candidates. The [extended sieve](grid_affine_word_bands.md) sets the
indicator to zero at another 1,352,472 of those indices. If there are
at most two primes, two 24-bit sums of
their indices identify them exactly. A third 24-bit word holding the count
detects when this assumption fails. The sum calculation still needs a
primality decision or an equivalent operation. The full-size trials used
planted indices. The [replay](grid_affine_word_orbits.py) computed the actual
indicators only on small inputs.

## Identifying the positions and detecting overflow

Index survivors from 1 in increasing order of b, then k. Set
\(q=8{,}924{,}579\), a prime larger than the population, and let \(I_i\)
be the prime indicator. For \(w=2\) or \(4\), obtain
\[
 S_j=\sum_i i^j I_i\bmod q,\qquad 0\le j\le w .
\]
The count \(S_0\) is exact. If it exceeds w, stop. Otherwise pad the
indices with zeros to length w. Newton's identities recover the monic
polynomial with these w roots. For \(c_0=1\), take
\(c_j=-j^{-1}\sum_{i=0}^{j-1}c_i S_{j-i}\) modulo q. Its distinct nonzero
roots give the indices. Check the count, range and moments. Each reported
candidate still needs its individual Proth proof.

| Supplied moments | Larger set | Smaller set with the same moments |
|---|---|---|
| 9, 41 | 1, 2, 6 | 4, 5 |
| 45, 625, 9585, 153409 | 1, 2, 10, 14, 18 | 4, 8, 16, 17 |

These collisions already occur over the integers. With \(S_0\) included,
the storage for two and four hits is 72 and 120 bits respectively. Under
the [independent density model](grid_affine_word_decode.md), the probability
of one or two hits is 56.50% and that of one through four is 65.58%.
These describe hypothetical populations of the entire grid.

## A first return that decides primality

Write \(D=2^{24}\), \(b=2^h u\) with u odd, \(K=hD+16k\) and
\(n=1+u^D 2^K\). For each surviving even k define
\[
 d=\gcd(D,K)=2^{4+v_2(k)},\quad m=2d,\quad
 R=u^{D/d}2^{K/d},\quad n=R^d+1.
\]
The order of R is m modulo every prime divisor of n because \(R^d=-1\)
and m is a power of two. Split \(H=\langle R\rangle\) into the even
powers X and the odd powers Y. Starting from 1, multiply by 3 until the
first positive return to H. The return lies in Y exactly when n is prime.

For a prime n, \(n\equiv5\pmod{12}\) makes three a quadratic nonresidue.
Its order has two-part \(2^K\), so its cyclic subgroup contains H. The
first return takes \(\operatorname{ord}_n(3)/m\) steps and generates H.
Even the smallest possible return for a prime in this grid needs at
least \(2^{167772186}\) ordinary multiplications.

Conversely a power in Y gives a power equal to \(-1\) by raising it to d.
Suppose \(3^a=-1\bmod n\). At every prime divisor p the order of 3 has
the same two-part \(2^\ell\) with \(\ell=1+v_2(a)\). Write
\(p=1+2^\ell a_p\). Euler's criterion gives \((3/p)=(-1)^{a_p}\).
Since the Jacobi symbol \((3/n)=-1\), the sum \(\sum_p v_p(n)a_p\)
is odd. Expanding the product for n modulo \(2^{\ell+1}\) now gives
\(K=\ell\). Thus every prime divisor exceeds \(2^K>\sqrt n\), forcing
primality.

An equivalent system for a function f on the nonzero residues assigns
1 to X and 0 to Y. Require \(f(R^2x)=f(x)\), and \(f(3x)=f(x)\) on
edges whose destination is outside H. After identifying each orbit
under \(R^2\), multiplication by three permutes the classes. The two
boundary classes are on the same cycle precisely for a return in Y.
Their outgoing values propagate until the next boundary. Cycles missing
both classes can be constant. Consequently \(f(R/3)=I_i\) in every
solution, with division taken modulo n.

## Can one common power supply the sums?

Let \(M=(\operatorname{lcm}_i u_i)^D\), let \(T_c\) permute nonzero
residues by multiplication by c, and set
\[
 \mathcal T=\{K_i-\log_2 m_i\},\qquad A_t=3^{M2^t}.
\]
For label i, each diagonal entry of
\[
 \sum_{t\in\mathcal T}\ \sum_{j\ {\rm odd}\bmod m_i} T_{A_t R_i^j}
\]
equals \(I_i\). At a prime the odd part of the order of 3 divides M.
The unique time when \(A_t\) has order \(m_i\) is \(K_i-\log_2 m_i\),
and exactly one odd power is its inverse. At a composite a fixed nonzero
x would give equality modulo a prime divisor p of \(n_i/\gcd(x,n_i)\).
This implies \(2^{t+\log_2 m_i}\mid p-1\). The exponent is at least
\(167772186+6=167772192\), excluded by the
[proper divisor bound](grid_affine_word_decode.md#what-the-five-words-represent).

Inverting the odd powers permutes them, so the trace is also
\[
 \sum_{t\in\mathcal T}\ \sum_{j\ {\rm odd}\bmod m_i}
    \big(\gcd(A_t-R_i^j,n_i)-1\big)=(n_i-1) I_i .
\]
The actual sieve yields
1,389,011 distinct times from 167,772,186 through 293,601,256.
Computing a dense common residue still incurs the large modulus cost
in the [batch estimate](grid_affine_word_shifts.md#can-one-exponent-screen-the-entire-grid).
For a single candidate the equivalent test \(3^{(n-1)/m}\in Y\)
saves only 5 to 23 squarings compared with the Proth exponent, before
the cost of recognizing membership.

## Testing a low-rank matrix representation

This bound concerns an explicit matrix for each exponent in an addition
or subtraction chain starting at 1, with optional rotations by R.
It leaves open methods that compute a particular scalar directly.

Put \(B=R^{d/2}\) so \(n=B^2+1\). Write \(x-1,y-1\) as two base-B
digits each. Arrange the two low digits as the row and the two high
digits as the column of a matrix. A chain building the full integer
exponent must cross
\[
 B^{1/3}\le a=3^{|e|}\le B^{2/3}
\]
because the largest absolute exponent can at most double per step.
Pure repeated squaring from 3 reaches this interval at square 26.
Left-to-right binary powering of M enters at square 25 with prefix
36,203,072. The [replay](grid_affine_word_orbits.py) checks both using
interval logarithms.

Consider a linear combination of r distinct rotations \(T_{3^eR^j}\)
with nonzero coefficients. Interchanging x and y handles negative e.
Using \(R^d=-1\), write each multiplier as \(\pm aR^j\) with
\(-d/2\le j\le d/2\). A nonzero solution of
\(v=\pm aR^j u\bmod n\) cannot have both magnitudes below \(B^{1/3}\).

* For \(j\ge0\), \(a|u|<B\), so the product has magnitude at most
  \(B(B-1)\). Adding \(|v|\) stays below n. Equality over the integers
  gives \(|v|\ge a\).
* For \(j<0\), multiply by \(R^{-j}\). The sum of magnitudes is less
  than \(B^{4/3}+B<n\) at the target size. Coprimality of a and R
  forces \(a\mid v\). Again \(|v|\ge a\).

For one fixed row or column and one rotation, differences of the free
digits obey this same congruence, since B is invertible modulo n.
The doubled area of a triangle of three such points is a multiple of n,
but at most \((B-1)^2\). All points therefore lie on one line. Ordering
them along its larger coordinate gives at most \(C=1+B^{2/3}\) points.
The rotations have disjoint supports even at nonunits since R has order
m at every prime divisor. There are \(rB^2\) entries and at most rC in
any row or column. A row basis must cover every occupied column, giving
rank at least \(B^2/(rC^2)\) over any field.

For real coefficients \(\alpha_j\), the squared Frobenius norm is
\(B^2\sum_j\alpha_j^2\) and the operator norm is at most
\(C\sum_j|\alpha_j|\) by absolute row and column sums. Retaining
three quarters of the squared Frobenius norm needs rank at least
\(3B^2/(4rC^2)\). With \(B^2\ge2^{332204006}\) and \(r\le2^{24}\)
this exceeds \(2^{110734641}\) even at 50% relative Frobenius error.

## Reproduction

The replay checked 30 small layouts covering 23 distinct integers and
1,990,116 cells. The boundary equations and the first return agreed
with FLINT and the Proth test. It reconstructed 8,855 four-position
subsets. Four small shared-power grids gave 10 primes among 240 entries
with exact trace agreement. The rank checks covered 216 rotations and
combinations, including 44 explicit rank and singular-value calculations.
The full grid supplied coordinates for 162 planted trials.

The second command uses the first and last survivors as synthetic hits.
They decode to \((913408,2)\) and \((1046528,524288)\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_orbits.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_orbits.py --decode 8924559 442 --hit-count 2
~~~
