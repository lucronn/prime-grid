# Does a Gaussian prime give a better starting point?

The update \(z\mapsto1+2^h z\) takes the Gaussian integer \(5+2i\)
through three proven prime norms including its initial norm. The next
step gives two candidates on the original track. Checking both orders
of the coordinates and both shift parities gives **five selected
candidates** that passed trial division through \(2^{28}\). Their
primality is open. On a held-out set of small
inputs, prime parents gave 21.888% prime children and composite parents
gave 21.763% after the same screens. No consistent advantage appeared.

[Powered Gaussian grid and diagonal test](grid_affine_word_twist.md) ·
[Replay](grid_affine_word_gaussian.py) · [Boundary and timing checks](grid_affine_word_gaussian_check.py) ·
[Shorter proof and projection bound](grid_affine_word_gaussian_witness.md) ·
[Progressions and polynomial covers](grid_affine_word_gaussian_covers.md) ·
[Earlier uniform Gaussian points](grid_affine_point_rate.md) ·
[Independent local-density model for polynomial families](principal_adaptive_density.md)

## Construction and checks

Write \(z=a+bi,\ P=a^2+b^2,\ X=2^h\). Use positive integers
\(a=5\bmod6\), b even and coprime to three. Choose **odd h with
\(X>P\)**. The new coordinates are \(1+Xa,Xb\), which satisfy the
same restrictions since \(X=2\bmod6\). The child norm is
\[
 N=(1+Xa)^2+(Xb)^2=1+2aX+PX^2.
\]
Starting at \(5+2i\), take h first 9 and then 45. The three successive
norms are 29, 7,607,297 and 9,417,377,547,035,555,689,313,636,850,860,033.
The Euler test below and FLINT both confirmed each of the two updates.
The resulting parent for the two original candidates has
\[
 a=90107176919498753,\qquad b=36028797018963968=2^{55}.
\]

| Final h | Decimal digits | Euler squares | Additional multiplications by 3 |
|---:|---:|---:|---:|
| 166,096,347 | 100,000,000 | 332,192,805 | 14 |
| 166,096,419 | 100,000,043 | 332,192,949 | 14 |

Interval logarithms for \(PX^2<N<(P+1)X^2\) certify the digit counts.
At \(h=166096345\) there are 99,999,999 digits. All 35 intermediate
odd h between the table entries have divisors at most 337. The
second entry is the first surviving odd shift with strictly
more than 100 million digits for this ordering. The first entry reaches
the [EFF minimum](https://www.eff.org/awards/coop/rules).

The replay evaluated the expanded polynomial independently modulo
every prime through \(2^{24}\), obtaining the second power of two
by shifting the first by 72 bits. It separately checked the gcd with
the primorial through \(2^{20}\) using GMP. Another execution used
the sum of squares with separate powers at all primes \(1\bmod4\)
through \(2^{24}\). A prime \(3\bmod4\) cannot divide the sum of
squares since \(Xb\) is a power of two. These checks never require
expanding either prize label.

## Checking the award boundary and the cost of batching

The [EFF rules](https://www.eff.org/awards/coop/rules) accept **at least**
100,000,000 decimal digits. The [rotation grid](grid_affine_word_gaussian_grid.md)
starts at 100,000,001. Write \(A=a,\ B=b\) for the parent above and
\(N(h,r)=1+2r\,2^h+P\,2^{2h}\). At \(h=166096346\) all four choices
\(r=\pm A,\pm B\) are below the minimum. The next two shifts reach
exactly the minimum. At the first, both negative choices have divisor
5. At the second, the four choices \((-A,-B,B,A)\) have divisors
3,709, 41, 5 and 5 respectively.

| h | r | Decimal digits per candidate | Candidates checked |
|---:|---|---:|---:|
| 166,096,347 | B and A | 100,000,000 | 2 |
| 166,096,350 | B and A | 100,000,002 | 2 |
| 166,096,419 | A | 100,000,043 | 1 |

The [independent replay](grid_affine_word_gaussian_check.py) evaluated
the sum of squares modulo each of the 14,630,843 primes through
268,435,456 for each of these five numbers. All five survived. The
last three numbers already belong to the rotation grid. Its count
of 12,714,928 survivors uses the shallower cutoff of 262,144.

For scale, the rotation grid's generic density model at the deeper
cutoff uses \(p_h=34.56738/(\log P+2h\log 2)\), where the numerator
is the product of \((1-1/p)^{-1}\) over the trial primes. Treating the
five outcomes as independent gives \(1-\prod_h (1-p_h)\) of about
**one in 1.33 million**, counting both choices at each repeated h.
The prime density and independence assumptions for this family remain
unverified. Coprimality alone cannot establish either one.

All ten pairs are coprime. For \(j\ge h\), set \(x=2^h,\ k=2^{j-h}\),
\(u=2k(kr-s),\ v=k^2-1\). A common divisor of \(N(h,r)\) and \(N(j,s)\)
divides their combination \(k^2N(h,r)-N(j,s)=ux+v\). Multiplying
the first norm by \(u^2\) and substituting gives a multiple of that
divisor, \(C=u^2-2ruv+Pv^2\). The replay evaluates both norms modulo
C and checks that their joint gcd with C is one.

The [shared elliptic test](grid_affine_word_gaussian_orbit.md) for
the two original shifts uses a [664,385,758-bit modulus](grid_affine_word_gaussian_cost.md)
and updates two residues per step. The following measurements use
smaller inputs, three trials per method with rotating order, and
report median CPU milliseconds for deciding both numbers. FLINT
checked the results independently. The first pair uses the smaller
parent \(90923+128i\) and contains two primes. The other pairs use
the actual parent, the same shift difference of 72 as the original
candidates, and contain only composites.

| Shifts | Two Euler tests | Two elliptic tests | Shared elliptic test |
|---|---:|---:|---:|
| 79, 115 | 0.015 | 0.161 | 0.136 |
| 531, 603 | 0.584 | 3.247 | 4.695 |
| 2,059, 2,131 | 19.123 | 57.900 | 83.538 |
| 4,027, 4,099 | 109.960 | 289.943 | 434.043 |

The largest pair took 3.95 times as long in the shared implementation
as in two GMP Euler tests. The elliptic code uses a Python loop over
GMP arithmetic. The ratio measures these implementations on reduced
inputs. The full-size cost and GPU timings remain unmeasured.

## Exact primality criterion

For the original odd shifts and ordering described above, the criterion is
\[
 N\ \text{prime}\quad\Longleftrightarrow\quad
 3^{(N-1)/2}=-1\bmod N .
\]
Indeed \(P=1\bmod4\), \(N=5\bmod12\), and quadratic reciprocity
gives the required sign at a prime. Conversely the exponent
\(X(a+PX/2)\) has two-part X. A pass forces the order of three
modulo each prime divisor to contain \(2X\). Thus a composite N
would be \((1+2Xu)(1+2Xv)\) with positive integers u,v. This gives
\[
 u+v+2Xuv=a+PX/2.
\]
Since \(0<a<\sqrt X<X/2\), one has \(uv<(P+1)/4\), hence
\(uv\le(P-1)/4\). Consequently \(u+v\le uv+1\le(P+3)/4<X/2\).
But reducing modulo \(2X\) requires \(u+v=a+X/2\bmod 2X\),
a contradiction. The proof works for composite parents too.

For the two large shifts the two nonoverlapping parts of
\(3\)'s exponent are \(a2^h\) and \(P2^{2h-1}\), containing four
and eleven set bits respectively. Starting at the leading bit gives
the operation counts in the table. The sparsity saves multiplications
and still requires more than 332 million squarings per label.

## Testing the role of the parent

For each h below use all positive coprime a,b as specified above
with \(2^{h-1}\le P<2^h\). Keep parents and children with no prime
divisor through 257. Each child appears once since \(N\bmod X^2\)
recovers \(2aX+1\), then the leading coefficient recovers P and
hence b. A composite parent may have several representations.
The unit of observation is a child. FLINT and the Euler test agreed
on all 69,510 children whose parents passed the screen.

| h | Prime children of prime parents | Prime children of composite parents |
|---:|---:|---:|
| 17 | 43 / 155 | 2 / 15 |
| 19 | 142 / 605 | 41 / 173 |
| 21 | 532 / 2,234 | 199 / 940 |
| 23, held out | 1,769 / 8,082 | 1,022 / 4,696 |

The first three rows pooled gave 717/2,994 against 242/1,128.
On the fresh final row the difference was 0.125 percentage points,
or 0.165 standard deviations using the pooled two-proportion formula.
The statistic describes the comparison. Children related by shared
parents need not be independent.

## Conditional survival at one prime

For each odd trial prime p assume the two initial coordinates are
uniform modulo p. Model the knowledge that an ancestor is prime
by excluding its zero norms at unscreened primes, using independent
local samples. This assumption concerns a family of random inputs.
For the two fixed candidates the calculations above establish only
their finite divisibility checks.

At \(p=1\bmod4\), choose \(i^2=-1\bmod p\).
The two coordinates \(a+ib,a-ib\) are independent and uniform.
The parent and child forbid 0 and \(-1/X\) in **each coordinate**.
These two exclusions are disjoint within one coordinate. A parent
zero in the first coordinate can coexist with a child zero in the
second. The exact ratio of the child's conditional to unconditional
escape probabilities is
\[
 \frac{((p-2)/(p-1))^2}{((p-1)/p)^2}
 =\left(1-\frac{1}{(p-1)^2}\right)^2.
\]
At \(p=3\bmod4\) the parent is a single element of the quadratic
field. The corresponding ratio is
\[
 \frac{(p^2-2)/(p^2-1)}{(p^2-1)/p^2}
 =1-\frac{1}{(p^2-1)^2}.
\]
If the unconditional comparison already requires primitive
coordinates, remove the origin from its sample. The two ratios
become \(1-2/(p(p-1))\) and 1, respectively. Thus a single
nonvanishing parent condition at these primes cannot raise the
child's escape probability under either local law.

## Conditioning on three ancestors

Let \(h_1=9,\ h_2=45,\ h_3=h\). Put \(H_j=\sum_{k=1}^j h_k\)
and \(s_j=\sum_{k=1}^j2^{-H_k}\), with \(H_0=s_0=0\).
Then \(z_j=2^{H_j}(z_0+s_j)\). Write
\(r=|\{s_0,s_1,s_2\}\bmod p|\) and \(e=1\) if \(s_3\)
is new modulo p, zero otherwise. With \((T,d)=(p,2)\) or
\((p^2,1)\) in the two cases, the conditional escape probability
is \(((T-r-e)/(T-r))^d\). Exhaustive counts at all odd primes
through 97 verified this and the single-step formulas.

A gain over unconditional escape requires \(e=0\). Such primes divide
\[
 D=(1+2^h)(1+2^h+2^{h+45})<2^{2h+47}.
\]
At \(p=3\bmod4\) the log gain is at most \(1/(p^2-1)\), summing
to less than \(1/B\) for \(p>B=2^{24}\). At \(p=1\bmod4\)
it is at most \(2/(p-1)\). Put \(Y=2^{33}\).
For \(B<p\le Y\), partial summation using
\(\pi(t;4,1)\le t/\log(t/4)\) gives the first term below. Above Y
there are at most \((2h+47)/33\) distinct prime divisors of D.
[Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)

The log of the combined relative escape multiplier therefore satisfies
\[
 \log R\le
 \frac{2B}{B-1}\left(\frac1{\log(Y/4)}
      +\log\frac{\log(Y/4)}{\log(B/4)}\right)
 +\frac{2(2h+47)}{33Y}+\frac1B .
\]
At either h this gives **\(R<2.185\)**. This bound measures how much
conditioning on ancestral survival can help in the local product model.
It supplies no general estimate of the primality of a fixed descendant.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_gaussian.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_gaussian_check.py
~~~
