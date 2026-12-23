# A single short unit prefix for the generalized Fermat grids

## Protocol · December 21, 2026

For \(N=B^L+1,\ L=2^{23}\), with B even and coprime
to three, test the parity of the number of units in the
first \(\lfloor N/(3J)\rfloor\) positions, \(J=2L\).
This uses only \(1/J\) of the usual one-third interval.
The motivation is the order restriction on *every* prime
divisor, including factors above the deep screen. The
[earlier ledger](LEDGER.md) at the entries on six cubic
root decisions and diffusion on squarefree divisors
considered Fourier parity and 17 related intervals for
a different family. Here the goal is an exact scalar
on the existing [shift-four population](gfn_shift_four.md).

* Prove the scalar and check it by literal gcd counts at
  \(L=2\), multiples of eight through 256, and \(L=8\),
  even bases through ten, always skipping multiples of
  three. Continue the divisor check at L=8 through 32.
  Check primes separately, allow repeated factors, and
  include a case with insufficient two-part. No ranking
  sample, fit or physical labels enter this experiment.
* A pilot on dyadic grids of depths one to nine found
  no affine combination of all strictly shorter prefixes
  reproducing the desired bit on formal semiprimes and
  primes. At depths four to ten the obstruction involved
  just three rows. Try a single three-prime comparison
  against **arbitrary** functions of the shorter bits.
  Check every numerator for \(J=4,16,64,256,1024\) and
  all dyadic subprefixes plus edge cases at \(J=2^{24}\).
  Require verified primes above the physical 79-bit cutoff
  for a finite comparison. Separate necessary congruences
  from exact generalized Fermat inputs. Also challenge the
  dyadic sequence beyond that grid with a lifting argument.
* Test a linear streaming representation of the individual
  unit indicator in either binary direction. Seek an
  explicit invertible binary minor after screening through
  40 or 79 bits. Use direct gcd rows and binary elimination
  for smaller examples. Retire representations if even a
  single state exceeds a terabyte. Keep the cost of an
  implicit scalar separate from the cost of the full mask.
  No speed credit without an evaluator, independent proof
  and a matched total bill.

### Supplement after the first census

Eight collisions on the shorter grid occurred at L=2
and none in the first five eligible composites at L=8.
Check the L=8 grid also on multiples of four from 36
through 512 coprime to three. Retain only the cases
whose full distinct-prime list is certified by trial
division through 16,384 and at most one remaining prime
proved by FLINT. Leave the other cases out of the count.
This selected search can give an example, never a rate.

## Exact criterion

Write \(L=2^{2k-1}\), \(J=2L=4^k\) with \(k\ge1\).
Assume \(B>0\) even, \(3\nmid B\), and \(2J\mid B^L\).
This includes the current grids with \(k=12\). Every
prime q dividing \(N=B^L+1\) has
\(\operatorname{ord}_q(B)=2L\), so \(q\equiv1\bmod J\).
Also \(N\equiv2\bmod3\). Define
\[
 U_N(x)=\sum_{1\le m\le x} [\gcd(m,N)=1]\pmod2 .
\]
Then
\[
                U_N\big(N/(3J)\big)=[N\text{ prime}].
\]

Indeed, by inclusion-exclusion the left side is the XOR
of \(\lfloor (N/d)/(3J)\rfloor\) over the squarefree
divisors d of N. Write \(N/d=1+Jt\). Since \(J\equiv1\bmod3\)
and \(3\nmid N\), t is zero or one modulo three. Hence
\[
 \left\lfloor\frac{N/d}{3J}\right\rfloor
 =\lfloor t/3\rfloor\equiv t+[N/d\equiv2\bmod3]\pmod2 .
\]
The t terms with the inclusion-exclusion signs sum to
\(\varphi(N)/J\), an even integer. For at least two
distinct prime factors, \(J^2\mid\varphi(N)\). At a prime
use \(2J\mid N-1\). There are no proper prime powers,
as shown below. In the second term, toggling a prime
factor that is two modulo three pairs the two residues
bijectively, so the count is \(2^{\omega(N)-1}\).
The calculation permits repeated factors. No assumption
on the absence of large square divisors is needed.

For completeness, \(N=X^2+1\) with X even and positive
lies strictly between consecutive squares. If it were
an odd power \(Y^u,\ u\ge3\) odd, then \(X+i\) and
\(X-i\) are coprime in the Gaussian integers. A common
prime would divide \(2i\) and the odd norm. Unique
factorization and the odd-power bijection on the four
units give \(X+i=(a+bi)^u\). The imaginary part forces
\(b=\pm1\), with a even and nonzero. After normalizing
the constant term, that identity says
\[
      1+\sum_{j=1}^{(u-1)/2}(-1)^j
                \binom u{2j}a^{2j}=\pm1 .
\]
Reduction modulo four forces the positive sign. For
\(j\ge2\) the valuation of term j exceeds that of term
one by at least \(2(j-1)-v_2(j)>0\), using
\(\binom u{2j}/\binom u2=\binom{u-2}{2j-2}/(j(2j-1))\).
The first term cannot cancel. This proves the needed
special case of Lebesgue's theorem.

## All the strictly shorter prefixes on the next grid can agree

Consider the vector of parities \(U_N(cN/(3J^2))\)
for **every** \(1\le c<J\), with J as above. In the
larger family defined by the prime-divisor progression,
\(N\equiv2\bmod3\) and \(N\equiv1\bmod2J^2\), the
whole vector can be identical at a prime and a product
of three distinct primes. This covers arbitrary functions
of the vector. At physical J the vector has 16,777,215
entries. Actual equality \(N=B^L+1\) imposes further
conditions.

Take primes \(q_+,q_-,q_0\) respectively congruent to
\[
          1+J+2J^2,\qquad 1-J+4J^2,\qquad 1+J^2
          \pmod{6J^2}.
\]
These classes are coprime to the modulus. Their product
is \(1+4J^2\bmod 6J^2\), the same class used for a
comparison prime P. Dirichlet's theorem permits all
four primes to exceed any specified finite bound. One
may also prescribe \(N\equiv1\bmod2^a\) for any
\(a\ge 1+2\log_2 J\) by lifting the class of \(q_0\)
after fixing the other two primes. The prescribed
inverse of \(q_+q_-\) agrees with the original class
at \(2J^2\). Lift P to match as well. The sizes of the
primes in the chosen classes remain unrestricted.

For P the entry is \(\lfloor4c/3\rfloor\bmod2\).
For \(N=q_+q_-q_0\) use inclusion-exclusion over its
eight divisors. At the divisor \(q_+^i q_-^j q_0^k\)
with \(i,j,k\in\{0,1\}\), set \(t=i-j\) and choose
\(u\in\{0,1,2\}\) with \(2u\equiv k-t\bmod3\).
The divisor is congruent modulo \(6J^2\) to
\[
             1+Jt+2J^2u+3J^2(ij+k).
\]
To verify this reduce modulo three and modulo \(2J^2\)
separately. In the sum of floors the last term contributes
\(c\sum(ij+k)=6c\), even. The two choices giving t=0
cancel at each k. The other four contributions before
reduction modulo two are
\[
 \left\lfloor\frac{2cu}{3}+
                    \frac{c(t+1/J)}{3J}\right\rfloor .
\]
The perturbation is positive for t=1, negative for t=−1,
and strictly less than a third in magnitude. The four
floors therefore sum to
\[
 \lfloor2c/3\rfloor+0+\lceil4c/3\rceil-1+
                         \lceil2c/3\rceil-1
   = 2c+\lceil2c/3\rceil-2 .
\]
Its parity equals that at P. At c=J the exact prefix
separates the two by the same inclusion-exclusion proof.

### Arbitrarily many extra dyadic levels

Another comparison uses only two primes. For a chosen
positive H take the unique solution u modulo \(2^{H-1}\)
of
\[
       3u+1+(J/4)(6u+3)(6u+1)=0\bmod 2^{H-1}.
\]
There is one root modulo two and the derivative is odd,
so one lift succeeds at each step. For \(H=1\) take zero.
Choose primes q and r with respective residues
\(1+J(6u+3)\) and \(1+J(6u+1)\) modulo \(3J2^{H+1}\).
Their product is two modulo three and one modulo
\(J2^{H+1}\), by multiplying out the equation. Take
a prime P in that product class. For each \(0\le h\le H\)
the bit at \(N/(3J2^h)\) for \(N=qr\) differs from that
at P by bit h, counted from zero, of \(2u+1\) XOR
bit h of \(2u\). Thus all H shorter prefixes agree
and the original one differs. This comparison can use
any finite H, independently of the preceding grid.

## Binary rank of the unit mask on each screened composite

Set \(Z=\lfloor N/(3J)\rfloor\) at physical J.
Let \(b=40\) or 79 and assume every prime divisor of
a composite N exceeds \(2^b\). At each low-bit cut
\[
             b-2\le j\le6\,100\,000,\qquad D=2^j
\]
form the binary matrix of \([\gcd(Ds+c,N)=1]\) on
complete positive rows \(1\le s\le\lfloor Z/D\rfloor-1\)
and columns \(0\le c<D\). Its rank is at least
\(r=2^{b-2}\). This is a statement about representing
the individual summands, leaving the parity scalar open.

Let p be the least prime divisor and Q the number of
other distinct prime divisors. For each \(0\le a<r\)
restrict s by \(Ds+a\equiv0\bmod p\). This gives
consecutive parameters on a progression of step p,
of length
\[
              T\ge N/(6JDp).
\]
Indeed there are at least \(N/(3JD)-2\) complete rows
and restricting to one residue costs less than one
additional term after dividing by p. The main term
before halving exceeds six since \(p\le\sqrt N\).
No other one of the first r columns vanishes modulo p.
For every other prime q there are exactly \(r-1\)
forbidden residues of this parameter, one for each
column other than a. The step Dp is invertible at q,
and the column differences are smaller than q.
By inclusion-exclusion and the Chinese remainder theorem
the number of rows passing all these conditions is at
least
\[
 T\prod_{q\ne p,\ q\mid N}\left(1-\frac{r-1}q\right)-r^Q .
\]
For a subset of size m the integer rounding error is at
most \((r-1)^m\), even when the combined period exceeds
the number of parameters. Summing these errors gives
the stated \(r^Q\) bound.

Write \(w=\log_2 N>332\,000\,000\). Each product factor
is above \(3/4>2^{-1/2}\). The logarithm of the main
term divided by \(r^Q\) is therefore above
\[
       w-\log_2 p-j-27-(b-3/2)Q.
\]
For \(Q<2048\) use \(\log_2 p\le w/2\). Otherwise
\(\log_2 p\le w/2048\) and \(Q\le w/b\), giving a
lower bound \((1.5/79-1/2048)w-j-27>0\).
Thus each a has a row with the sole zero at a in the
first r columns. The resulting square minor has zero
diagonal and ones elsewhere. Squaring it in characteristic
two gives the identity because r is even.

Any product of binary-digit linear maps representing the
indicator over a characteristic-two field in either natural
direction has dimension at least this rank across each
of those cuts, by matrix factorization. At 40 bits this
requires at least 32 GiB for a dense binary vector. At 79
bits even one such vector requires \(2^{74}\) bytes.
Only the shallow census has actually been carried out at
scale. The second bound is conditional on completing the
deeper screening. Sparse or implicit calculations of the
sum and different digit orders are outside the bound.

## Checks, costs and next step

The [checker](gfn_third_prefix.py) matched the bit on
33 reduced inputs, including ten FLINT primes, with
2,476,754 literal gcd comparisons over 26 of them.
Dropping the divisibility by \(2J\) fails already at
\(B=2,L=2,N=5\). A first control expected the prefix
at half the length always to be even. It failed at
1,025 and 53,825, both with a repeated factor. The
original bit was correct. Eight actual composites at
L=2, including 65, passed all three shorter parities.
The five eligible composites at L=8 and the 29 extra
certified composites in the supplement had no such
collision. Five supplementary inputs were prime and 46
were left unresolved by the specified support check.

All 1,359 small comparison numerators and 2,061 positions
on the physical grid matched their comparison primes.
The latter included the first and last 1,024 numerators
and all powers of two. The three comparison factors were
604462923318113486241793, 604462959346910471651329 and
604462919658938772226049, each above \(2^{79}\).
The separate two-prime example matched 64 additional
dyadic levels. At the exact prefix all pairs separated.
FLINT verified the comparison primes. All fifteen scaled
rank cases using ten primes gave full binary rank, with
372 independent rows. An initial six-prime control
failed the sufficient row count inequality.

The direct length at 100 million digits exceeds
\(2^{332\,192\,780}\), despite the \(2^{24}\)-fold
reduction. The [whole-grid projection](gfn_progression.md#matched-prices)
lowers the original budget of 1,653,856 full tests to
1,586,684. Even granting the entire T4-year to this
scalar gives under 19.9 seconds per input before screening,
proof and independent replay. The result is an exact
criterion with no competitive evaluator. Against the
112,281.722 projected T4-years at nominal 50% odds with
the stated supply, density, recovery and incident assumptions,
this gives 0% time credit and 1.0000× speedup. An open next test is
a direct formula for the scalar at the actual equality
\(N=B^L+1\) that avoids materializing the unit mask.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u gfn_third_prefix.py
~~~

The final run used .34 CPU / .38 wall seconds on one
low-priority M4 thread, peak RSS 33,996,800 bytes.
The two exploratory binary eliminations used .26 CPU
seconds. The initial controls and the earlier successful
run used another .75 CPU seconds. No GPU, cloud use or
target primality test.
