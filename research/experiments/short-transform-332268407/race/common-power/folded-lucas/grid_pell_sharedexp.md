# One exponent for a batch of Pell labels

One common power and a gcd recovered all five primes in 256 reduced
labels. Batches of eight took about 26 times the individual test time
in one run. A counting argument gives the following lower bounds for
the shared odd exponent D when using the entire odd group order to
guarantee a hit. The bounds already allow free removal of the square
multiplier, one fixed sign factor, all prime powers through \(2^{32}\),
and all powers at primes through 65,536.

| Screened grid | Unresolved labels | Lower bound on \(\log_2 D\) | Lower bound per label |
|---|---:|---:|---:|
| Original | 8,357,520 | 925,423,596,785,010 | 110,729,450 |
| Wheel | 27,462,784 | 2,545,567,492,795,426 | 92,691,530 |

These bounds apply to divisibility of candidate group orders. A base
with substantial additional order cancellation can change the cost.
[Replay](grid_pell_sharedexp.py) · [Original and wheel masks](grid_pell_normbands.md)

## Exact test and measured orders

Use \(u_i=u_0+di,\ 0\le i<T=2^{25}\) with the respective progression
and power s. Write
\[
 b_i=2^su_i,\quad h_i=11u_i^2,\quad A_i=22b_i^2=4Rh_i,\quad
 F_i^\pm=A_i\pm1,\quad \kappa_i=h_i F_i^-F_i^+,
 \quad N_i=1+2^{2s+2}\kappa_i .
\]
Take \(D=\operatorname{lcm}_{i\in I}\kappa_i\) over a batch I.
The \(\kappa_i\) are odd. Then
\[
 \gcd\left(\prod_{i\in I}N_i,\ 5^{2^{2s+1}D}+1\right)
                  =\prod_{\substack{i\in I\\N_i\ {\rm prime}}}N_i .
\]
At a prime label the exponent is an odd multiple of the Euler exponent.
Conversely any odd prime in the gcd has order of five divisible by
\(2^{2s+2}\), so the [proper divisor exclusion](grid_pell_six.md)
forces it to be the entire label. No other label can contain it.
This replaces the [product of Euler hits](grid_pell_collective.md)
with a longer single power.

For \(s=80,\ u_i=1+10i,\ 0\le i<256\), FLINT and the individual
and batch tests found primes at indices 17, 116, 209, 220 and 234.
The timings include forming the exponent, product and gcd in each
batch and vary with machine load.

| Batch size | Mean exponent bits | CPU ms in one run |
|---:|---:|---:|
| Individual | — | 11 |
| 2 | 937 | 27 |
| 4 | 1,700 | 87 |
| 8 | 3,219 | 287 |

The special ratio offered by this factorization satisfies, modulo N,
\[
      V=\frac{A-1}{A+1}=(2A-1)^2
                    =\left(\frac{A-1}{A}\right)^4.
\]
Indeed \((2A-1)^2(A+1)-(A-1)=2N\) and
\((A-1)^2+(2A-1)A^2=N\). At a prime label A and \(A-1\)
are squares. For two use \(N=1\bmod8\), and for odd factors use
reciprocity and \(N=1\bmod A(A-1)\). Thus V is always an eighth
power and lacks the full two-part of the required order.

For \(u_i=1+10i,\ 0\le i<2048\), I measured the actual odd orders
of both bases at each prime label. For each prime p the replay
raises the base by the two-part of \(p-1\), then removes a prime
factor of the odd part whenever the shorter exponent still gives one.
It checks both the final power and the failure on division by
each remaining prime factor. All LCMs below are over the primes only.

| s | Prime labels | V a sixteenth power | Bits in LCM of \(\kappa\) | Odd order LCM bits for 5 | Odd order LCM bits for V |
|---:|---:|---:|---:|---:|---:|
| 4 | 172 | 84 | 13,761 | 13,746 | 13,761 |
| 8 | 135 | 69 | 12,881 | 12,881 | 12,876 |
| 12 | 126 | 60 | 14,125 | 14,118 | 14,122 |

In all 866 base and prime combinations, the quotient of \(\kappa\)
by the actual odd order failed to contain either entire sign factor.
The sample gives no guarantee of such behavior at prize size.

## Counting repeated factors on the full progressions

Fix one sign. Write \(G_i=F_i^\pm\) after removing all factors at
primes dividing d. On the original progression \(d=10\), and
\(F_i^\pm\) are coprime to ten. The wheel construction ensures
only a factor of at most nine can be removed. Indeed all its prime
divisors other than three are avoided in both sign factors, and
\(\kappa_i=18\bmod81\). Thus
\[
 G_i>2^b,\qquad b=110730936\ \text{(original)},\quad
 b=110730932\ \text{(wheel)} .
\]
For the first inequality use \(22u_i^2>2^{64}\).
For the second, \(F_i^\pm>2^{15B+6}\) with \(B=7382062\).

For any subset I of n indices let \(J=\operatorname{lcm}_{i\in I}G_i\).
There is an integer divisibility
\[
 \prod_{i\in I}G_i\quad\bigg|\quad
 J\,((T-1)!)^2\prod_{k=1}^{2T-3}(2u_0+kd).
\]
To see it, fix a prime power \(q^e\) dividing some \(G_i\). Here
q is odd and coprime to \(22d\). The possible \(u_i\bmod q^e\)
are two opposite unit roots of a quadratic. Each class yields a
single residue for i. Repetitions within a class cost at most
\(\lfloor(T-1)/q^e\rfloor\) extra occurrences, charged to one
factorial. If both classes occur, take an index from each. Their
sum k gives \(q^e\mid2u_0+kd\). This accounts for the one remaining
occurrence beyond the single allowance in J. Summing over e proves
the divisibility.

The terms \(2u_0+kd\) are below \(2^t\) with \(t=32\) on the
original progression and \(t=B+2\) on the wheel. It follows that
\[
          \log_2 J > nb-50(T-1)-(2T-3)t .
\]

## Allowing free factors and individual corrections

Let \(\Lambda\) be the LCM of all integers through \(2^{32}\)
and the largest power below \(2^{48}\) at each prime through 65,536.
This covers every power at those small primes occurring in either
sign on either progression. To check this, lift the simple roots of
\(22\cdot 2^{2s}u^2\pm1\) to the first power of q at least \(2^{48}\).
For \(q\nmid d\) the unique corresponding index modulo that power
lies outside \([0,T)\). The replay checked 12,954 lifted roots on
the original grid and 9,366 on the wheel, checking completeness
by the quadratic character. It checks primes dividing d directly.
The primes two and eleven cannot divide a sign factor.

We have
\[
 \log_2\Lambda\le 2^{33}+48\cdot6542 .
\]
Each prime contributes at most one new power between k and \(2k\).
Its extra factor divides \(\binom{2k}k\), by the factorial valuation
formula. Iteration from \(k=1\) proves the first summand.

Subtracting this cost from the lower bound on \(\log_2 J\) gives
the table for either fixed retained sign. The bound applies whenever
\(F_i^\pm\mid D\Lambda\) at every selected index. Free factors are
an allowance for the purpose of the bound. The exact batch test
uses the unrestricted LCM unless cancellations are proved.

More generally suppose \(F_i^-F_i^+\mid D\Lambda K_i\), allowing
arbitrary individual positive multipliers or order reductions \(K_i\).
For each sign J divides
\(D\Lambda\prod_i\gcd(K_i,F_i^\pm)\).
The two sign factors are coprime, so if H denotes the lower bound
in the corresponding row,
\[
               2\log_2 D+\sum_{i\in I}\log_2 K_i>2H .
\]
Thus even dropping one entire sign chosen independently at **each**
index leaves \(\log_2 D>H-55365469n\) since
\(F_i^\pm<2^{110730938}\). To keep D below
\(2^{332192812}\), the required mean \(\log_2 K_i\) exceeds
221,458,821 on the original mask and 185,383,037 on the wheel.
These constraints concern one common exponent justified at every
index by the divisibilities above. A test with multiple distinct
powers or different certificates can bypass that requirement.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_pell_sharedexp.py
~~~
