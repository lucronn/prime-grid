# The quartic root supplies the entire required even part

For the [archived quartics](grid_inspector_transfer.md) an **odd-order
witness alone** certifies primality. On six small prime controls a direct
formula search found zero witnesses among 1,305,600 pairs. A separate
bound excludes short formulas throughout the verification cycle. A cheap
source for the initial witness remains open. [Replay](grid_inspector_root.py)

## Reducing the required order

Put \(F=8Q,\ N=1+F^4\) for Q a nonempty product of the archived primes
from the previous construction. Check
\[
 y^Q=1\bmod N,\qquad
 \prod_{\ell\mid Q,\ \ell\text{ prime}}(y^{Q/\ell}-1)\ne0\bmod N .
\]
As in the previous certificate, some prime divisor sees order Q. If
every prime missed an odd component then its full power in N would
divide the relevant term, since the cofactor geometric sum is a unit
at that prime. Also F itself has order 8 at every prime divisor. Thus
one prime divisor is 1 modulo F. At prime N a witness exists by
cyclicity. Generating one by powering a seed to \((N-1)/Q=4096Q^3\)
still costs about 249 million squarings at the minimum sum.

Here is the needed extension of the split exclusion. Suppose
\(N=(1+aF)(1+bF),\ 1\le a\le b\). Then \(a+b=mF,\ ab+m=F^2\),
\(am<2F\). The case \(m=1\) violates \(ab\le F^2/4\), and \(m=2\)
would give \((a-F)^2=2\). Thus \(m\ge3\).
The integer \(r=am-F=(a^2-m)/F\) is below F and nonnegative,
by the first expression if \(m\ge F\), the second otherwise.
Apply the [same descent](grid_inspector_transfer.md) with
\(L=m^2-2\ge7\), now to \(F^2+r^2-LFr=m^3\).
The terminal pair \((x,-y)\) satisfies
\((x-y)^2+m^2xy=m^3\). For positive y, \(m\mid x-y\)
and \(1\le x,y\le m\), so \(x=y,\ m=x^2\).
Again \(F=xU_j+yU_{j-1}\) with \(j\le S+3\).

* When \(y=0\), \(x=d^3,\ m=d^2\). Squarefreeness of Q and
  \(m\ge3\) force \(d=2\). Thus \(Q=U_j,\ L=14,\ j>1\).
* When \(y=x\) and x is odd, \(L=x^4-2=-1\bmod16\).
  The U sequence repeats \(0,1,-1\) modulo 16. Hence
  \(U_j+U_{j-1}\) cannot equal \(F/x=8\bmod16\).
* When \(y=x\) and x is even, \(U_j+U_{j-1}\) is odd, so
  \(\nu_2(x)=3\). Also \(j>1\) since \(m<2F\).
  Then \(L+2=x^4\) has valuation 12.

In the first and last cases the previous recurrence identities give
\(\nu_2((F/x)^2-1)\le12+\lfloor\log_2(S+4)\rfloor\le41\).
But \(F/x>1\) divides Q and is therefore \(1\) or \(-1\bmod 2^{61}\).
This contradiction proves the exclusion.

## Direct formulas and reduced controls

The replay enumerated all possible smaller split divisors at the
15 nonempty subsets of \(3,7,31,127\), finding none. These smaller
parameters lie outside the proof's hypotheses. Seed powering certified
all five FLINT primes. Each single-factor removal failed the order test.

On each prime and the separate 311-bit quartic control the replay
tried ratios whose numerator and denominator independently take the form
\(d\sum_{i=0}^3 a_i F^i\), \(d\mid Q,\ a_i\in\{-1,0,1\}\).
After discarding zero and deduplicating each side the counts were
three times \(160^2\) and three times \(640^2\). Grouping by equal
Q-th powers tested every ratio. Direct powering agreed for the three
single-factor controls. This search covers a finite catalogue.

## A bound allowing different formulas at every step

Suppose an exact-minimum label containing \(P=2^{82589933}-1\) is
prime. At the P leaf of an odd-order certificate, \(z=y^{Q/P}\)
has order P. Squaring z returns to z after exactly 82,589,933 steps.
Call a state small if it equals \(A(F)/B(F)\), with nonzero denominator
and both polynomials of degree at most three with integer coefficients
of magnitude below \(2^b\).

Use \(K=\mathbb Q(\zeta_8)\), reducing \(\zeta_8\) to F.
For two small states separated by d steps write their lifts as
\(A/B,C/D\) in K. The norm of \(A^{2^d}D-B^{2^d}C\) is divisible by
N and has absolute value at most \(2^{4(1+(2^d+1)(b+2))}\).
If this exponent is below 332,192,811, the difference vanishes in K.
This adapts the [height argument](grid_heritage_rebase.md) to arbitrary
short jumps and individual quartic states.

Each lift has absolute logarithmic Weil height in bits at most \(b+2\)
by its integral coordinates and conjugate bounds. Its height is at least
\(1/4\). A nonintegral element has denominator ideal norm at least two.
For an algebraic integer the mean squared conjugate magnitude equals
the sum of squared coefficients in the integral power basis. That sum
is at least two since zero and the eight roots of unity cannot reduce
to order P. Thus a conjugate pair has magnitude at least \(\sqrt2\).

Let g be the largest admissible jump and w the bit length of \(4(b+2)\).
Link successive small positions with gaps at most g. Within each linked
group height doubles per elapsed step, so its span is less than w.
Every block of \(w+g\) positions has at least g large states, either
from a separating gap or since one group covers at most w positions.

| b | g | w | Minimum large states |
|---:|---:|---:|---:|
| 256 | 18 | 11 | 51,262,704 |
| 916,836 | 6 | 22 | 17,697,840 |
| 27,682,731 | 1 | 27 | 2,949,640 |

For the middle row allow a ratio of arbitrary multilinear polynomials
in all selected primes with 256-bit integer coefficients. Write
\(H=Q/P<2^{458267}\). Substituting \(P=F/(8H)\) and clearing \(8H\)
bounds each monomial before its coefficient by \(8H^2\) in the power
basis. At most \(2^{43}\) terms give the stated b. This bound concerns
representation of the cycle. An algorithm returning only a witness or
a final decision could bypass those states.

~~~sh
rtk proxy nice -n 19 env OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_inspector_root.py
~~~
