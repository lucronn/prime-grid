# What the exclusion table leaves hidden

In the [progression grid](grid_reciprocal_flat.md) there are 2,682,941
prime coordinates from 100 million through 150 million. Give a selector
all the coordinates outside that band, all offsets and the complete
prime-by-offset exclusion table. Allow adaptive queries of individual
coordinates inside the band. With the dense powering cost and binary
feedback defined below, leaving **2,663 coordinates hidden** puts the
chance of success in a year below **49.996155%**. If the query budget
counts even columns whose values were exposed by the table as
unqueried, leaving **3,752 unqueried** suffices for a bound below
**49.999757%**. [Replay](grid_reciprocal_flat_bounds.py)

| Information still missing | Upper per nominated pass | One-year upper |
|---|---:|---:|
| 2,663 hidden values | 0.001369758 | 49.996155% |
| 10,000 hidden values | 0.000364879 | 13.318079% |
| 100,000 hidden values | 0.000036505 | 1.332419% |
| 3,752 unqueried columns | | 49.999757% |
| 10,000 unqueried columns | | 14.945732% |
| 100,000 unqueried columns | | 1.347085% |

The first three bounds hold conditionally on the table and the
coordinate answers on the simulated path. The last three average
over the random table. The thresholds are where these particular
upper bounds cross 50%. At 2,662 hidden or 3,751 unqueried the
corresponding estimates exceed 50%, leaving the actual rates open.

## Information and cost model

Use \(N=332192810,\ X=2^N,\ T=5000\) and the certified step
\(q\) built from 216,697 different 512-bit primes. Let \(W=P_y\)
be the first primorial with \(qW\ge X\). Thus
\[
 153330000<y\le153530000,\quad
 X\le qW<2^{28}X,\qquad C=W/\varphi(W)<33.572259.
\]
The [step calculation](grid_reciprocal_flat.py) brackets y. The
finite estimate for C is given below. Fix the 64-bit prime v and
all 50,000 independent offset proposals \(0\le t_i<v\), sampled
in advance. For z uniform modulo W define
\[
 U=-z-vq^{-1}\bmod W,\qquad c_i=(z+t_i)v^{-1}\bmod W,\qquad
 n_{i,d}=1+q(c_i+Wd),\quad 1\le d\le T.
\]
Represent residues by their least nonnegative values. The public table
contains every bit \([t_i\equiv U\bmod p]\) for \(p\mid W\). Accept
exactly the rows with no such match. Every
prime divisor of an accepted label exceeds y.

The selector knows q, v and the above public information. A coordinate
query returns \(U\bmod p\). Each test of a proposed label returns only
pass or fail. The one-factor test requires an element of order r modulo
every prime divisor, where r is any prime factor of q. Consequently
every prime divisor of a passing label is 1 modulo r. The estimate also
covers exact prime replies. The only information about the hidden
residues available to selection comes through those bits and queries.
Timing, actual modulus widths, wrap counts and intermediate values
are private to the evaluator.
[Common powers and feedback model](grid_reciprocal_star.md)

Pay for a whole batch before using any reply from it. Use an integer
modulus divisible by all its labels. The binary powers include the
exponents \(q/r\) and W. Each squaring reads and writes a dense residue
at 320 billion bytes per second, with 365 days available. This gives
a resource bound for this implementation. It leaves open methods
working directly with the unobserved translation or with other
representations of the powers.

Fix the selector's coins and simulate the path giving negative
answers to every test, enforcing the query cap. This fixes all choices
up to any first pass. Fix the coordinate transcript on that path,
without conditioning on actual failed tests. Every adaptive query
was determined by previous answers. We can therefore treat the
remaining unqueried prime coordinates as independent uniforms subject
only to their own table columns.

## Conditional sieve

A column with any exclusion gives away its coordinate. In a column
with zero exclusions the unknown residue avoids exactly
\(u_p=\#\{t_i\bmod p\}\le50000\) residues. Let L count the unknown
coordinates, choosing any L of them and granting additional coordinates
if needed. Work with \(2000\le L\le100000\). Write
\[
 K=\prod_{p\ {\rm hidden}}p,\quad J=W/K,\quad
 \alpha=\prod_{p\ {\rm hidden}}(1-u_p/p),\quad
 M=10^8,\qquad \mu=L/2000.
\]
For a fixed selected address its c has the form \(c_0+Jx\),
\(0\le c_0<J,\ 0\le x<K\). The map from the hidden coordinates
to the residues of x is a bijective affine change modulo each hidden
prime. Thus x is uniform over \(\alpha K\) admissible values, with
\(u_p\) forbidden residues at each hidden p.

Set
\[
 \log Z=\tfrac{L}{2}\big(\log M+\log(1-1/2000)\big)-\mu-13\log2 .
\]
Use natural logs. Sieve all the forbidden classes at hidden primes.
In addition sieve one root of \(n_{i,d}=0\bmod p\) for each prime
\(p\le Z\) outside \(qW\), omitting primes 1 modulo any prime
factor of q. This is one root since the step is \(qJ\).
Every pass survives. For prime labels this also follows from
\(n_{i,d}>X>Z\).

Let \(\nu(p)\) be the number of roots, extended multiplicatively on
squarefree indices. For indices f supported on the sieving primes put
\(h(f)=\prod_{p\mid f}\nu(p)/(p-\nu(p))\), and
\(G=\sum_{f\le Z}h(f)\) on those squarefree indices. The Selberg
upper weights have modulus at most one and quadratic main term \(1/G\).
Expand their square over the entire interval of K lifts. Two indices
f,g have at most \(\nu(f)\nu(g)\) common root classes modulo their
lcm. The count of each class differs from its main term by at most one.
[Weight identities](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)

Grouping each f by its part supported on K gives
\(\sum_{f\le Z}\nu(f)\le Z\prod_{p\mid K}(1+u_p/p)\le Ze^\mu\).
After dividing by the admissible count the upper bound is
\[
 \Pr(\text{pass})\le \frac1{\alpha G}+
       \frac{Z^2e^{2\mu}}{K\alpha}\le\frac1{\alpha G}+2^{-26}.
\]
Here \(K\ge M^L\) and \(\alpha\ge(1-1/2000)^L\). Including the
hidden columns in the sieve also accounts for their effect on G.

### Bounding the harmonic sum

Let \(R_W(x)=\sum_{j\le x,\ (j,W)=1}1/j\). Restoring excluded prime
powers in j costs at most C, so \(CR_W(x)\ge\log x\) for every
\(x>0\). A more precise estimate for \(2^{2000}\le x\le Z\) is
\[
                          CR_W(x)\ge\log x+18.4 .
\]
To verify it, truncate inclusion-exclusion at order 49, an odd order
giving a lower bound. For \(a\mid W\), replace the harmonic number
\(H_{\lfloor x/a\rfloor}\) by \(\log(x/a)+\gamma\). Its absolute
error is at most \(2a/x\), including \(a>x\), by the usual integral
bounds on \(H_j-\log j-\gamma\). After the factor \(1/a\) the sum of
endpoint errors is at most \(100y^{49}/2^{2000}<2^{-600}\).

Restore the discarded part of this formal logarithmic expansion.
Since \(\sum_{p\mid W}1/p\le\log C<4,\ \log y<20,\ \log Z<10^6\),
its absolute size is at most
\[
 \sum_{j\ge50}\frac{4^j}{j!}(10^6+1+20j)
 \le 2\frac{4^{50}}{50!}(10^6+1001)<2^{-90}.
\]
The full expansion equals
\((\log x+\gamma+\sum_{p\le y}\log p/(p-1))/C\).
Counting the prime factors of \(y!\) with multiplicity gives
\(\sum_{p\le y}\log p/(p-1)\ge\log(y!)/y\ge\log y-1\).
Even after both errors, \(\gamma+\log y-1\) supplies the stated bonus.

For the one-root primes the sum of h through x dominates the harmonic
sum restricted to their powers. Indeed, grouping integers by their
radical and removing the size cutoff inside a group gives a factor
\(1/(p-1)\) at each prime. Excluding the factors of q and the exceptional
classes 1 modulo r from \(R_W\) costs at most
\[
 \frac q{\varphi(q)}
 \exp\left(\frac{216697(1+\log Z)}{2^{511}}\right)<1+2^{-470},
\]
by summing \(1/(jr)\) at possible primes \(1+jr\).
[Harmonic grouping](grid_circle_windows.md#probability-that-a-window-works)

Now view \(\alpha h(a)\) over divisors \(a\mid K\) as a probability
distribution. It includes each p independently with probability
\(u_p/p\). Thus
\[
 \mathbb E\log a
 \le \sum_{p\mid K}50000\,\frac{\log p}p
 \le\mu\log M .
\]
In \(\alpha G\), apply the one-root estimate through \(Z/a\) for each
a, using the 18.4 bonus when \(Z/a\ge2^{2000}\). For \(a>Z\) the
lower bound \(\log(Z/a)\) is negative and valid. By Markov's inequality
the probability of losing the bonus is at most
\(\mu\log M/(\log Z-2000\log2)\). This decreases with L and leaves
more than 18.3 on average even at 2,000. Therefore
\[
 \Pr(\text{pass})\le h_L=
 \frac{33.572259(1+2^{-470})}{A L+B}+2^{-26},
\quad
 \begin{aligned}
 A&=(1/2-1/2000)\log M+\tfrac12\log(1-1/2000)-1/2000,\\
 B&=18.3-13\log2 .
 \end{aligned}
\]

## How many tests fit in a year?

For one pair of distinct addresses define
\(\Delta=(t_j-t_i)v^{-1}\bmod W\). Then \(c_j-c_i=\Delta-wW\)
for \(w=0,1\), with each branch an interval in \(c_i\) and hence
in its lift x. Their gcd divides
\[
 D_w=\Delta-wW+(e-d)W,\qquad |D_w|<(T+1)W<2^{221460684}.
\]
Indeed a label is coprime to q. For different offsets \(\Delta\ne0\)
because \(v<W\). For equal offsets and different d,e the gcd is
one, since \(|e-d|<y\). Repeated copies of the same address are
counted once.

For each nonzero \(D_w\) and divisor f coprime to \(qW\), membership
in branch w and divisibility of the first label by f have joint
probability at most
\[
 1/f+\delta,\qquad
 \delta=\prod_{p\mid K}\frac{1+u_p}{p-u_p}<2^{-10L}.
\]
This time full inclusion-exclusion is cheap to bound. Each term
specifying residues at some hidden primes together with the class
modulo f costs at most one rounding error on the branch interval.
Their number is \(\prod_{p\mid K}(1+u_p)\). Divide by \(K\alpha\)
and bound the interval fraction in the main term by one.

If the gcd reaches \(2^{1000}\), either it has a prime divisor at
least that large, or it has a divisor between \(2^{1000}\) and
\(2^{2000}\) by multiplying smaller factors until the threshold.
For the first case charge
\(221460684(2^{-1000}+\delta)\) per branch. In the second case,
the sum of the reciprocal terms is bounded by
\[
 2^{-250}\prod_{\substack{p\mid D_w\\p>y}}(1-p^{-3/4})^{-1}
 < 2^{-241}.
\]
Each term uses \(1/f\le2^{-250}f^{-3/4}\). For the product, there
are at most \(221460684\log 2/\log y\) distinct relevant primes,
and each contributes at most \(y^{-3/4}/(1-y^{-3/4})\) to its
natural log. Add at most \(2^{2000}\delta\) for rounding. Summing over
both branches of every pair among the first 366 distinct choices
bounds the chance of any gcd reaching the threshold by \(2^{-220}\).

The two binary powers use at least \(D=N-513=332192297\) squarings
combined since \(qW\ge X\) and \(r<2^{512}\). The total log width
available for 366 labels, including an allowance for rounding down
to whole bytes in each contributing batch, is at most
\[
 \left\lfloor\frac{8\cdot320\cdot10^9\cdot365\cdot86400}{2D}\right\rfloor
    +8\cdot366=121514199267 .
\]
Assign every address to its first batch. The product of the contributing
moduli is a multiple of the lcm of the covered labels. Prime by prime,
the log width lost in passing to their lcm is at most the sum of their
pair log-gcds. Outside the small exception this leaves more than
\(366N-1000\binom{366}2>121514199267\) bits. Hence a union bound
on the first 365 distinct choices plus the overlap exception gives
\(365h_L+2^{-220}\) for success. This also covers paths with fewer
choices and batches of arbitrary size.

## When the query budget counts columns already exposed

Let s denote the number of columns left unqueried in the band
and let R count columns whose table already reveals the coordinate.
At least \(s-R\) values remain hidden. Given the offsets, R is a sum
of independent indicators with mean m and variance at most m, where
\[
 m\le50000\sum_{10^8\le p\le150000000}1/p < m_*=1088.648 .
\]
For the tabulated \(3752\le s\le100000\), put \(k=s-2000>m_*\).
Charge the upper tail \(R>k\) by the Chernoff bound
\(\exp(k-m_*-k\log(k/m_*))\).

On \(R\le k\) use \(L=s-R\). Write \(D_0=A(s-m)+B\).
The reciprocal term expands exactly as
\[
 \frac1{A(s-R)+B}
 =\frac1{D_0}+\frac{A(R-m)}{D_0^2}
   +\frac{A^2(R-m)^2}{D_0^2(A(s-R)+B)}.
\]
The expectation of the linear term restricted to \(R\le k\) is
nonpositive. For the last term use \(A(s-R)+B\ge2000A+B\).
Substituting \(m_*\) for m increases the resulting upper bound. This
gives the last three entries in the table after adding the tail.

## Finite checks

The replay starts with the exact product ratio through 65,536.
It sieves the remaining primes in blocks and sums the floors of
\(2^{63}/(jp^j)\) for \(j=1,2,3\). Add three units per prime for
rounding. The tail in the natural logarithm is at most
\(1/(4\cdot65536^3)\) by telescoping the bound \(1/(4p^3(p-1))\).
This gives \(C(153530000)<33.572259\) over 8,631,583 primes.
The first-power sum on the query band, rounded up, gives the bound
on \(m_*\). [Earlier segmented calculation](grid_radial_forecast.py)

For \(q=101,\ W=30030,\ v=17\) and offsets \(0,2,5\), hide the
zero-exclusion columns 7, 11 and 13. Sixteen experiments enumerated
16,016 lifts. Exactly 5,120 satisfied the hidden table, 3,221 survived
the combined sieve through 99 and 1,701 were prime. Direct counts
agreed with the residue classes in all cases. The control verified
the Selberg quadratic main term and its endpoint error using exact
rational arithmetic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_flat_bounds.py
~~~
