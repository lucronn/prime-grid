# How early can the midpoint trace give a decision?

For the [shifted viewer labels](grid_record_neighbor.md) let
\[
 p=110564921,\quad s=111062969,\quad D=2^p,\quad P=D-1,\quad
 H=2^s,\qquad N=Ha^2P^2-1.
\]
Here \(p\) is prime. No assumption on primality of \(P\) is needed.
After startup the current test uses \(s+2p-1=332192810\) dependent
squarings. A 110,000-fold cut would leave 3,019.

Three bounds apply at a **prime** label.

* Starting from a variable admissible trace, a nonzero polynomial
  identity that succeeds for every start needs multiplication depth
  at least **332,192,809** from the startup value.
* For a uniformly sampled admissible seed, the probability that
  **any** earlier signed three-trace comparison succeeds is below
  \(2^{-110564854}\). The three positions and signs can be selected
  after seeing the data.
* Even if an odd power index can be chosen after learning the exact
  order of the seed, charging only its minimum powering depth, a
  full-order projected seed cannot save one layer. The chance of a
  saving of at least 512 layers anywhere in \(2^{64}\) uniform trials
  per label on all 6,755,802 survivors is below \(2^{-168}\).

The probability statements concern uniform seeds. The short fixed
list of \(d\)'s in the [viewer calculation](grid_record_neighbor.md)
is selected arithmetically. Its order distribution at the actual
labels is unknown. [Replay](grid_record_early.py)

## The variable seed and its exact support

Use \(V_r(z+z^{-1})=z^r+z^{-r}\). Choose \(d\) uniformly modulo a
prime \(N\) subject to \(d\ne0\) and \((d^2+4\mid N)=-1\).
Set \(u=d^2+2\), \(X=V_{a^2}(u)\) and
\(x_i=V_{2^i}(X)\). The norm-one group in \(\mathbf F_{N^2}\) is
cyclic of order \(N+1\). A uniform nonsquare \(z\) in this group
gives exactly the same distribution of \(u=z+z^{-1}\).
Indeed \(z^{(N+1)/2}=(u+2\mid N)=-1\) and the discriminant
\(u^2-4\) is nonsquare, so \(u-2\) is a nonzero square. Each
\(u\) has two choices of \(d\) and two inverse roots \(z\).

The element \(y=z^{a^2}\) is uniform among the nonsquares in a
cyclic group of order \(HP^2\). Its order has two-part \(H\).
Passing to \(X=y+y^{-1}\) identifies inverse pairs. Consequently
\(X\) is uniform on exactly
\[
               M=HP^2/4=2^{332192809}(1-2^{-p})^2
\]
values, precisely the distinct roots of the monic polynomial
\(V_M(X)\), since \(y^M\) has order four. Also
\(w=-y^{H/2}\) is uniform in the group of \(P^2\)-th roots of unity.
The two signs of the lift from a trace give inverse elements, which
have identical orders. The quantity \(W=\operatorname{ord}(w)\) is
the odd part of the order of \(y\).

## Other terminal identities

A polynomial in \(X\) of degree \(L\) that is nonzero as a formal
polynomial over \(\mathbf F_N\) can vanish on at most \(L\) starts.
For an expression in earlier values \(x_i\), substitute
\(V_{2^i}(X)\) before measuring its degree. Multiplication depth
\(c\) from \(X\) with arbitrary field constants, additions and
scalar multiplications gives degree at most \(2^c\). Thus any one
nonformal equality has probability at most \(2^c/M\), and a
universal one requires \(c\ge\lceil\log_2 M\rceil=332192809\).

The same bound allows up to \(Q\) adaptive equality tests per
path and \(b\) extra bits of arbitrary seed information, with the
probability multiplied by at most \(Q2^b\). For each fixed string
of bits follow the path answering all formal identities true and
all nonzero polynomials false. A first departure must be a root of
one of the at most \(Q\) nonzero polynomials along that path.
This bounds decisions that require such a departure, including
selection of a successful nonformal relation. A constant identity
that already encodes a primality answer in its coefficients is
outside this argument. A nonconstant polynomial change of seed
followed by a finite-order trace equation stays nonformal.

## Every earlier triple at once

Consider any \(0\le i<j'<k'\), either sign \(\sigma\), and
\[
         x_i^2+x_{j'}^2+x_{k'}^2-\sigma x_i x_{j'}x_{k'}=4.
\]
Factoring as in the [trace test](grid_record_neighbor.md) shows
that, for some choice of both signs,
\[
     y^{2^i m}=\sigma,\quad
     m=2^k\pm2^j\pm1,\qquad k=k'-i,\quad j=j'-i .
\]
Since \(m\) is odd, the negative sign requires \(i=s-1\) and the
positive sign requires \(i\ge s\). In either case \(W\mid m\).
Thus all earlier triples use \(0<j<k<2p\). This already requires
the first index to reach \(s-1\) for a signed order certificate.

For fixed \(m\), the exact probability of \(W\mid m\) is \(1/L\)
with \(L=P^2/\gcd(P^2,m)\). For prime \(p\ge5\) and these indices,
\[
                             L>2^{p-10}.                            \tag{1}
\]
Since there are fewer than \(8p^2<2^{57}\) choices, the union
bound gives \(2^{-110564854}\). For comparison the single choice
\(m=2^p-2+1=P\) reaches exactly \(1/P\) of starts.

### Proof of (1)

Write \(m=2^k+\epsilon 2^j+\delta\) with \(\epsilon,\delta=\pm1\).
Since \(0<m<P^2\), the integer \(t=Lm/P^2\) satisfies
\(0<t<L\), \(\gcd(t,L)=1\), and \(L>1\) is odd.
Suppose \(\ell=\lceil\log_2 L\rceil\le p-10\).
If \(j\ge\ell+1\), reduction modulo \(2^{\ell+1}\) gives
\(t=\delta L\) modulo that power, impossible. Thus \(j\le\ell\).

Put \(h=2p-k,\ C=2^h,\ \Delta=tC-L\). The estimates
\(m<2^{k+1}\) and \(D^2/P^2<2\) give \(tC<4L\), hence
\(1\le h\le\ell+2\). The integer \(\Delta\) is odd. From
\[
      \Delta D^2=tC(2D-1)+LC(\epsilon 2^j+\delta)
\]
one obtains
\[
 1\le|\Delta|\le8L/D+2LC2^j/D^2,\qquad
 |\Delta|\le 3LC2^j/D^2,\qquad t/2^j<12 L^2/D^2.
\]
For the middle bound absorb the first term using \(8L/D\le1/128\).
For the last, combine \(C2^j\ge D^2/(3L)\) with \(tC<4L\).

Let \(r=\lfloor(\ell+6)/h\rfloor\ge1,\ B=C^r\), and
\(S_r=\sum_{i=0}^{r-1}(\delta C)^i\).
Then \(2^{\ell+6}/C<B\le2^{\ell+6}\) and
\(|S_r|\le2B/C\). In particular
\[
 \frac{t}{B}<1/16,\qquad
 \frac{|\Delta S_r|}{B}\le6L2^j/D^2,\qquad
 \frac{|\Delta S_r|}{2^j}\le6LB/D^2.
\]
Together these inequalities imply
\(t+|\Delta S_r|<\min(B,2^j)\).
But \(L=\delta t\bmod2^j\), so multiplying
\(\Delta=t(C-\delta)\bmod2^j\) by the geometric sum gives
\(\Delta S_r=-\delta t\bmod\min(B,2^j)\).
The equality holds over the integers. Since \(\gcd(\Delta,t)=1\),
we have \(|\Delta|=1\) and \(L=tC-\Delta=-\Delta S_{r+1}\).
Thus \(L\mid 2^{2h(r+1)}-1\).

Every prime divisor of \(L\) divides \(2^p-1\), so the order of two
there is \(p\). This would give \(p\mid2h(r+1)\), impossible
because \(p\) is an odd prime and \(h,r+1\le\ell+7<p\).
This proves (1).

## Controlling the index

Allow an arbitrary positive odd \(b\), even selected using the
unknown discrete logarithm, and replace \(y\) by \(y^b\).
Charge \(c=\lceil\log_2 b\rceil\) layers, the degree lower bound
for a direct computation of \(V_b\). An even multiplier's powers
of two are already ordinary chain steps.

A signed triple now needs \(W\mid bm\). If the total saving after
charging for \(b\) is \(g\ge1\), then \(c+k\le2p-g\).
Since \(k\ge2\), \(m\le(7/4)2^k\), so
\[
         W\le bm\le(7/4)2^{2p-g},\qquad
         R=P^2/W\ \ge\ (4/7)(1-2^{-p})^2 2^g>2^{g-1}.
\]
In particular a full-order start (\(R=1\)) cannot save any layers.
The bound applies to an index change computed as a separate direct
power and then fed to the chain. It grants the choice of \(b\)
itself for free.

For a uniform generator exponent \(e\bmod P^2\), the deficiency
\(R\) equals \(\gcd(e,P^2)\). Every prime divisor of \(P\) is one
modulo \(2p\). In increasing order the distinct divisors satisfy
\(q_i\ge2pi+1\), and their number \(J\) is at most \(p/27\).
Thus
\[
 \Pr(R>1)\le\sum_{i=1}^J 1/q_i
 \le\frac{1+\log J}{2p}<8\cdot10^{-8}.
\]
For many trials a stronger tail bound follows by summing over all
divisors of \(R\), using \(\Pr(d\mid R)=1/d\) for \(d\mid P^2\).
\[
 \mathbf E\sqrt R\ \le\sum_{d\mid P^2}d^{-1/2}
 \ \le\prod_i(1-q_i^{-1/2})^{-1}
 \ \le\exp\!\left(\frac{\sqrt{2/27}}{1-1/\sqrt{2p}}\right)<4/3 .
\]
Here \(\sum_{i\le J}i^{-1/2}\le2\sqrt J\).
Saving 512 layers needs \(R>2^{511}\), with probability less than
\(2^{-255}\) by Markov's inequality. Even \(2^{64}\) trials on each
of fewer than \(2^{23}\) labels have total probability below
\(2^{-168}\) by a union bound. Independence is unnecessary.

## Checks

The replay enumerated all admissible parameters for four small
primes, including \(a=7\) where \(a\) and \(P\) share a factor.
Every support size and multiplicity agreed. It also checked 513,696
signed exponents for prime \(5\le p<100\). In that finite sample
the minimum \(L\) for each \(p\) was \(P\).

For two scaled shifted primes it compared every projected element
against every earlier triple. For larger examples it checked one
element of each possible order and counted the others by Euler's
totient. The final column allows every odd index through 127 and
charges the index depth. Each hit saves at least one layer.

| \(p\) | \(s\) | \(a\) | Projected elements | Earlier hit | With index choice |
|---:|---:|---:|---:|---:|---:|
| 6 | 11 | 1 | 3,969 | 369 | 1,701 |
| 8 | 13 | 1 | 65,025 | 1,217 | 32,385 |
| 11 | 21 | 1 | 4,190,209 | 2,553 | 227,217 |
| 13 | 25 | 7 | 67,092,481 | 8,191 | 8,191 |
| 17 | 29 | 9 | 17,179,607,041 | 131,071 | 131,071 |
| 23 | 35 | 5 | 70,368,727,400,449 | 8,390,769 | 394,264,529 |
| 29 | 49 | 5 | 288,230,375,077,969,921 | 536,870,911 | 536,870,911 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_early.py
~~~
