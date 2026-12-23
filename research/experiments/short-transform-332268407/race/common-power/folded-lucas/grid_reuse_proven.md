# An order certificate close to the fourth root using a proven Mersenne prime

The [known prime](https://www.mersenne.org/primes/) \(P=2^{20996011}-1\)
gives a family with **83,048,188 main squarings** to check one supplied
witness, plus short powers and gcds. For comparison the
[earlier record-prime construction](construction_short.md) uses
136,279,841 squarings. The new producer still uses another 249,144,593
or 249,144,594 squarings per seed. A full search remains slower than the
Mersenne projection. [Replay](grid_reuse_proven.py)

## Grid

Put \(s=20996011,\ c=32,\ t=62052178,\ h=t-c\). Take
\(2^{29}\le v<2^{30},\ v=1\bmod6\), and define
\[
   P=2^s-1,\quad k=2^hP,\quad D=2^c v,\quad F=kD=2^tPv,\quad
   N=1+kF^3=1+2^{248208680}P^4v^3 .
\]
These 89,478,485 distinct integers have 100,000,001 or 100,000,002
digits. In fact \(2^{332192810}<N<2^{332192814}\), using
\((1-2^{-s})^4>1/2\) in the lower bound. The input prime is taken from
the GIMPS list. The replay checks the parameter inequalities and digit
bounds. The same proof works with \(P=2^s-1\) prime, \(v>1\) odd,
\(P\nmid v,\ 3\le c\le s,\ h\ge0,\ t=h+c,\ v2^t\ge2P\) and
\(h+s<2^c-1\).

## No proper divisor greater than one is 1 modulo F

Assume a split \(N=(aF+1)(bF+1)\) with \(1\le a\le b\). Then
\(a+b=mF,\ ab+m=kF\) for some positive m. Since \(b\ge mF/2\),
\(am<2k\), hence \(m<2k<F\). Write
\[
 r=am-k=(a^2-m)/F,\qquad
 k^2+r^2-Lkr=m^3,\quad L=Dm^2-2 .
\]
Here \(r\ge0\) by integrality and \(m<F\), and \(r<k\) by the bound
on \(am\).

For a positive pair \(w>x>0\) solving the same equation,
\(w/x+x/w>L\) implies \(w>(L-1)x\). The new pair
\((x,Lx-w)\) solves the same equation and its last coordinate is
strictly smaller than x. Iteration reaches \((x,-y)\) with \(x>0\),
\(y\ge0\), where
\[
                (x-y)^2+D m^2 xy=m^3 .
\]
In particular \(m\mid x-y\). When y is positive,
\(x,y\le xy\le m/D<m\), forcing \(x=y\) and \(m=Dx^2\).

To reverse this descent use \(U_0=0,\ U_1=1,\ U_{j+1}=LU_j-U_{j-1}\).
For some \(j\ge1\) the initial first coordinate is
\(k=xU_j+yU_{j-1}\).

* If \(x=y\), the multiplier \(U_j+U_{j-1}\) is odd since L is even.
  Thus \(2^h\mid x\), giving \(m=Dx^2\ge D2^{2h}\ge2k\), impossible.
* If \(y=0\), then \(x=d^3,\ m=d^2\) for an integer d. From
  \(k=d^3 U_j=2^hP\) we get d a power of two and \(U_j=2^\ell P\)
  for some \(\ell\ge0\). Since \(L\ge6\), \(U_j\ge2^{j-1}\), hence
  \(j\le h+s<2^c-1\). Modulo \(2^c\) the recurrence gives
  \(U_j=(-1)^{j-1}j\) and \(P=-1\). For odd j this would require
  \(j=-1\bmod 2^c\), impossible. For even j it requires
  \(j=2^\ell\), since \(0<j<2^c\).
  At \(j=2\) the equation \(U_2=2P\) gives
  \(Dd^4=2(P+1)=2^{s+1}\), contradicted by the odd factor v.
  For \(4\mid j\) one has \(U_4=L(L^2-2)\mid U_j\) by the recurrence
  (use \(U_{i+n}=U_iU_{n+1}-U_{i-1}U_n\)). Both factors are 2 modulo
  4 and exceed 2, so their product has composite odd part.

Thus a proper divisor 1 modulo F is impossible. The descent removes
the apparent free parameter m in testing a fourth-root-sized order.

## Verification and production

Require y to be a unit modulo N. A single squaring chain gives
\(Y=y^{2^{t-1}}\) and \(Z=y^{2^{t+s-1}}\). Put \(R=Z/Y\).
Check
\[
 R^v=-1\bmod N,\qquad \gcd(Y^{2v}-1,N)=1,\qquad
 \gcd(R^{v/q}+1,N)=1 \quad(q\text{ prime},\ q\mid v).
\]
The primes dividing v can be enumerated by trial division through
its square root with a possible final prime. These checks are the
order-F test at every prime \(p\mid N\). Indeed \(R^v=y^{F/2}\),
\(Y^{2v}=y^{F/P}\), and \((R^{v/q})^2=y^{F/q}\). The value
\(R^{v/q}\) cannot equal 1 modulo p since its odd q-th power is
minus one. Consequently \(F\mid p-1\), and the split exclusion
forces \(p=N\).

At a prime N the image of \(z\mapsto z^{kF^2}\) on units is the
cyclic subgroup of size F. A uniform unit gives full order with
probability \(\varphi(F)/F\). The producer first raises z to \(v^2\),
squares \(h+2t\) times and applies \(w\mapsto w^{2^s}/w\) three times.
This uses the stated number of squares, plus multiplies and inversions.
Failed seeds may require retries. Each N also admits a deterministic
base-three Proth test since \(N=17\bmod24\) and its odd multiplier
\(P^4v^3<2^{248208680}\).

## Checks and projected cost

* On 348 inputs with \(s=c=3,5,7,\ 0\le h\le3\) and odd
  \(3\le v\le63,\ P\nmid v\), the replay checked 4,132,257 possible
  splits directly. The producer agreed with direct powering on 1,105
  seeds and the checkpoint test agreed with the full order conditions.
  FLINT and the certificates found the same 17 primes. Removing each
  required prime from the witness order caused rejection.
* Reversing both terminal cases generated 336 genuine composite
  controls outside the parameter restrictions. The replay verified
  the factorizations and recovered the terminal pairs by descent.
* At full size there are 1,832 residue classes for trial primes through
  16,381. Substitution verified the roots and the cyclic group of
  order \(p-1\) gave an independent count at every prime above three.
  Exhaustive enumeration agreed through 401. **15,860,274** positions survive.
  The SHA-256 of one survivor byte per v in order starting at
  536,870,917 with stride 6 is
  `1d58fe4477b27e130e66a44c123d1634cefb2edf7f7cfac584e1861d87571346`.

For a planning scenario use the rate of a random integer screened
to the same cutoff, \(\prod_{p\le16381}(1-1/p)^{-1}/(332192811\log2)\).
This gives \(7.51316\cdot10^{-8}\) per survivor. Independent trials
would give 69.6% probability across the whole grid and
**9,225,778 tests for 50%**. These assumptions extrapolate past the
sieve for a short range of a specific cubic polynomial. A prime in
this grid remains unproved.

Using the [T4 Mersenne step](../../broad-screen/cuda/summary.json) of
6.689922 ms for each modular square gives roughly 162,535 T4-years
for the main verification chains even granting free witness proposals.
With one production pass per proposal the proxy rises to 650,141
T4-years. This ignores inversions, short extra powers, retries and the
cost difference of general modular arithmetic. No production-size
powers were computed. The one-thread replay took 0.58 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_reuse_proven.py
~~~
