# One Lucas suffix supplies the prescribed Euler roots

For \(M=2^p-1\) with p an odd prime at least five, set
\(r=2^{(p+1)/2}\). The [reverse Lucas screen](grid_census_reverse_odds.md#what-a-fresh-candidate-costs)
starts at \(y_3=r\) and computes
\[
 y_j=(2+y_{j-1})^{2^{p-2}}\pmod M,\qquad 4\le j\le h\le p .
\]
It checks each square against its argument. At height 16 the
straightforward calculation of all 13 checked roots requires
\(13(p-1)\) modular squarings on a prime input.

One standard Lucas–Lehmer pass through step \(p-3\) suffices to
reject every composite or recover **all 13 prescribed Euler roots**
on a prime, using at most 169 more modular products and 13 Jacobi
symbols. For \(d=h-3\) requested roots, a second method reduces
the extra work to \(O(d\log d)\) modular products and d Jacobi
symbols. Both methods recover the signs chosen by the Euler powers.
[Replay](grid_inspector_mersenne_sharetest.py)

The first rejection comes at the ordinary Lucas endpoint comparison.
A composite can fail the separate Euler screen at its first root,
after \(p-1\) squares. This transfer mainly saves work when the
roots themselves are required. It gives no substantial acceleration
of a fresh primality decision.

## A shared trace

Write \(F(x)=x^2-2\), and take \(x_h=F^{p-h}(4)\) with superscripts
denoting iteration. Compute \(x_{j-1}=F(x_j)\) through \(x_3\).
Accept exactly when \(x_3=\pm r\bmod M\). Since \(r^2=2\bmod M\),
acceptance implies that the next step gives zero, proving primality
by Lucas–Lehmer. Conversely at a prime the two roots of two are
precisely these signs, and Lucas–Lehmer gives the required zero.
There is no need to extend the Euler construction on a composite.
This is a stronger rejection rule than checking only the existence
of a short reverse chain.

A supplied checkpoint can also start the computation. For \(p\ge13\)
and \(t\ge\lceil p/4\rceil\), **any** \(x_t\) reaching \(\pm r\)
at level three proves primality by the
[quarter-length certificate](../../cofactor/reuse/transfer/quarter.md).
Such a suffix provides the roots through every \(h\le t\).
If the supplied checkpoint fails, rejecting M requires separate
evidence that the checkpoint came from the stipulated seed.
For \(p=337223773\) the shortest such suffix takes 84,305,941
squarings to reach the comparison. Constructing its starting
value ordinarily costs 252,917,829 earlier steps.

For the transfer, use the quadratic ring
\[
 \mathbf F_M[Z]/(Z^2-x_hZ+1),\qquad z_j=Z^{2^{h-j}}.
\]
Then \(z_j+z_j^{-1}=x_j\). At level three the trace of \(z_3^2\)
is zero, so \(z_3^4=-1\). Thus \(z_j\) has exact order \(2^j\).
Write \(D_k(z+z^{-1})=z^k+z^{-k}\). Set e to 1 if \(x_3=r\)
and 3 otherwise. Since \(D_3(x_3)=x_3^3-3x_3=-x_3\), either
choice gives \(D_e(x_3)=r\).

If only a chain with this initial sign is needed, take the top
value \(D_e(x_h)\). The cubic case is \(x_h(x_{h-1}-1)\),
a single product when both traces are available. Iteration produces
all the other terms with the correct initial sign.

## Fixing every sign in a short chain

Suppose \(D_k(x_{j-1})=y_{j-1}\), with k odd. The trial value
\(u=D_k(x_j)\) satisfies
\[
 u^2=2+y_{j-1},\qquad D_{2^{j-1}-k}(x_j)=-u.
\]
It is nonzero because \(z_j^k\) has order at least 16. The two
roots have opposite quadratic signs since \(M=3\bmod4\).
The Euler power is itself a square and its square is the argument
by Euler's criterion. Thus a Jacobi symbol uniquely selects the
required root. Start at \(k=e\). When the sign is negative, negate
u and replace k by \(2^{j-1}-k\) for the next level.

At level j the incoming index satisfies \(1\le k<2^{j-2}\).
Use the known pair \((D_1,D_2)=(x_j,x_{j-1})\). Each further
binary digit of k needs at most two products by
\[
 D_{2a}=D_a^2-2,\qquad D_{2a+1}=D_aD_{a+1}-D_1.
\]
For the final digit one needs only the odd product. The cost is
at most \(2j-7\) products including the case \(k=1\), which is
free. Summing gives \(d^2\), attained at 169 products in the
height-16 checks.

## Long chains by splitting the level interval

Instead of reflecting k, add \(2^{j-1}\) when changing the sign.
This has the same effect at level j and preserves every earlier
trace. Let \(b_j\) record this choice. The exponent used before
testing the sign at level j is now
\[
 E_j=e+\sum_{4\le i<j}b_i 2^{i-1}.
\]
At the start of a block \([l,r']\) carry the two group elements
\[
 U=z_{r'}^{E_l},\qquad V=z_{r'-l+1}.
\]
For the full block these are \(Z^e,Z^8\). A singleton takes the
trace of U, selects the sign as above and emits the result.

Split into a left half \([l,c]\) and a right half \([c+1,r']\).
Squaring each of U,V exactly \(r'-c\) times gives the left input.
Once the left signs have been computed, the right input is
\[
 U'=U\prod_{i=l}^c
       \left(V^{2^{i-l}}\right)^{b_i},\qquad
 V'=V^{2^{c-l+1}} .
\]
Indeed the factor for index i is \(z_{r'}^{2^{i-1}}\) whenever
\(b_i=1\). One pass of repeated squaring of V with conditional
multiplications gives both quantities. Each block therefore uses
at most twice its length in group products across the two calls.
The total is at most \(2d\lceil\log_2 d\rceil+5\), including setup.
The traversal keeps a logarithmic number of live group elements
and a list of the sign choices. Results can be streamed.

In the basis \(1,Z\), a product of \(a+bZ\) and \(c+d'Z\) uses
\(ac,bd',(a+b)(c+d')\) and \(x_hbd'\), since \(Z^2=x_h Z-1\).
The trace costs one product via \(2a+x_hb\). This gives the bound
\[
 8d\lceil\log_2 d\rceil+d+20
\]
on extra scalar modular products, plus d Jacobi symbols.

For \(p=h=337223773\), direct powering and checking every level
takes 113,719,871,727,460,440 squarings. The block algorithm uses
at most 78,910,362,200 scalar products including the initial LL
pass, plus 337,223,770 Jacobi symbols. These are operation counts
for generating the entire chain. Discovery requires only the
single initial pass, and storing all outputs would take over
14 decimal petabytes.

## Reduced validation and timing interpretation

* For all 53 prime exponents from 5 through 257 the endpoint test
  and independent FLINT primality checks agreed. The separate Euler
  screen rejected all 43 composites in this sample. On the ten
  prime labels the transfer matched all 107 directly powered roots
  through height \(\min(p,16)\).
* At \(p=17,\ h=16\) the replay tried all 131,071 possible starting
  values. Exactly 8,192 reached each accepted sign. All 16,384
  successful transfers reproduced the same 13 prescribed roots
  and passed the single-cubic correction check.
* At \(p=127,521,607,1279,2203\) the last quarter supplied 65 more
  directly checked roots. The long algorithm matched 1,942 direct
  roots with opposite starting signs at nine depths through 607.

Using the [archived T4 step estimate](grid_census.md#costs-and-assumptions)
of 27.401922131 seconds per 4,096 steps at \(p=337223773\),
the initial LL work costs about 26.11 days versus 339.44 days
for all 13 direct chains on a prime. The transfer adds modular
products and Jacobi symbols whose GPU cost has not been measured.
These figures exclude any cost of independent verification.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_sharetest.py
~~~
