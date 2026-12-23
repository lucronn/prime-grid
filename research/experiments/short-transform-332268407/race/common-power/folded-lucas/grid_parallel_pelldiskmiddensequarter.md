# Checking a generalized Fermat prime from a supplied checkpoint

For \(1088^{2^{25}}+1\), checking a single supplied residue requires
**84,619,766 squarings** in the main power and **128** in the final
check. Generating that residue takes **253,859,187** squarings. The
combined count is 338,479,081 against 338,479,084 for the ordinary
base-three Euler power. Both counts exclude other multiplications.
The [predicted Proth endpoint](grid_parallel_pelldiskmiddenseskipseed.md)
already saves 25 squarings in a direct test. These figures measure
binary powering lengths. The advantage here is independent verification
when someone has already done the first part of the work.

[Verifier and replay](grid_parallel_pelldiskmiddensequarter.py) ·
[Earlier fourth-root certificate](grid_heritage_adaptive.md) ·
[Related construction using a known prime](grid_heritage_chain.md)

## Reused screening work

The identity \(b^{2^{25}}+1=(b^2)^{2^{24}}+1\) puts the
[direct screen](grid_parallel_pelldiskmiddenseconductor.md) for 1088
under base 1,183,744 in the existing archive. I checked the chain of
10 intervals for 200 bases and the disjoint chain of 11 intervals for
14,602 product bases. Both extend through \(2^{56}=72,057,594,037,927,936\).
The recorded screens leave 96 and 6,592 candidates respectively.
All **6,688** meet the verifier's parameter conditions with \(L=2^{22}\).
The replay checks the recorded intervals and divisors without repeating
the GPU work. [First archive](../../gfn24/band-09.json) ·
[Product archive](../../gfn24/products/summary.json)

Thirteen archived bases are squares. These four have no recorded
factor through the stated bound. Their primality is open.

| Equivalent base b | Decimal digits of \(b^{2^{25}}+1\) | Main verification squarings |
|---:|---:|---:|
| 1088 | 101,892,358 | 84,619,766 |
| 1100 | 102,052,205 | 84,752,514 |
| 1120 | 102,314,779 | 84,970,578 |
| 1160 | 102,826,148 | 85,395,258 |

The replay verifies a prime divisor directly at exponent \(2^{25}\)
for each of 986, 992, 1040, 1054, 1064, 1078, 1102, 1144 and 1178.
Counting each square base once gives 14,802 distinct archived entries.

## Excluding divisors at the fourth root

Let \(L=2^\ell\ge64\), let B be positive and even with \(3\nmid B\),
and put \(a=v_2(B)\). Assume B is not a cube and \(B<2^{aL/4}\).
Put \(F=B^L,\ N=1+F^4\). Then **no proper divisor greater than one
of N is congruent to one modulo F**. The earlier adaptive argument
required the larger modulus \(F\operatorname{rad}(B)\) for its family.

To see this, suppose such a divisor exists. Its complement is also
one modulo F. Write
\[
 N=(1+Fx)(1+Fy),\qquad 0<x\le y,\quad x<F.
\]
Then \(x+y=tF,\ xy+t=F^2\) and \(x^2+F^2=t(xF+1)\). The case
\(t=1\) has negative discriminant \(4-3F^2\), and \(t=2\) gives
\((x-F)^2=2\). For \(t\ge3\) sort a positive solution \(u\le v\)
of \(u^2+v^2=t(uv+1)\). The other root \(tu-v\) is nonnegative
since \(v\ge tu+1\) would give \(v(v-tu)+u^2>t\). Also
\(v/u+u/v>t\), so \(v>(t-1)u\). Thus the other root is less than u.
Repeating reaches zero and \(t=\lambda^2\) with \(\lambda\ge2\).
Reversing the steps gives
\[
 U_0(c)=0,\quad U_1(c)=1,\quad U_{i+1}(c)=cU_i(c)-U_{i-1}(c),
 \qquad F=\lambda U_j(\lambda^2),\quad j\ge2.
\]
Each positive term grows by a factor greater than \(\lambda\),
so \(F>\lambda^j\). At \(j=2\), \(F=\lambda^3\) contradicts
the hypotheses on B and L.

Since \(3\nmid F\), we have \(3\nmid\lambda\). Modulo three the
recurrence has parameter one and vanishes at multiples of three,
so \(3\nmid j\). An odd \(\lambda\) would give the same vanishing
indices modulo two, making F odd. Hence \(\lambda\) is even.

Write \(B=CD\) with C containing all prime powers in B whose primes
divide \(\lambda\), and D coprime to \(\lambda\). In particular D is
odd. If \(D>1\), lifting the exponent gives
\[
 v_2(D^L-1)=v_2(D^2-1)+\ell-1<2\log_2 B+\ell<aL .
\]

For **odd j**, the recurrence gives
\(U_j(\lambda^2)\equiv(-1)^{(j-1)/2}\pmod{\lambda^4}\).
Consequently \(\lambda=C^L\) and \(D^L=U_j(\lambda^2)\).
Reducing modulo four forces the positive sign. For \(D>1\) this
requires \(v_2(D^L-1)\ge4aL\), a contradiction. For \(D=1\)
the recurrence already exceeds one.

For **even \(j=2d\)**, doubling the recurrence gives
\(F=\lambda^3 U_d(\lambda^4-2)\). The expansion
\[
 (-1)^{d-1}U_d(\lambda^4-2)=
 \sum_{r=0}^{d-1}(-\lambda^4)^r\binom{d+r}{2r+1}
\]
follows by the same recurrence. For \(p\mid\lambda\), the constant
term is d. The coefficient of \((-\lambda^4)^r\) equals
\(d\prod_{i=1}^r(d^2-i^2)/(2r+1)!\). The denominator has p-adic
valuation at most \(2r\), so each term with \(r>0\) has valuation
at least \(v_p(d)+2r\). Thus \(v_p(U_d)=v_p(d)\). If w is the
part of d supported on the primes of \(\lambda\), this gives
\[
 \lambda^3=C^L/w,\qquad U_d(\lambda^4-2)=wD^L.
\]
Initially \(j<L\log_2 B<aL^2/4\). Hence
\(v_2(d)<\log_2(aL^2/8)<aL/4\) for \(a\ge1,L\ge64\). This yields
\(v_2(\lambda)=(aL-v_2(d))/3>aL/4\). Using \(F>\lambda^j\) again
gives \(j<4\log_2(B)/a<L\).

The expansion gives \(wD^L\equiv(-1)^{d-1}d\pmod{\lambda^4}\).
Reduce modulo \(4L\), which divides \(\lambda^4\). Every odd D
satisfies \(D^L\equiv1\pmod{4L}\). Since \(0<w\le d<L/2\),
this forces \(w=d\) and d odd. Cancel d in the power-of-two part
of the congruence. Then \(D^L\equiv1\pmod{2^{4v_2(\lambda)}}\),
contradicting the valuation bound unless \(D=1\). That would give
\(U_d(\lambda^4-2)=d\), impossible for \(d>1\) by the recurrence.
The remaining \(d=1\) was the cube case.

The same divisor exclusion applies to the
[300,540,195-position grid](grid_parallel_pelldiskmiddenseordergrid.md).
There \(L=4096,\ a=18026,\ \log_2 B<20277\) and \(3\nmid a\)
rules out a cube. The code below handles small bases only.

## Certificate and cost

The implementation takes \(B<2^{21}\) and the conditions above.
Use \(R=\operatorname{rad}(B)\). For each odd prime \(p\mid B\),
let \(w_p\) be the smallest power of p at least \(2^{130}\) and
put \(W=\prod_p w_p\). Given \(0<y<N\), compute \(z=y^{F/R}\bmod N\).
Accept exactly when
\[
 z^W\equiv-1\pmod N,\qquad
 \prod_p(z^{W/w_p}+1)\not\equiv0\pmod N.
\]
An empty product is one. Pick a prime power \(q^e\parallel N\)
where the product is nonzero. Each term is nonzero there.
If \(X=z^{W/w_p}\) were minus one modulo q, then \(X^{w_p}=-1\)
modulo \(q^e\) would lift it uniquely to minus one modulo \(q^e\)
because \(q\nmid w_p\). This contradicts the choice of the prime
power. Thus the order of z modulo q is even and includes every odd
prime in B. In fact, omitting p would imply \(z^{W/w_p}=-1\)
modulo q since raising to \(w_p\) is invertible on the subgroup
generated by z in that case. As \(z=y^{F/R}\), the order of y
modulo q is divisible by F. Now \(F\mid q-1\), so the exclusion
forces \(q=N\). Acceptance proves primality for any supplied y.

For a prime N choose a uniformly random nonzero u modulo N and use
\[
 y=(3u^2)^{F^3/(2W/R)}\bmod N .
\]
All odd p here are at least five, so \(v_p(w_p)\le56\) and the
exponent is integral. Since \(N\equiv5\pmod{12}\), three is a
nonsquare. Raising a uniform nonsquare to \((N-1)/(2W)\) gives z
uniform among the W roots of \(z^W=-1\). Each odd-prime check
can miss with probability \(1/w_p\). At most five such primes fit
in B, giving rejection probability at most \(5\cdot2^{-130}\).
A fixed multiplier such as one can miss. A rejected checkpoint
alone leaves primality open.

At \(B=1088,\ L=2^{23}\), \(R=34\) and \(W=17^{32}\). The producer
uses exponent \(F^3/17^{31}\). The verifier raises y to \(F/34\)
and requires \(z^{17^{32}}=-1\) and \(z\ne-1\) modulo N. The last
32 powers of 17 use four squarings and one multiplication each.
No prize-size checkpoint has been generated.

The [polynomial screen](grid_parallel_pelldiskmiddenseprescribe.md) supplies a corrected
producer using four fewer squarings for 1088. The [archive conversion](grid_parallel_pelldiskmiddensebring.md)
uses 150,994,944 squarings given an additional power in the target
ring. The public words do not supply this power.

## Reduced checks

* Exhaustive divisor tests for \(2\le F\le2048\) found exactly the
  17 values generated by the recurrence. Dropping the cube restriction
  fails at \(B=8,L=64\), where \(1+2^{256}\) divides N.
* The verifier matched all 339 reduced decisions. FLINT rejected 334
  by Euler's criterion and proved five by checking the full order of
  three using the prime divisors of B. The five primes used bases
  278, 614, 892 and 898 at \(L=64\), and 46 at \(L=128\).
* All 35 invalid checkpoints failed, including ones constructed
  by removing a required part of the order.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensequarter.py
~~~
