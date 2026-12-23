# A fixed-point certificate and a ceiling on polynomial selection

Reusing the verified prime \(P=2^{136279841}-1\) gives **44,739,242 Proth candidates** with a deterministic check requiring 136,279,841 squarings of one supplied residue. The check uses only the first and last squares for comparisons. Producing the residue by ordinary powering brings the total back to at least 332,192,808 steps. [Record prime](https://www.mersenne.org/primes/?press=M136279841) · [Arithmetic replay](construction_short.py)

There is a broader limit on choosing a polynomial to improve prime density. Under the GRH assumptions below, the complete local density multiplier is **less than 161.06** for the stated degree and height range, even granting free sieving through \(2^{128}\) plus \(2^{78}\) arbitrary larger primes. Applying the usual local-density model to that optimistic bound requires at least **990,954 independent survivors** for a 50% chance. This leaves under **31.824 seconds each** in one year, before paying for a proof. The deterministic certificate and the linear progression bound below are unconditional given the verified input prime.

## Constructing the progression

Set \(s=136279841\), \(k=195912967\), \(v=6j+5<2^{28}\) for \(j\ge0\), and

\[
     L=2^{k-s}v,\qquad N=1+P\,2^k v=1+P(P+1)L .
\]

These numbers have 100,000,001 to 100,000,008 digits. They satisfy \(4<L<P\), \(N\equiv17\bmod24\) and \(Pv<2^k\), so the usual base-three Proth proof is also available.

More generally let \(P=2^s-1\) be prime, \(1\le L<P\), \(L\ne4\). No proper divisor of \(N\) greater than one can be 1 modulo \(P\). Otherwise both factors in a split have that form, and

\[
 N=(aP+1)(bP+1),\qquad abP+a+b=(P+1)L,\qquad a,b>0 .
\]

Thus \(ab\le L\) and \(a+b\le ab+1\le P\). Reduction modulo \(P\) forces \(a+b=L\), then \(ab=L\). Consequently \((a-1)(b-1)=1\), which requires \(a=b=2\) and \(L=4\). The exception is the square \((2P+1)^2\).

**Accept \(N\) if a supplied \(y\) has \(y^{2^s}=y\) and \(y^2\ne y\bmod N\).** For a composite \(N\), take any \(q^e\parallel N\). If \(q\mid y\), the fixed-point equation forces \(y=0\bmod q^e\). Otherwise \(y^P=1\bmod q^e\). The prime \(q\) differs from \(P\), and \(q\not\equiv1\bmod P\) by the split argument. Since \(P\nmid\varphi(q^e)\), this forces \(y=1\bmod q^e\). Every fixed point is therefore idempotent modulo \(N\). There are exactly \(2^{\omega(N)}\) of them. A prime \(N\) instead has \(P+1\) fixed points including zero, of which \(P-1\) are nonidempotent.

For prime \(N\), uniform \(z\) modulo \(N\) gives an accepting witness \(y=z^{v2^k}\) with probability \((1-1/N)(1-1/P)\). This follows from the cyclic unit group and its image of order \(P\). The producer computes \(z^v\) then performs \(k\) squares. The verification chain adds \(s\) squares and checks the last value against its initial value and the first square against that same initial value. Uniformly guessing \(y\) directly succeeds with probability \((P-1)/N\).

The replay exhausts 458,298 residues on 34 small inputs for \(P=7,31\). It verifies the full fixed-point and witness-production counts by independent trial division and checks the excluded squares. On 457 further Proth inputs, trying bases 2 through 11 found witnesses on all 25 primes. The results agreed with both FLINT and the standard base-three Proth test. This sample supplies no guarantee for a fixed list of bases at large size.

## Linear progressions after a sieve

For a primitive progression \(ax+b\), each prime \(q\nmid a\) excludes one class. A prime \(q\mid a\) excludes none. Relative to a complete sieve through \(B=2^{34}\), the remaining local multiplier is exactly \(\prod_{q\mid a,\ q>B}q/(q-1)\). For \(0<|a|\le2^{2^{29}}\) its logarithm is at most

\[
      \sum_{q\mid a,\ q>B}\frac1{q-1}
      \le\frac{2^{29}}{34B}=\frac1{1088}.
\]

Thus even an optimally chosen coefficient under this cap gives a multiplier below 1.00092 beyond that sieve. For the new progression the gain is just \(P/(P-1)<1+2^{-136279840}\). This calculation concerns the local factors and assumes no additional screening beyond the stated sieve.

## General polynomial bound

Let \(F\in\mathbf Z[x]\) be primitive and irreducible, \(1\le d=\deg F\le D=2^{29}\), with every coefficient of absolute value at most \(2^D\). Write \(\rho(q)\) for its number of distinct roots modulo the rational prime \(q\). The unscreened local factor is \((1-\rho(q)/q)/(1-1/q)\). Conditioning on avoidance of \(q\) replaces this by \(1/(1-1/q)\). If every residue is excluded, that sieve supplies no survivors.

Assume GRH for the Dedekind zeta functions of \(K=\mathbf Q(\alpha)\), \(F(\alpha)=0\), and of \(\mathbf Q\). For any finite cutoff and also in the limit, the product of these factors is less than 161.06 when screening any subset of primes through \(X=2^{128}\) and at most \(2^{78}\) larger primes. Its ratio to the fully screened product \(M(2^{34})=\prod_{q\le2^{34}}q/(q-1)\) is less than 3.838. The bound includes multiplier progressions, generalized Fermat polynomials in their base and fixed cyclotomic polynomials within the coefficient and degree caps.

### Relating roots to prime ideals

Let \(a=a_d\) be the leading coefficient, \(R=|a\operatorname{disc} F|\) and \(B_0=3\cdot2^{57}\). The Sylvester determinant of \(F,F'\) and Hadamard's inequality give

\[
 \log R\le (2d-1)\big(D\log 2+\log d+\tfrac12\log(d+1)\big)<B_0 .
\]

The field discriminant satisfies \(|\Delta_K|\le|\operatorname{disc} F|\) even for nonmonic \(F\). Indeed the basis consisting of 1 and \(a\alpha^j+a_{d-1}\alpha^{j-1}+\cdots+a_{d-j+1}\alpha\) for \(1\le j<d\) is integral. At any finite place with \(|\alpha|>1\), use \(F(\alpha)=0\) to express the latter element as an integer polynomial in \(1/\alpha\). At the remaining places integrality is immediate. Its basis discriminant is \(\operatorname{disc}F\) by the triangular change of basis. For \(q\nmid R\) the basis spans the full local integers and \(a\) is a unit. Reduction gives the algebra \(\mathbf F_q[x]/F\). Thus \(\rho(q)\) counts the degree-one primes above \(q\).

Write \(\psi_K(t)=\sum_{\mathrm N\mathfrak p^j\le t}\log\mathrm N\mathfrak p\), summing over prime ideals and \(j\ge1\). Under GRH, for \(t\ge100\) and \(u=\log t\),

\[
 |\psi_K(t)-t|\le\sqrt t\big[(u/(2\pi)+2)\log|\Delta_K|+
                 (u^2/(8\pi)+2)d\big].
\]

The same estimate applies to \(\mathbf Q\). [Grenié and Molteni, equation (1.3), page 3](https://arxiv.org/pdf/1602.03515#page=3)

Every contribution beyond the first powers of degree-one primes lies over a rational prime at most \(\sqrt t\). Its total over those primes is at most \(d\sqrt t\log t\), since each rational prime has at most \(d\) ideals above it and each contributes at most \(\log t\) including powers. The exceptional primes dividing \(R\) cost at most \(d\log R\) for the discrepancy in degree-one counts. Subtracting the estimates for \(\mathbf Q\) and \(K\), for \(t\ge X\) we obtain

\[
 |A(t)|=\left|\sum_{q\le t}(1-\rho(q))\log q\right|
 \le\sqrt t\left[\frac{B_0u}5+\frac{(D+1)u^2}{16}\right]+DB_0 .
\]

### The tail

Apply partial summation with \(w(t)=1/(t\log t)\), where \(-w'(t)\le(65/64)/(t^2\log t)\) above \(X\). Bounding both endpoints and integrating to infinity gives, uniformly for \(Y\ge X\),

\[
 \left|\sum_{X<q\le Y}\frac{1-\rho(q)}q\right|\le
 \frac1{\sqrt X}\left[\frac{129B_0}{160}+
 \frac{D+1}{16}\left(\frac{129}{32}\log X+\frac{65}{16}\right)\right]
 +\frac{4DB_0}{X\log X}.
\]

Here the integrals of \(t^{-3/2}\) and \(t^{-3/2}\log t\) give \(2/\sqrt X\) and \(2(\log X+2)/\sqrt X\). The boundary terms tend to zero, giving convergence as well.

Each unscreened log factor is at most \((1-\rho(q))/q+1/(q(q-1))\). The remainder sums to at most \(1/X\). Replacing up to \(2^{78}\) more factors by screened factors costs at most \(2D\,2^{78}/X\) on the log scale because \(D<X/2\). Adding these terms gives **less than 0.019**.

### The initial product

Granting free screening at every smaller prime gives at most \(M(X)=\prod_{q\le X}q/(q-1)\). For \(x\ge2^{34}\), under the same RH assumption for \(\mathbf Q\),

\[
 |\log M(x)-\gamma-\log\log x|
 \le e(x)=\frac{(5\log x+8)/16+2}{\sqrt x}.
\]

Indeed \(\sum_{j\le x}\Lambda(j)/(j\log j)\) with \(j\ge2\) differs from \(\log M(x)\) by at most \(2/\sqrt x\). For primes above \(\sqrt x\) bound the omitted powers by \(\sum_{r>\sqrt x}1/(2r(r-1))\), and for primes below by \(2/(3x)\) per prime. Mertens' product theorem gives the limiting constant \(\gamma\). Partial summation of the remaining tail using \(|\psi_{\mathbf Q}(t)-t|\le\sqrt t(\log t)^2/16\) and \(-w'(t)\le2/(t^2\log t)\) gives the displayed error.

Combining the bounds,

\[
    \exp(\gamma+e(X)+0.019)\log X < 161.053.
\]

The ratio bound uses the lower estimate on \(M(2^{34})\). The replay evaluates all numerical comparisons with 144-bit ball arithmetic.

## What this allows in the selection model

The theorem bounds a local product. Turning it into odds assumes uniform local sampling at unscreened primes and the Bateman–Horn density heuristic at the actual input size. This extrapolation can fail on a short parameter range. Adaptive signals from other calculations, varying exponents and other constructions outside the polynomial model require separate analysis.

For \(N\ge10^{99999999}\) the modeled chance per survivor is at most \(161.06/\log N<6.995\cdot10^{-7}\). At least 990,954 independent attempts are required for 50%. At the planning rate of 2,256,001 seconds per ordinary full test that costs over 70,890 GPU-years, even granting the free selection assumptions. Under arbitrary dependence, a union bound using the same marginal ceiling requires at least 714,823 attempts, leaving under 44.118 seconds per attempt. These cost illustrations use a full test as the accounting unit. The construction has no full-size timing. [Planning rate](proth_root_budget.md)

As a small check the replay enumerates every local root through 257, separately verifies the order formulas for cyclotomic roots, and checks one complete CRT period through 13. For \(4096\le x<8192\) it compares actual FLINT prime counts with \(\sum 1/\log F(x)\) weighted by the finite product through 257 after excluding factors through 97. These finite estimates illustrate sampling variation.

| Polynomial | Survivors | Proven primes | Finite model |
|:---|---:|---:|---:|
| \(1+2^{31}(2+3x)\) | 1,487 | 398 | 395.02 |
| \(\Phi_5(x)\) | 1,449 | 373 | 343.14 |
| \(\Phi_8(x)\) | 1,232 | 288 | 309.02 |
| \(\Phi_9(x)\) | 1,442 | 239 | 224.76 |
| \(\Phi_{10}(x)\) | 1,441 | 337 | 341.24 |

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B construction_short.py
~~~
