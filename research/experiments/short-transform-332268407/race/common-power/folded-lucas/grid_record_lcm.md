# How much can the screened strip share in one Lucas modulus?

The [Prime Grid strip](grid_record_strip.md) has 4,982,329 survivors.
Their least common multiple needs at least **827,546,995,215,193 bits**
(103.44 decimal TB). Under a model charging one full residue write
per Lucas squaring at 320 GB/s, the strip costs over **3,405 T4-years**.
At most **787 distinct survivors** fit a year of such writes, even
allowing arbitrary subsets and batching. These costs apply to explicit
residues at the stated bandwidth. A method using compressed states or
retaining them on chip requires its own analysis.
[Replay](grid_record_lcm.py) · [T4 specifications](https://www.nvidia.com/en-us/data-center/tesla-t4/)

## Exact overlap identity

Use the strip constants
\[
a=26442399,\quad V=\lfloor\sqrt2 a\rfloor=37395199,\quad
p=110564921,\quad s=111062969,\quad j=p+(s-1)/2=166096405.
\]
Write \(D=2^p,\ R=2^j\) and
\[
N(v)=2^s a^2(D-1)^2-(1+Rv)^2,\quad -V\le v\le V.
\]
The [screen](grid_record_strip.md#shared-trial-division) eliminated
all multiples of primes through \(Z=1073676289>2V\). Any prime \(q\)
dividing a survivor exceeds \(Z\), so distinct positions remain
distinct modulo \(q\) and this quadratic has at most two roots.
For any subset \(S\) of \(k\) survivors and \(L=\operatorname{lcm}_{v\in S}N(v)\),
\[
 L=\frac{\prod_{v\in S}N(v)}
          {\prod_{v<w,\ v,w\in S}\gcd(N(v),N(w))},
 \qquad L^2\ge\prod_{v\in S}N(v).
\]
Indeed, for two occurrences of a prime the smaller valuation is removed
exactly once. The gcds belonging to different unordered pairs are
pairwise coprime.

## A short calculation for each pair

For distinct \(v,w\) put \(d=v-w,\ r=v+w,\ g=\gcd(N(v),N(w))\).
The difference of the two values gives \(g\mid 2+Rr\), since
\(Rd\) is a unit modulo \(g\). Mirror pairs have \(g=1\).
Otherwise
\[
 R^{-1}=-r/2,\quad 2a^2(1-D^{-1})^2=d^2/4\pmod g .
\]
For \(g>1\), the second equality makes \(1-D^{-1}\) a unit. In
the ring defined by \(b^2=2a^2\), specialize \(b\) modulo \(g\) to
\(d/[2(1-D^{-1})]\). Then \(D^{-1}=(2b-d)/(2b)\).
For \(m=444,\ n=667\) the near equality
\(mj-np=1513\) yields \(W=m(j-1)-n(p-1)=1736\).
Using \(D^{-n}=2^{1513}R^{-m}\) gives
\[
 E=\left|\operatorname{Norm}_{\mathbb Q(\sqrt2)/\mathbb Q}
      \left((2b-d)^n-2^W(-r)^m b^n\right)\right|,\qquad g\mid E.
\]
The norm is nonzero. Vanishing would give
\((2-d/b)^n=(2+d/b)^n\) over the reals at \(b=\sqrt2a\), impossible
for distinct positions with \(|d|<2b\). Bounding both conjugates gives
\[
 E < \left((4V+2)^{667}+2^{1736}(2V)^{444}(V+1)^{667}\right)^2
   <2^{60258}.
\]
The exact pair gcd follows from
\(g=\gcd(E,2+Rr,N(v))\), since every divisor of the last two integers
also divides \(N(w)\). Modular powers with the small norm as modulus
suffice. A nontrivial gcd would prove both candidates composite.

Among positive \(m,n\) this relation minimizes the uniform bound
obtained by the same triangle inequality. For general
\(W=m(j-1)-n(p-1)\) the bound before squaring is
\[
 2^{\max(0,-W)}(4V+2)^n+
 2^{\max(0,W)}(2V)^m(V+1)^n.
\]
To improve it one needs \(|W|\le30128\) and \(n\le1115\) because
\(4V+2>2^{27}\). Then
\[
 |(667m-444n)(j-1)|=|667W-1736n|<j-1,
\]
forcing \(667m=444n\). The two coefficients are coprime, so only
\((444,667)\) fits. This argument concerns this particular uniform
bound and allows tighter estimates for specific pairs.

## Explicit residue cost

The [endpoint estimate](grid_record_strip.md#the-whole-strip) gives
\(N(v)>(2a^2-V^2-1)2^{2j}\ge2^T\) with \(T=332192834\). Hence
\[
 \log_2 L > \max\left(kT/2,\ kT-60258\binom{k}{2}\right)
 \quad(k\ge1).
\]
At each step the product of all batch moduli is divisible by \(L\).
The same total width bound applies with different groupings or seeds.
For \(s+2p-2=332192809\) squarings, a 365-day year at 320 billion
bytes per second allows at most 243,028,018,104 bits per step.
The half-product bound limits the pool to 1,463 candidates and the
pair bound reduces this to 787.

The replay checked the identity and the short gcd against direct
integers for 33,916 pairs from four scaled strips, including 14
nontrivial gcds. On the real mask it took four survivors at each end
and eight nearest the center. All 120 pairs had gcd one. The largest
absolute norm in the sample used 60,258 bits. The sample establishes
pairwise coprimality for those 16 survivors only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_lcm.py
~~~
