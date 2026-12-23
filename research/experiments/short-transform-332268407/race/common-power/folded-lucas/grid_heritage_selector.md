# One gcd for a whole exponent interval and 4,068 certified bits

I determined bits **28 through 4,095** of the ordinary floor of the Bernoulli number with index \(127\cdot2^{466410531}\). These are actual digits. They are fixed by small primes and a bound on how many later primes could exist. Every possible pattern of prime hits on the target grid is consistent with these bits alone.

A different formula selects every prime in the target interval with one greatest common divisor. It matched individual checks on **198 smaller grids**. On an interval of 68 exponents the implementation took 14.258 ms versus 0.366 ms for direct tests. A repeat took 13.824 ms versus 0.361 ms. Storing the smallest universal modulus from the integer polynomial identity below requires over 687 TB after the eight gap exclusions and **over 571.83 TB** after the [full sieve through 689,261](grid_heritage_crossstep.md#sanity-check-at-the-same-divisor-limit). Computing the gcd cheaply from the formulas remains open.

[Saved 509-byte block](grid_heritage_selector.bits) · [Replay](grid_heritage_selector.py) · [Original decoding rule](grid_heritage_binary.md) · [Current survivor set](grid_heritage_crossstep.md) · [Two other readouts](grid_heritage_localfloor.md)

## Which bits are known

Use \(P=127,\ L=332192803,\ H=466410531,\ n=P2^H\). The ordinary floor satisfies
\[
 \lfloor B_n\rfloor\equiv-1+\sum_{p\ \mathrm{odd\ prime},\ p-1\mid n}p^{-1}\pmod {2^H}.
\]
This follows from the [von Staudt–Clausen and dyadic calculation](grid_heritage_binary.md#decoding-from-one-ordinary-floor). The only possibilities are \(1+c2^j\) with \(c=1,P\). Through \(j<4096\) the complete lists of exponents are

| c | Exponents giving primes |
|---:|---|
| 1 | 1, 2, 4, 8, 16 |
| 127 | 2, 12, 18, 24, 54, 72, 114, 180, 214, 504, 558, 964, 1098, 1420, 2764 |

On the first row j must be a power of two by the odd-power factorization. On the second, odd j gives a multiple of three. FLINT checked the numbers through 65,536. For larger entries, take a gcd against the primorial through 65,536 and apply the exact Proth congruence at base three to the survivors. Every large input tested has coefficient below \(2^j\) and is five modulo twelve. The replay checked all 453 powers and verified each hit again with Python integers. Summing the modular inverses and independently reducing the exact rational sum gave the same residue R, including the initial minus one.

Every term with \(4096\le j\le H\) contributes exactly one modulo \(2^{4096}\). For the second row, \(2^{60}=1\) modulo 11, 13 and 41. Of the 30 even residues modulo 60, 18 escape all three divisors. Add 29 possible powers of two on the first row. The unvisited count C satisfies
\[
 0\le C\le18\lceil H/60\rceil+29=139923191.
\]
Since \(R\bmod 2^{28}=89217741\), adding C causes no carry into bit 28. Thus the bottom 28 bits are exactly \(89217741+C\), and the 4,068 bits directly above them are fully determined. The count includes earlier exponents below the prize threshold. A second endpoint is needed to isolate the target count. Bit numbering starts at zero. The file stores the block shifted down 28 bits, low byte first, with four zero padding bits. Its SHA-256 is bb354f201e613dbeb46bd5cd34eeee9627eeed864a66833e6390bb06595680ca.

## A deterministic prime product

Let \(r=H-L\), \(x=3^{P2^L}\) and \(T_k=1+P2^{L+k}\) for \(1\le k\le r\). Set \(T_k=1\) wherever a position is to be omitted. Use the polynomials
\[
 A(X)=\frac{X^{2^r}-1}{X-1},\qquad
 F(X)=T_r+\sum_{k=1}^{r-1}\frac{T_k-T_{k+1}}{2^{r-k}}
                      \frac{X^{2^r}-1}{X^{2^k}-1}.
\]
Each quotient of polynomials is a geometric sum. The coefficients are integral because all \(T_k\equiv1\bmod 2^{L+1}\) and \(r-1\le L+1\). The identity is
\[
                 \gcd(A(x),F(x))=\prod_{T_k\ \mathrm{prime}} T_k .
\]

For an odd prime power \(q^e\mid A(x)\), x has exact order \(2^a\) for some \(1\le a\le r\) modulo q. Indeed x equal to one would give \(A(x)=2^r\bmod q\). The order stays \(2^a\) modulo \(q^e\), as it divides \(2^r\) and lifting can only multiply it by a power of q. The geometric sum at k is zero modulo \(q^e\) for \(k<a\) and \(2^{r-k}\) otherwise. The interpolation telescopes to \(F(x)=T_a\bmod q^e\). Also F is odd at x.

The order of three modulo q has two-part \(2^{L+a}\), so \(q=1\bmod 2^{L+a}\). If q divides \(T_a>1\), the complement is also one modulo \(2^{L+a}\) and is at most P. Hence q equals \(T_a\) and appears only once in the gcd. Conversely every prime \(T_a\) is five modulo twelve. Euler's criterion makes the order of x exactly \(2^a\), proving inclusion. The largest x power in A has over \(2^{466410537}\) bits when written out.

The reduced grids use an odd prime \(1<c<2^L\) with \(c=1\bmod3\), \(L\ge 3\) and \(r-1\le L+1\). At odd exponents the c-label is a multiple of three. Multiplying \(T_k\) by \(1+2^{L+k}\) when \(L+k\) is a power of two also captures the possible Fermat terms in the Bernoulli floor. A contributing q cannot divide both factors because \(q>c\). A prime Fermat term at an even exponent has the same order condition since c is odd. To recover the individual primes, visit exponents j in increasing order and divide out each match. All remaining prime factors exceed \(2^j\), while each candidate is smaller than \(2^{2j}\), so a composite candidate cannot divide the remaining product. There are no powers of two among the target exponents.

## Experimental comparison

For direct evaluation start at \(z=x,A=F=1\). For each k replace
\[
       A\leftarrow A(1+z),\qquad
       F\leftarrow\big((1+z)F+(1-z)T_k\big)/2,\qquad z\leftarrow z^2.
\]
This interpolates the same values at every nontrivial root of unity of order dividing \(2^r\). All ordinary evaluations are integral and F stays odd. The two F polynomials may differ by a multiple of A. The calculation can also be performed modulo \(\Lambda=\operatorname{lcm}_k T_k\), dividing by two in the odd residue ring and taking a final gcd with \(\Lambda\). The prime product divides \(\Lambda\).

When \(T_k<(2^{L+1}+1)^2\) throughout, another option uses
\[
 \frac{\gcd(\Lambda,x^{2^r}-1)}{\gcd(\Lambda,x-1)}.
\]
The factors at \(x-1\) cancel since \(\Lambda\) is odd. Any remaining prime divisor is one modulo \(2^{L+1}\), as is its cofactor in the label it divides. The size condition forces the whole label to be prime. The table uses this method on the single-coefficient panels only.

| Coefficient | Exponents | Direct tests, ms | Interpolation modulo LCM, ms | Expanded gcd or endpoint ratio, ms |
|---:|---|---:|---:|---:|
| 37 | 8–12 | 0.003 | 0.006 | 3.770 expanded |
| 127 | 8–13 | 0.002 | 0.007 | 57.997 expanded |
| 127 | 66–116 | 0.052 | 0.920 | 0.495 ratio |
| 127 | 130–208 | 0.183 | 7.310 | 3.910 ratio |
| 127 | 258–324 | 0.366 | 14.258 | 9.346 ratio |

Both gcd implementations matched the FLINT products on 571 positions in 198 overlapping panels, including 124 prime occurrences. Separate tests reconstructed 37 ordinary floor windows exactly. At index 1,040,384 the low 13 bits were 6,847 again. In 20 alternating trials the median was 7 microseconds with interpolation and 4 microseconds with direct small primality checks and summed inverses. The [earlier 15.96 seconds](grid_heritage_binary.md) computed the complete rational. The speed relevant to the search is the comparison with direct tests.

## Why the LCM enters even after elimination

For the target polynomial pair, the **least positive constant** \(C=UA+VF\) with \(U,V\in\mathbf Z[X]\) is \(\Lambda\). At each primitive \(2^k\)-th root of unity, F equals \(T_k\), so \(C/T_k\) is a rational algebraic integer. Conversely interpolate V by the same formula using \(\Lambda/T_k\) in place of \(T_k\). These values are all equal to \(\Lambda\bmod 2^{L+1}\), so V is integral. Then \(VF-\Lambda\) vanishes at every root of A and is divisible by the monic A over the integers. The replay checks 56 polynomial identities. This sharpens the [odd-index construction](proth_divisor_eliminate.md) in the dyadic case. It constrains universal integer polynomial elimination, leaving methods specific to the numerical x open.

To bound \(\Lambda\) without building the product, let \(W=2^{26}-1\) be the span of the even exponents divided by two. If \(q=p^e\) divides b distinct labels, then \(4^{j/2}(-127)=1\bmod q\) at their exponents. The order d of four divides their half-differences, hence \(d\le W/(b-1)\) when \(b>1\). The relation lattice
\[
        4^u(-127)^v=1\bmod q
\]
has index d since both generators lie in the cyclic group generated by four. The symmetric hexagon
\[
        h(u,v)=\max(|2u|,|7v|,|2u+7v|)\le t
\]
has area \(3t^2/14\). For \(3t^2>56d\), Minkowski gives a nonzero relation. Clearing the negative exponents gives a nonzero integer multiple of q, of absolute value at most \(2^{h(u,v)+1}\). The height bound uses \(127<2^7\), and nonvanishing follows by unique factorization.

For each \(i\ge1\), charge all powers dividing at least \(i+1\) labels. For a fixed p in this layer only the largest qualifying exponent e is needed, since its one relation accounts for all e contributions of \(\log_2p\). The product of the cleared relations up to sign therefore bounds the whole layer. Write \(C(t)\) for the sum of \(h+1\) over those pairs. The total saving in binary logarithm relative to multiplying the labels is at most
\[
 \sum_{i=1}^W C\left(1+\left\lfloor\sqrt{56\lfloor W/i\rfloor/3}\right\rfloor\right)
                =8279690282301.
\]
The replay sums the lattice rows exactly, grouping equal quotients. It also checks the pair counts by enumeration and compares with 18 reduced LCMs.

For the [13,787,357 remaining positions](grid_heritage_crossstep.md), summing \(j+6\) gives 5,505,310,658,582,206 bits as a strict lower bound on the log of the product. The saving is below 0.151%. The LCM requires **over 687.12 decimal TB**. Even one dense write at 320 GB/s for each of the first \(L+1\) products takes over 22,618 years. These statements concern dense evaluation with this universal modulus.

The previous 50% model targeted all surviving exponents through 420,552,290. The eight additional gap classes remove 36,162 of those tests. Covering exactly the same possible hits now takes 9,076,204 tests, or about 724,656 T4-years at the borrowed 6.689922 ms rate. This preserves the previous prefix for comparison. Its prior probability was a heuristic. [Assumptions](grid_heritage_binary.md#trial-screen-and-price-of-direct-testing)

## Reproduction

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_selector.py --grid --digits
~~~
