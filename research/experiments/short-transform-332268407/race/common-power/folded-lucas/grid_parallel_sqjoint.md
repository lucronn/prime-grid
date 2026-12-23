# One smooth power chain per half gives the product of all prime labels

On the [balanced grid](grid_parallel_sqlines.md), a single intermediate gcd and a final gcd per half give the **exact product of every prime label**. The difference of the gcds identifies the first and last prime positions directly. Prime factors shared by several composite labels cancel. The method works for any subset of each half.

The [replay](grid_parallel_sqjoint.py) checked 1,088 smaller labels, 78 halves, and 248 additional subsets. It found all 36 primes, including both positions in each of five halves with two primes. The aggregate calculation was slower than separate tests in the measured groups. One residue for the larger half of the 7,146,230-label screen needs at least 148.37 decimal TB. No prize-size modular power was computed.

## Exponents and the two groups

Write
\[
 a_r=4v+2,\qquad b_r=4r+2,\qquad N_r=1+2^{a_r}3^{b_r},
 \qquad U=2^v3^r .
\]
Here \(H=83048203,\ 1\le r\le52397582\), and v is \(H-\lfloor r\log_2 3\rfloor\), increased by one when necessary for \(r+v\) odd. Thus \(H\le\log_2 U<H+2\), and v strictly decreases with r. Indeed \(v=H-r-2\lfloor r(\log_2 3-1)/2\rfloor\). All prime divisors exceed three, and the [constant-root proof](grid_parallel_sqgenerate.md) gives \(\operatorname{ord}_{N_r}(5)=N_r-1\) at each prime label.

Put a label in the first half when \(2^{a_r}>3^{b_r}\), and in the second otherwise. Interval arithmetic certified both endpoints in each group.

| Group | r range | First \((a_r,b_r)\) | Last \((a_r,b_r)\) | Minimum dominant power |
|---|---|---|---|---|
| Binary | \(1\) through \(26198791\) | \(332192810,6\) | \(166096410,104795166\) | \(2^{166096410}\) |
| Ternary | \(26198792\) through \(52397582\) | \(166096406,104795170\) | \(6,209590330\) | \(3^{104795170}\) |

Fix any nonempty subset in one group. Let \(\ell=2\) or 3 be its dominant base and \(D=\ell^s\) its least dominant power. **No label in the subset has a proper divisor greater than one congruent to 1 modulo D.**

To see this, at the endpoint with dominant power D, write \(N_*-1=DM_*\) with \(M_*<D\). A split \((1+cD)(1+dD)\) with \(c,d\ge1\) is impossible there by size. At any other label write \(N-1=D\ell^t M\), where \(t\ge4\) and \(M\le M_*/16\), since the exponents in each coordinate differ by at least four. Also \(N-1<256D^2\), since all \(N-1=36U^4\) are within a factor 256 of one another.

The split would give \(c+d+cdD=\ell^t M\). If \(t<s\), then \(\ell^t\mid c+d\), whereas \(c+d\le cd+1<\ell^t/16+1<\ell^t\). If \(t\ge s\), then \(D\mid c+d\), forcing \(cd\ge D-1\) and \(N-1\ge D^3\), impossible for \(D>256\). Any divisor congruent to 1 would give such a split because its complement has the same residue.

## A cancellation that retains exactly the primes

For the selected labels let
\[
 P=\prod N_r,\qquad
 E=\operatorname{lcm}_r(N_r-1)=2^{\max a_r}3^{\max b_r}.
\]
Form \(E_0\) by replacing the exponent of \(\ell\) in E by \(s-1\). Compute
\[
 Z=5^{E_0}\bmod P,\quad g_0=\gcd(P,Z-1),\qquad
 g_1=\gcd(P,Z^{E/E_0}-1).
\]
The second power continues the first chain by squaring or cubing, since \(E/E_0\) is a pure power of \(\ell\). Then
\[
 \boxed{\displaystyle \frac{g_1}{g_0}=\prod_{\text{prime labels}}N_r.}
\]

Indeed \(g_0\mid g_1\). At any prime \(p\mid g_0\), the quotient \((5^E-1)/(5^{E_0}-1)\) is \(E/E_0\bmod p\), a unit because \(p>3\). Hence the full p-parts in the two gcds cancel even if p is repeated in a label or shared between labels. For \(p\mid g_1,\ p\nmid g_0\), the order of five divides E but not \(E_0\), forcing \(D\mid p-1\). The exclusion shows that every label containing p must equal p. Distinctness of the labels then gives multiplicity one. Conversely the full order at a prime label gives exactly these two divisibility conditions.

If the two gcds agree, the selected group has no prime. Otherwise
\[
 v_3(g_1-g_0)=\min_{\text{prime labels}}(4r+2),\qquad
 v_2(g_1-g_0)=\min_{\text{prime labels}}(4v+2).
\]
In the expansion of the prime product minus one, the least exponent for each base occurs at a unique singleton, and \(g_0\) is coprime to six. The first minimum locates the smallest r. The second gives the smallest v, hence the largest r by strict monotonicity. These two locations require no division of large gcds or search over subsets.

## Experiments and size limit

At odd heights 7 through 83 the replay used all \(1\le r\le\lfloor H/\log_2 3\rfloor\), with the same adjustment to v. Of 78 halves, 68 contained shared prime factors and 75 had \(g_0>1\). At height 77 the first half had prime labels at \(r=4,18\). Its intermediate gcd was 2,208,361,909, and the two valuations returned \(r=4,\ v=49\), with the latter corresponding to \(r=18\). Every product matched both FLINT primality and the individual signed test. The program also verified every nonempty proper subset at heights below 20.

Median of five runs on one low-priority thread, in CPU milliseconds, including the group products and the division of the gcds.

| H | Labels per half | Two shared chains | Separate signed powers |
|---:|---:|---:|---:|
| 33 | 10 | 0.154 | 0.083 |
| 51 | 16 | 1.255 | 0.213 |
| 83 | 26 | 8.236 | 0.769 |

For the two complete unscreened halves the binary logarithms of E are 498,289,218.367 and 498,289,219.564. Consider instead any partition of the [7,146,230 screened labels](grid_parallel_sqlines.md) into batches within halves, running a separate exact exponent chain for each batch. Every \(N_r-1>2^{332192817}\). A batch of k labels has at least \(332192817k\) bits in its modulus, and its target exponent E requires at least 332,192,817 multiplications starting from five by the doubling bound, even allowing inversions. In a model writing one full-width residue per multiplication, the total writes for all batches at 320 GB/s alone take over **9,768 years**. This bound concerns the explicit multiplication chains and that memory model. A direct computation of the gcd difference or its valuations could bypass them.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjoint.py
~~~
