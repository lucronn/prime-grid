# What survives compressing the prime count into remainders

One compressed calculation selected just **\(t=45,759,347\)**. Its 100,157,250-digit number cleared every possible prime divisor through \(2^{45}\). Its primality remains unresolved. Three equally valid cutoffs gave no selections after compression.

On a separate reduced test the same rule found 61 primes in 1,250 picks versus 71.86 expected from uniform picks. All 3,656 primes in that panel shared their compressed inputs with a composite. I found no predictive advantage that justifies a long power on the selected number.

The new control screen also proved **12,836 additional prize-size numbers composite**, leaving **6,279,994**. [Replay](grid_heritage_slot.py) · [Updated mask](grid_heritage_slot.bits) · [Starting mask and candidate definitions](grid_heritage_shift.md)

## An exact coefficient

Use \(W=273992304024574539740328983693440,\ D=2^{21},\ M=2D,\ B=Wt^2,\ N=1+B^D\) on the 6,292,830 multipliers that cleared \(2^{41}\). Put \(x=(N-1)/M\) and take the prime \(\ell=13\cdot2^{20}+1=13,631,489\).

Use formal symbols with \([a][b]=[ab]\), discarding ordinary products above the largest requested label. Let \(\psi_\ell([a])=[a^\ell]\) extended linearly. For integer coefficients define
\[
 \mathcal D(A)=(A^\ell-\psi_\ell(A))/\ell\bmod\ell .
\]
Frobenius modulo \(\ell\) makes every division exact. Computing the numerator modulo \(\ell^2\) suffices. The [earlier prime-exponent method](proth_cm58wraplogband.md) used this kind of powering for a Proth family.

For \(A=\sum_{1\le a\le N,\ a\equiv1\bmod M}[a]\), the coefficient of \([N]\) in \(\mathcal D(A)\) is the prime indicator. Indeed every prime divisor of N is one modulo M because B has order M there. All divisors are therefore included. If \(p^e\parallel N\), then \(e<333295293/41<\ell\). Distributing each prime exponent across the slots gives the coefficient in \(A^\ell\) as
\[
 \prod_{p^e\parallel N}\binom{\ell+e-1}{e}.
\]
Each factor has \(\ell\)-valuation one by the product formula for the binomial coefficient. The number \(N=1+(B^{D/2})^2\) is never a proper power by Mihăilescu's theorem, since the smaller of the only consecutive perfect powers 8 and 9 is not a square. Therefore the diagonal contributes zero and a composite has at least two distinct primes. A prime contributes exactly \(\ell\) before division. One can use the same A through the largest label for all coefficients. Their sum gives an exact count since the number of labels is below \(\ell\).

The addition chain \(1,2,3,6,12,13\), twenty doublings and one final multiplication uses 26 Dirichlet products. An explicit table through even the first N has more than \(2^{332192786}\) entries. The short chain still needs an economical way to evaluate its chosen coefficients.

### Removing all large inputs

For any integer \(1\le s\le2^{41}\), replace the cutoff by \((N-1)/s\) and call the table \(A_s\). Every proper divisor remains since its complement exceeds \(2^{41}\). Only the \(\ell\) assignments containing N itself have been lost at this coefficient. Thus
\[
 [N\text{ prime}]=1+\operatorname{coeff}_N\mathcal D(A_s)\pmod\ell.
\]
The replay tested the full product on \(N=1+36t^4,\ 1\le t\le10,\ \ell=53\). It recovered exactly positions 1, 2, 3, 5 and 8. It also checked both \(s=1,2\) by literal products at \(N=1+144t^4,\ t=1,\ldots,4\).

## The compressed calculation

Fold the indices into residues modulo \(MK\) **before** multiplication, keeping the residue 1 for N. Choose \(MK\mid W^D\). There are \((7D-21)(D+1)^{14}>2^{317}\) such periods, including every allowable power of two. Only units can multiply to one. Among them the subgroup one modulo M has size \(h=\varphi(MK)/\varphi(M)\). Here \(\ell\nmid hK\), since every prime divisor of W is below \(\ell\).

In the subgroup algebra let U be the sum of all elements, so \(U^2=hU\). For the original inclusive cutoff the folded unit input is \([1]+(x/K)U\). Raising to \(\ell\) permutes the subgroup elements in the diagonal term. Write \(d(y)=(y^\ell-y)/\ell\bmod\ell\). The proposed replacement for the prime indicator is then
\[
         F_K(x)=h^{-1}d(1+hx/K)\pmod\ell .
\]
For a truncated cutoff with \(sMK\mid W^D\) the input is \((x/(sK))U\), so the replacement becomes
\[
         F_{s,K}(x)=1+h^{-1}d(hx/(sK))\pmod\ell .
\]
For every dyadic K the latter equals one exactly when \(d(x/s)=0\). This condition can be tested using \(x\bmod\ell^2\) alone. The replay compares the formulas with literal finite products on the reduced grids.

| Cutoff divisor s | Marks equal to one on the starting mask |
|---:|---:|
| 1 | 0 |
| 2 | 1 at \(t=45759347\) |
| 4 | 0 |
| \(2^{41}\) | 0 |

The disagreement is forced. As \(x\) is a unit modulo \(\ell\), simultaneous passes at 1 and 2 would imply \(2^{\ell-1}=1\bmod\ell^2\). The actual Fermat quotient is 5,243,653 modulo \(\ell\). Both exact coefficients always agree.

## All the common periods together have rank 14

Write \(x=r+\ell u\bmod\ell^2\) with \(0\le r,u<\ell\). The multipliers lie strictly between \(3\ell\) and \(4\ell\), so none vanish modulo \(\ell\). The power \(t^M\) takes at most 13 values modulo \(\ell\) by cyclicity, and the replay found all 13 classes of r. For every allowed K,
\[
 F_K(r+\ell u)=F_K(r)-u/K\pmod\ell .
\]
Indeed \(d(y+\ell z)=d(y)-z\bmod\ell\). The truncated formula has slope \(-1/(sK)\). Every reading is a linear combination of the 13 class indicators and u. The replay built the coefficient matrix for K equal to one and the 14 odd primes dividing W. Its rank was exactly 14. All classes occur with multiple u values, so this is also the rank on the full starting mask.

The bound covers every output coordinate after fixed linear combinations of these folded inputs and fixed endpoint corrections. Each resulting input has form \(L+xV\bmod\ell^2\), since the complete blocks each contribute a fixed vector. In a commutative residue algebra
\[
       \mathcal D(L+(r+\ell u)V)
       =\mathcal D(L+rV)-u\psi_\ell(V)\bmod\ell .
\]
The power term is unchanged modulo \(\ell^2\) by the binomial theorem. This permits different fixed residue weights within a period. The argument uses the indicated complete blocks and fixed corrections. An adaptive cutoff carrying more information needs separate analysis.

### How sparse can a polynomial selection be?

The replay computed every x modulo \(\ell^2\) twice, once by two-digit squaring and once using GMP powers. There were 6,182,487 distinct keys. Every class r contained at least 474,928 distinct u values. Of the 12,836 newly proved composites, there were at least 948 distinct u values in each class.

A polynomial of total degree d in any of the readings restricts on each class to a polynomial of degree at most d in u. The number of roots gives two necessary conditions.

* If it vanishes at every newly proved composite and is nonzero somewhere, it needs degree at least **948**.
* If it is nonzero on one to fourteen positions of the starting mask, it needs degree at least **474,914**. In a class with a nonzero answer it must vanish on at least that many distinct u values.

The bounds concern support size. Selecting by equality to a particular value or sorting a score is a different operation. The singleton rule above uses equality.

Even arbitrary functions of all these folded inputs identify 450 further unresolved positions with a newly proved composite. For example \(t=41977918\) and \(47023719\) share \(x\bmod\ell^2=141350070924125\). The latter has divisor 2,225,740,972,033. The former cleared the extended screen. The collision alone gives no information on whether the former is prime.

## Actual prediction check

Keep W and the same distribution of multipliers, set \(D=2,\ M=4,\ \ell=53=13\cdot4+1\), and use \(s=2\). Draw 131,072 multipliers without replacement from the updated mask using seed 53. Trial division through 1,024 and removal of multiples of 53 among t leave 63,597 controls. One of the thirteen possible residue classes was removed because 53 divides those labels. The size bound after screening implies all prime multiplicities are below 53.

The test selected 1,250 positions, including **61 primes and 1,189 composites**. Across the whole panel, 3,656 were prime. Uniform selection would average 71.86 primes. The [order proof](grid_heritage_signal.md) certified the prime labels. FLINT independently checked every pick. All prime labels shared a key with at least one composite in the sample. For a small example with \(W=6\), the prime 22,127,617 and composite \(147622501=13\cdot61\cdot186157\) have identical folded inputs for every allowed common period.

## Matching a composite to every key on the extended family

Allow larger t with the same W and D. Set \(Y=2^{41}+2^{37}=2336462209024\). The next active trial prime is \(q=2336940359681\). Given an original t, choose \(0\le k<q\) such that \(t+\ell^2 k\) is a root of \(N_z=0\bmod q\). Now use
\[
              t'=t+\ell^2(k+jq),\qquad 0\le j<2^{37}.
\]
Every choice keeps the original x modulo \(\ell^2\), hence every folded input, and forces q as a divisor. For each active prime \(p\le Y\), the step in j is invertible and at most M classes of j are excluded. Across all 20,202 active primes the number of forbidden choices is at most
\[
  \left\lfloor 2^{37}\sum_p M/p\right\rfloor+20202 M
  \ \le\ 124555348427 < 2^{37}.
\]
The replay rounds each summand up in units of \(2^{-60}\). So some \(t'<2^{127}\) clears the common screen and is composite. For the first survivor \(41974809\), the explicit match \(243549886918842939358901334\) has a 178,700,240-digit composite label. This shows the limitation of a universal primality claim based solely on the folded inputs across the enlarged range.

## Independent screening and time estimate

The additional 1,121 active primes through Y removed 12,836 candidates. Direct substitution verified every new exclusion. The selected \(t=45759347\) also cleared 515,687 eligible primes above Y through \(2^{45}\). An independent sieve over \(j\) with \(p=1+Mj\) and direct GMP powers reproduced the full single-label check on 556,258 eligible primes. The label has no primality certificate.

At the common screen through Y the optimistic independent model has \(p=e^\gamma\log_2(Y)/332192809\), or **3,146,479 tests** for 50% discovery. The projected cost at the borrowed T4 Mersenne timing is **221,732 T4-years** before proof. The [direct Mersenne estimate](grid_census.md) is 165,479. The [updated surviving mask](grid_heritage_slot.bits) uses one bit per multiplier starting at 41,974,809, low bit first.

The full replay took 8.25 CPU seconds in the Python process and about 0.68 CPU seconds in the native sieve. To reuse the saved mask and skip the second full key calculation and individual trial screen, omit the full flag.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_slot.py --full
~~~
