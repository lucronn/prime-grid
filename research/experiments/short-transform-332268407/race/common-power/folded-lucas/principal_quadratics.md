# Eight binary quadratic tests for the Proth list

Every prime in the [4,798,585-input list](proth_diffusion_cm.md) passes eight tests of the form
\[
               ax^2+bxy+cy^2=n,\qquad \gcd(x,y)=1.
\]
Only 18 forms occur across the entire list, with coefficients at most 29. A complete search on five smaller lists kept all 80 primes and rejected all 140 composites. A separate composite passed all eight tests, so the final Proth proof is essential.

On 463,838 already factored inputs, the recorded factors alone exclude all but 1,711 under the new tests. They exclude all but 13,899 under the earlier [degree-32 norm](principal_norm_pool.md). The two conditions together leave just 205 in this historical check. These are controls on previously rejected numbers. The live count remains 4,798,585.

The shared solver below needs \(2^{110730947}\) starting residues per coordinate chart at prize size. The one-year budget requires a new way to decide the first equation, \(x^2+y^2=n\), in about four seconds per input.

[Form selection, known-factor checks and cost calculation](principal_quadratics.py) · [Shared solver and direct controls](principal_quadratic_lift.py)

## Selecting the tests

Use \(m=332192807,\ n=1+2^m k,\ k=2+3t,\ 0\le t<2^{26}\). Each n is 17 modulo 24. The sieve removes factors through \(2^{34}\) and sets aside the cases \(k=2s^2\).

Take \(D=1,2\) first. For each \(\ell=5,7,11,13,19,17\) in that order, take \(D=\ell\) if n is a square modulo \(\ell\), and \(D=3\ell\) otherwise. There is one adjustment before this rule. If the squarefree part of k is supported entirely on 2 and the six listed primes, replace the largest odd prime of that squarefree part in the list by 23. A direct enumeration of \(k=d j^2\) over the 64 possible squarefree d that are 2 modulo 3, followed by the actual sieve mask, made this change on 2,934 labels. There were 260, 436, 470, 492, 576 and 700 replacements of 5, 7, 11, 13, 17 and 19 respectively.

The test at D is that \(-D\) be a square at every prime factor q of n. The Jacobi symbol of \(-D\) at n is always positive by quadratic reciprocity and \((3/n)=-1\). This proves prime retention. The choice uses only n modulo primes up to 23, evaluated from m and k.

The adjustment matters because \(-2k\) is already a square at every q, with square root \(2^{-(m-1)/2}\bmod q\). The first two selected squareclasses \(-1,-2\) are independent. The other six have distinct private prime coordinates. The class of \(-2k\) contains an odd prime outside these six and 3 after adjustment. Thus the eight checks are independent as characters on the allowed residue classes. Actual prime factors of a particular list need not be uniformly distributed among these classes.

## Explicit form library

Use discriminant \(-\delta\), where \(\delta=D\) if \(D=3\bmod4\), otherwise \(\delta=4D\). Each row gives all reduced forms needed, writing \([a,b,c]\) for \(ax^2+bxy+cy^2\). When there are two, either suffices.

| D | Forms | D | Forms |
|---:|---|---:|---|
| 1 | [1,0,1] | 2 | [1,0,2] |
| 5 | [1,0,5] | 15 | [2,1,2] |
| 7 | [1,1,2] | 21 | [5,4,5] |
| 11 | [1,1,3] | 33 | [2,2,17] |
| 13 | [1,0,13] | 39 | [2,1,5] |
| 19 | [1,1,5] | 57 | [2,2,29] |
| 17 | [1,0,17] or [2,2,9] | 51 | [3,3,5] |
| 23 | [1,1,6] or [2,1,3] | 69 | [5,2,14] |

Every prime divisor of an eligible n is coprime to \(2D\). If \(-D\) is a local square everywhere, lift the roots to prime powers and combine by CRT. This gives a square root b of \(-\delta\) modulo \(4n\), using the prescribed parity modulo four. The form \([n,b,(b^2+\delta)/(4n)]\) represents n primitively at \((1,0)\). Reduce it by unimodular transformations. In reverse, complete any primitive representing point to a unimodular basis and read the middle coefficient of the transformed form to recover the square root. Enumerating \(0\le b\le a\le c,\ 3a^2\le\delta,\ b^2+\delta=4ac\), discarding imprimitive forms and those missing 17 modulo 24, gives the table. Negating y covers negative b.

The actual prime test on a survivor is \(3^{(n-1)/2}=-1\bmod n\). For an explicit false positive, take
\[
        n=1+1143068\cdot2^{21}=87481\cdot27402377.
\]
The replay constructs primitive representations at \(D=1,2,15,7,33,39,19,17\) using its two prime factors. This n fails the Proth test.

## Calibration from the archived factors

The [31-to-34-bit interval](proth_eta_band34.md) has 485,556 factor records on 463,838 distinct then-eligible labels. Given a recorded prime q, test the first two conditions by q modulo eight. On reaching \(q=1\bmod8\), use \((\ell/q)=(q/\ell)\) and \((3/q)=(q/3)\). Distinct labels stay in the table if every recorded factor passes through that column. Unrecorded factors can still fail. Direct powers independently checked 5,004 records including every pass of the eighth stage.

| Stage | Recorded factors left | Distinct labels left |
|---|---:|---:|
| Start | 485,556 | 463,838 |
| 1 | 242,886 | 226,691 |
| 2 | 121,733 | 112,397 |
| 3 | 61,199 | 56,142 |
| 4 | 30,659 | 28,030 |
| 5 | 15,356 | 14,053 |
| 6 | 7,618 | 6,963 |
| 7 | 3,743 | 3,401 |
| 8 | 1,884 | 1,711 |
| Earlier condition \(q=1\bmod64\) alone | 15,219 | 13,899 |
| Both | 225 | 205 |

The eighth stage leaves 0.388% of recorded factors, close to the uniform class model's 0.391%. These rows concern divisors of 32 to 34 bits. They supply no measurements of the unobserved large factors. Factoring a candidate already suffices to reject it.

## Annual cost and probability model

Assume the [rough-factor model](proth_rough.md) and independent candidate outcomes. Conditional on the product of r distinct factors, model their eight signs as uniform subject to the forced positive product. With repeated factors, at least one multiplicity is odd since n is a nonsquare. Fix all other signs and the remaining one is determined. Thus stage j gives a conditional survival fraction \(2^{-j(r-1)}\) in the sign model. The rough-factor count approximation uses the squarefree model.

Set \(M=4798585,\ u=(m+28)/34,\ p=e^\gamma/u,\ \alpha=2^{-j}\). The mean after j is estimated by
\[
  M p\,\frac{(u-1)^\alpha e^{-\gamma\alpha}}{\Gamma(1+\alpha)}
              \left(1+\frac1{u-2}\right)^{\alpha^2}.
\]
The following schedule is a set of required costs, with one T4 and one year as in the [earlier budget](proth_eta_stages.md). Each per-label limit includes every form needed at that stage.

| Stage | Input cap | Modeled mean left | Seconds per input allowed |
|---|---:|---:|---:|
| 1 | 4,798,585 | 2,311.8165 | 4 |
| 2 | 2,750 | 46.7057 | 900 |
| 3 | 100 | 6.4618 | 10,000 |
| 4 | 32 | 2.3845 | 24,000 |
| 5 | 22 | 1.4454 | 32,000 |
| 6 | 18 | 1.1246 | 40,000 |
| 7 | 16 | 0.9919 | 45,000 |
| 8 | 16 | 0.9315 | 55,000 |

The schedule costs 26,461,340 seconds. Reserve 1,000 seconds of setup and two slots of 2,256,001 seconds each for a proof and an independent repeat. Under the model the probability of no prime is 0.41696666, and the expected final composite count is 0.05674992. The sum of binomial Chernoff bounds for exceeding any input cap is below \(5.78\cdot10^{-11}\). Subtracting these three terms from one gives **52.628%** for the sufficient event that the pool contains a prime, no composite survives and every stage fits. This is conditional on a solver meeting all the costs.

## Shared search over all multipliers

For a fixed form Q, let \(2^h\) bound k. Take \(J=2,\ e=1\) for odd b, and \(J=4,\ e=3\) otherwise. Split into classes \(x=x_0+Ju,\ y=y_0+Jv\) with \(0\le x_0,y_0<J\) and \(Q(x_0,y_0)=1\bmod 2^e\). The polynomial
\[
               G(u,v)=(Q(x,y)-1)/2^e
\]
has even quadratic coefficients and at least one odd linear coefficient. For odd b this follows from the two partial derivatives modulo two. For even b use \(xQ_x/2+yQ_y/2=Q\). Interchange u and v as needed to make \(G_u\) odd. All actual points fit \(|u|,|v|\le R=2^{\lceil(m+h)/2\rceil}\) since \(Q(x,y)\ge3\max(x^2,y^2)/4\).

Take \(B=2^r,\ 2r\le m-e,\ T=R/B\). For every \(v_0\bmod B\) Hensel lifting gives a unique \(u_0\bmod B\) with \(G=0\bmod B\). Write \(u=u_0+Bu',\ v=v_0+Bv'\). The next r bits require
\[
 u'=C+Fv'\bmod B,\qquad
 C=-\frac{G(u_0,v_0)}{B}G_u^{-1},\quad F=-G_v G_u^{-1}\bmod B.
\]
This uses the [continued-fraction procedure](proth_diffusion_fareyaggregate.md) for all 18 forms. Take the last convergent \(p/q\) of \(F/B\) with \(q\le2T\), and put \(w=qF-pB\). Since \(|w|<B/(2T)\), the possible lines
\[
                 qu'-wv'=qC+jB
\]
in \([-T,T]^2\) number at most two when \(4T^2<B\). Indeed the range of the left side has length at most \(2T(q+|w|)<2B\). Enforce \(q\mid j-pv'\) as well. Dropping this congruence when q is even can admit extra points. The solutions then have direction \((w,q)\).

Along a retained line, divide G by \(B^2\) and solve a quadratic congruence in its integer parameter modulo \(2^{m-e-2r}\). The [existing root routine](proth_eta_strips.py) compresses singular roots into progressions. Test the remaining points for the full range, primitivity and multiplier requirements.

At prize size \(h=28,\ r=110730947\) suffices. The final quadratic uses 110,730,912 or 110,730,910 bits. An independent small check on all 54 classes at \(B=4096,T=16\) used 221,184 seeds and retained 117,583 lines. On small cases where \(4T^2<B\) fails the solver simply enumerates all relevant lines. Direct coordinate enumeration checked all 2,174 signed primitive points in 36 form and interval combinations. An additional 40 checks through \(m=1023\) recovered a point given its correct starting residue.

| m | h | Inputs | Final matches | Primes | Solver CPU ms | Direct Proth CPU ms |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 9 | 78 | 31 | 31 | 337.27 | 0.044 |
| 17 | 9 | 78 | 27 | 27 | 470.59 | 0.028 |
| 19 | 8 | 39 | 15 | 15 | 570.69 | 0.020 |
| 23 | 7 | 20 | 6 | 6 | 277.49 | 0.012 |
| 37 | 5 | 5 | 1 | 1 | 2,986.49 | 0.009 |

The solver generated these matches without using factors or roots of the inputs. Independent factorization checked every intermediate stage. The tested line search reduces the exponent of exhaustive enumeration relative to a direct scan over a coordinate of size roughly \(2^{(m+h)/2}\). Its remaining number of seeds is prohibitive. The archive run took 2.92 seconds elapsed and the search replay 6.23 seconds, each on a single low-priority CPU thread with peak resident memory below 146 MB.
