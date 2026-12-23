# How much can an adaptive polynomial family improve the odds?

A candidate can depend on many independent parameters, including parameters chosen from primes. A selection rule can change the formula after seeing earlier sieve results. Under the local sampling conditions below, a family that is linear in one parameter has a **local multiplier below 175** at the first size setting. The bound is unconditional. Allowing nonlinear dependence on every parameter raises the bound to **191 under GRH**. These calculations even grant free exclusion of all primes through the cutoffs in the table.

The multiplier measures avoidance of divisibility by small primes. Translating it into discovery odds requires the separate prime-density heuristic below. The estimated minimum at the first nonlinear setting is **835,618 independent tests** for a 50% chance. A shortcut based on additional information about the actual multipliers could change these odds. [Numerical bounds and finite controls](principal_adaptive_density.py) · [Earlier one-variable result](construction_short.md)

## Local experiment

Let \(P,Q\) be nonzero integer polynomials in \(1\le r\le2^{256}\) variables, of total degree at most \(D=2^L\) and coefficient magnitudes at most \(2^D\). Choose one variable X, writing the rest as Y. At an unscreened prime q the candidate is at risk whenever
\[
                      P(X,Y)=0,\qquad Q(X,Y)\ne0 \pmod q .
\]
For a polynomial candidate use \(Q=1\). For a rational expression \(P/B\), include B in Q. The condition above then detects divisibility where the denominator is a unit. A polynomial product of extra nonvanishing requirements can also be included in Q, subject to the same size cap. For example, prime-valued input parameters are often modeled as independent uniform nonzero residues at small q. Include their product in Q. The actual primes used as inputs must exceed the q being considered for that particular interpretation.

Let \(V_q\) be the number of the displayed pairs over the full field and put \(\rho(q)=V_q/q^{r-1}\). Only assume a local rejection probability of at least \(\rho(q)/q\). Full uniformity suffices, as does uniform sampling conditional on the specified nonvanishing requirements, since they contain every counted pair and conditioning shrinks the denominator. Empty conditional domains cannot supply an input. More restricted distributions need a new check.

The multiplier is the product over primes of the probability of escaping the local test divided by \(1-1/q\). Bound it above by using
\[
            \frac{1-\rho(q)/q}{1-1/q}
\]
at unscreened q and \(1/(1-1/q)\) at screened q. Grant all primes through \(2^J\) and **up to \(2^{78}\) arbitrary larger primes** as screened. Every bound below holds for every finite initial product, hence for its upper limit. One can always extend a shorter product through the entire free initial interval.

* **Affine.** Write \(P=A(Y)X+C(Y)\), with \(A\ne0\). Require \(Q(-C/A,Y)\ne0\) as a rational function.
* **General.** Require at least one irreducible factor F of P over the rationals that has positive X degree and does not divide Q. Take F primitive with integer coefficients. Assume GRH for the Riemann zeta function and the Dedekind zeta functions of the number fields constructed below.

| Setting | L | J | Multiplier ceiling | Independent attempts | Union bound minimum |
|---|---:|---:|---:|---:|---:|
| Affine | 29 | 84 | 175 | 912,017 | 657,882 |
| General | 29 | 152 | 191 | 835,618 | 602,771 |
| General | 4,126 | 16,584 | 20,474 | 7,796 | 5,624 |
| General | 1,750,030 | 7,000,200 | 8,643,000 | 19 | 14 |
| General | 2,000,030 | 8,000,200 | 9,878,000 | 16 | 12 |
| Affine | 2,000,030 | 4,000,100 | 7,537,000 | 21 | 16 |

For the final two columns assume each attempt has prime probability at most the ceiling divided by \(99{,}999{,}999\log 10\), using natural logarithms. This is an extrapolation of the usual local-density model to the actual candidate size and parameter set. GRH alone gives no such finite-sample probability. For probability cap p the columns take ceilings of \(-\log 2/\log(1-p)\) and \(1/(2p)\). A uniform conditional cap given all previous misses suffices for the first bound by multiplying successive failure probabilities. The second uses marginal caps only.

At 2,256,001 seconds per full test, 365 days fit 13 tests even before confirmation. In the general depth-1,750,000 example the modeled union bound over 13 attempts is below 48.80%. In the depth-2,000,000 affine example it is below 42.56%. The general depth-2,000,000 example needs 16 attempts under the conditional assumption. These are requirements for a strategy spending a full test on each selection. [Cost model](proth_eta_stages.md)

## Composition, adaptive queries and exceptions

Binary arithmetic expressions of depth t using addition, subtraction, multiplication and division on parameters and integer constants bounded by \(2^{2^{29}}\) fit \(L=t+30\). Carry numerator and denominator without cancellations. Total degrees at most double at each layer. If b bounds the base-two log of the coefficient 1-norms of the nonzero polynomials, \(2b+1\) suffices at the next layer, including cross multiplication of fractions. Thus \(b\le(2^{29}+1)2^t-1\). Any extra polynomial nonvanishing conditions in Q must also fit the degree and height bounds. The applicable factor or affine hypothesis must still hold. A formula with a very high formal degree may fit a smaller setting after simplification. A depth bound by itself supplies no runtime estimate.

Suppose the parameter residues are independent between primes in the local model. At each step, choose the next prime and any residue question there using only previous answers and independent coins. A terminal path fixes its formula, its nonvanishing conditions and its queried primes. At every fresh prime the parameters still have their original local law before the nonvanishing conditions. This follows by conditioning on the path, whose event depends only on the queried residues and coins. Apply the bound on each path, counting the queried primes against the screening allowance. The same reasoning permits choosing the next formula from earlier trials given fresh local data. Reusing a parameter after seeing its behavior at an uncounted prime requires a separate justification.

For counterexamples, at each q one could switch from X to \(X+1\) just when \(X=0\bmod q\). Each fixed formula loses one class while the switch avoids every loss. That q must count as queried. Likewise \(P=Q=X\) avoids every zero on \(Q\ne0\), so the condition on an independent numerator factor matters. A lookup of a fixed large integer with no free parameter and selection based on an actual large cofactor both require different analysis. A bounded interval of integers also fails literal residue uniformity at sufficiently large primes. The table quantifies what the local-product mechanism alone can supply.

## Elementary affine proof

Write \(s=\deg_X Q\) and set
\[
               U(Y)=A(Y)^{s+1}Q(-C(Y)/A(Y),Y).
\]
It is nonzero, has integer coefficients and degree at most \(D^2+D\). Indeed \(Q_i(Y)X^i\) contributes at most \((D-i)+iD+(s+1-i)(D-1)\). Each input polynomial has at most \((r+1)^D\) monomials, hence 1-norm at most \(2^{258D}\). The 1-norm bound for U gives at most \(258D(D+2)\) bits in the logarithm of any nonzero coefficient.

Take \(x=2^J\). At most \(258D(D+2)/J\) primes above x divide a chosen nonzero coefficient. At every other prime, the fraction of Y with \(U(Y)=0\) is at most \((D^2+D)/q\) by the polynomial zero bound. Every other Y gives the unique X with \(P=0\), and there \(Q\ne0\). Thus the local factor is at most \(1+(D^2+D)/(q(q-1))\). Summing over all integers above x and charging both exceptional and screened primes by \(1/x\) gives
\[
        \log(\text{tail multiplier})
       \le \frac{D^2+D+2^{78}+258D(D+2)/J}{x}.
\]

For completeness the initial product through x is at most \(e(\log x+5)\). At a dyadic endpoint \(\vartheta(x)=\sum_{p\le x}\log p\le 2x\log 2\) by bounding each dyadic interval with a central binomial coefficient. From \(\log(x!)\ge\sum_{p\le x}\lfloor x/p\rfloor\log p\),
\[
 \sum_{p\le x}\frac{\log p}{p-1}
 \le\log x+2\log 2+2\sum_{n\ge2}\frac{\log n}{n^2}
 <\log x+4 .
\]
The final sum uses the first term and the integral from two. With \(\delta=1/(\log x+4)\), the log ratio of the initial product to the truncated Euler product at \(1+\delta\) is at most \(\delta\sum_{p\le x}\log p/(p-1)\le1\). Now use \(\zeta(1+\delta)\le1+1/\delta\). No hypothesis on zeros of zeta functions enters this proof.

## A different specialization for every prime band

For \(x=2^j,\ j\ge J\) and \(x<q\le 2x\), choose all \(r-1\) entries of Y independently from \(0,\ldots,H-1\), with \(H=r x^2\). Use the same Y across this band. Change the sampling box for the next band. For each residue vector the probability is at most
\[
             q^{1-r}(1+q/H)^{r-1}\le q^{1-r} e^{2/x}.
\]
Consequently the expected number of X roots passing \(Q\ne0\) is at most \(e^{2/x}\rho(q)\).

A specialization is good if both F and P keep their X degrees and the symbolic X resultant of F and Q is nonzero on evaluation at Y. The resultant is a nonzero polynomial since F is irreducible of positive X degree and does not divide Q. The product of both leading coefficients and the resultant has degree at most \(2D^2+2D\). The probability of a bad specialization is at most \((2D^2+2D)/H\).

For a good specialization choose **one** primitive irreducible integer factor g of \(F(X,Y)\) of positive degree. This choice remains fixed for the band. Then g divides the nonzero specialized P. The resultant \(R=\operatorname{Res}(g,Q(X,Y))\) is a nonzero integer. For \(q\nmid R\) each distinct root of g modulo q contributes a counted root of P. This argument needs no irreducibility theorem about generic multivariate specializations.

The specialized P and Q have maximum coefficient at most \(2^{h_j}\), where \(h_j=D(514+2j)\), by their 1-norm bounds and \(H\le2^{256+2j}\). The factor bound \(\|g\|_\infty\le 2^D\sqrt{D+1}\,2^{h_j}\) follows by bounding each elementary symmetric coefficient by \(2^D\) times the Mahler measure, using multiplicativity and the bound by the Euclidean coefficient norm. The two Sylvester determinants for R and for g with its derivative have at most \(2D\) rows. Hadamard gives
\[
   \log |R|,\ \log|\operatorname{lc}(g)\operatorname{disc}(g)|
     \le 2D(h_j+D+3L+2)\log 2
     \le B_j=2D^2(518+2j).
\]
This uses natural logs and \(L\ge29\). It avoids a coefficient-height assumption on the original multivariate factor F.

Let \(n_g(q)\) count distinct roots of g. For \(x<y\le2x\), apply the [one-variable GRH bound](construction_short.md) with degree cap D and discriminant bound \(B_j\). It gives
\[
   \sum_{x<q\le y}\frac{1-n_g(q)}q
   \le \frac{A_j}{\sqrt x}+\frac{4D B_j}{x\log x},\qquad
   A_j=\frac{129 B_j}{160}+
         \frac{D+1}{16}\left(\frac{129\log x}{32}+\frac{65}{16}\right).
\]
In detail, the degree-one prime ideal count with the exceptional discriminant primes removed gives a bound for \(\left|\sum_{q\le t}(1-n_g(q))\log q\right|\) of \(\sqrt t(B_j\log t/5+(D+1)\log^2t/16)+D B_j\) for \(t\ge x\). Partial summation against \(1/(t\log t)\) gives the displayed formula. [Grenié and Molteni, equation (1.3)](https://arxiv.org/pdf/1602.03515#page=3)

Drop the roots at primes dividing R, costing at most \(D B_j/(x\log x)\). Dropping roots at \(s_j\) extra screened primes costs at most \(D s_j/x\). These losses use at most D roots at each prime, even when the original multivariate polynomial specializes to zero modulo q. Set the protected root count to zero for bad lines. The sum of \(1/q\) in the band is at most one. Averaging over lines therefore adds at most \((2D^2+2D)/x^2\). Replacing the expected protected count by its lower contribution to \(\rho(q)\) multiplies that count by \(e^{-2/x}\), adding at most \(2/x\) to the upper bound on the sum of deficits. This follows from \(1-cz=c(1-z)+(1-c)\) with \(c=e^{-2/x}\).

The log local factor is at most \((1-\rho(q))/q+1/(q(q-1))\), taking \(\rho=0\) at screened primes. Sum the preceding bounds over dyadic bands, allowing an incomplete final band. Put \(X_0=2^J,\ v=1/\sqrt2,\ w=1/(1-v)\). Write \(\Delta A=A_{J+1}-A_J\), and likewise for B. Both increments are constant. The logarithm of the total tail is at most
\[
 \frac{A_Jw+\Delta A\,v w^2}{\sqrt{X_0}}
 +\frac{10D(B_J+\Delta B)}{X_0\log X_0}
 +\frac{4(2D^2+2D)}{3X_0^2}
 +\frac{5+D2^{78}}{X_0}.
\]
The 5 includes 4 from the sampling error and 1 from the log remainder. For the initial product use the earlier RH estimate
\[
 \prod_{q\le X_0}(1-1/q)^{-1}
 \le \log X_0\ \exp\left(\gamma+
       \frac{(5\log X_0+8)/16+2}{\sqrt{X_0}}\right).
\]
The replay evaluates all six rows with 160-bit ball arithmetic.

## Controls on finite fields and actual small primes

The replay tested 5,476 specializations of four polynomials in three variables against complete enumeration at every prime from 5 to 23. It verified 26,773 protected root occurrences and explicitly discarded 7,658 at resultant primes. For the affine example it separately counted the admissible linear roots using U. In a CRT experiment each of 17 adaptive leaves preserved uniformity at the unqueried prime.

Take distinct primes \(1024<u<v\le2816\) and \(n=1+(2+3uv)2^m\). For \(q>3\), given nonzero u and v, the equation \(q\mid n\) excludes one v per u unless \(q\mid 1+2^{m+1}\), which excludes none. All these labels meet the base-three Proth criterion's hypotheses. The program sieved through 97 and used the finite product through 1,024 for the estimate. FLINT and a separate Proth power agreed on every survivor.

| m | Prime input pairs | Survivors | Primes | Truncated estimate |
|---:|---:|---:|---:|---:|
| 29 | 27,966 | 13,424 | 3,078 | 3,074.64 |
| 37 | 27,966 | 11,916 | 2,332 | 2,382.55 |
| 41 | 27,966 | 13,458 | 2,594 | 2,529.39 |

These samples illustrate finite deviations. The analytic multiplier bound and the heuristic extrapolation have different scopes. Replay with Python 3.12 and python-flint 0.9.0 took 0.43 user CPU seconds at low priority, peaking at 36.7 MB resident memory.
