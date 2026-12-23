# Between 36 and 38 fixed XOR answers for a 50% chance

Take \(N=15\,875\,415\) positions with independent Bernoulli
winner flags, common \(p=1.78825/N\). Ask a single fixed batch of
\(b\) binary parity questions and use at most \(K=12\) individual
guesses. Under these assumptions the following hold.

* With **35 answers** or fewer, every decoder has success probability
  below **48.865%**.
* With **38 answers**, a direct construction succeeds with probability
  at least **52.06295%**.

The exact minimum in this model is 36, 37 or 38. This is a bound
on information given perfect parity answers. It presumes an oracle
for batch prime-count parity, such as the primitive discriminant in
the [joint test](proth_diffusion_fareyjoint.md). Computing those
answers cheaply and validating the probabilistic model at this size
remain open. [Interval certificate and controls](proth_diffusion_fareyfixed.py)

## A fixed construction

Set \(m=12(2^{19}-1)=6\,291\,444\). Use two disjoint pools of
\(m\) labels each. Within each pool assign each nonzero 19-bit
word to exactly 12 labels. Use disjoint bit coordinates for the
pools and ignore the remaining labels. For each bit ask for the
parity of the winners whose assigned word has that bit set.

When the first answer word is nonzero, guess its 12 labels.
Otherwise do the same in the second pool if its answer is nonzero.
A singleton winner in the first pool guarantees success. Zero first
pool winners and a singleton winner in the second pool also guarantee
success. These disjoint events have combined probability
\[
          mp(1-p)^{m-1}\big(1+(1-p)^m\big)>0.52062959.
\]

## Bound at a single multiplicity threshold

Fix the columns \(c_i\in\mathbf F_2^b\) of the query matrix.
The observation is \(Y=\bigoplus_{i:X_i=1}c_i\) with independent
\(X_i\sim{\rm Bernoulli}(p)\). After fixing any private randomness,
for each \(y\) use the set of guesses on the path of successive
failures. There are at most \(K\) of them, and success is exactly
the event that one of those labels wins. The bounds therefore
also cover randomized codes and adaptive terminal guesses.

Write \(r_i\) for the multiplicity of column \(c_i\), including
the zero column if present. Fix \(t\ge K\). Call \(i\) light if
\(r_i\le t\), and let \(n_t\) be the number of light labels.
Write \(H_t\) for the light winner count. Let
\(q_r=\min(1,K/r)\).

### Zero or one light winner

Condition on all column winner counts \(H_c\). The output is fixed,
and winners are uniformly located within each column. Ignoring
collisions in a column costs at most
\[
 \epsilon=K N p^2/2.
\]
Indeed, for a column of size \(r\) each guessed label in it has
success probability \(H_c/r\), which is at most
\(1_{H_c>0}/r+\binom{H_c}{2}/r\). Sum the second term across
columns, multiply by \(K\) and take expectations. The resulting
bound also covers the contribution restricted to \(H_t\le1\).
The first terms, summed over the guesses and capped at one, give
at most \(q_r\) for the smallest occupied column size \(r\).

For \(H_t=1\) this yields the contribution
\[
    S_t=p(1-p)^{n_t-1}\sum_{i:r_i\le t}q_{r_i}.
\]
For \(H_t=0\) the smallest occupied size exceeds \(t\). Sort all
labels by increasing multiplicity, breaking ties arbitrarily.
Writing \(r_{(i)}\) for the sorted sizes gives the contribution
\[
    D_t=\sum_{i=n_t+1}^N q_{r_{(i)}}p(1-p)^{i-1}
\]
by the position of the first winner. Both expressions are upper
bounds up to the single shared correction \(\epsilon\).

### Two or more light winners

Fix an output \(y\) and a guessed label \(i\), of any size.
Omitted superscripts denote deleting the indicated variables.
If \(i\) wins and \(H_t\ge2\), at least one other light label wins.
Sum over these witnesses \(j\), dividing by their count, to obtain
\[
 \Pr(Y=y,X_i=1,H_t\ge2)\le
 p^2\!\!\sum_{\substack{j\ne i\\r_j\le t}}\!
 E\frac{1_{Y^{-ij}=y\oplus c_i\oplus c_j}}{1+H_t^{-ij}}.
\]
For a heavy \(i\) the bound includes the extra case of exactly
one light winner. Each expectation is at most \(1/(1-p)\) times
the corresponding one with only \(i\) deleted. This follows by
keeping just the \(X_j=0\) event in the latter expectation. For
each realization, at most \(t\) light labels have the requested
column. Hence the sum after replacement is bounded by
\(t E[1/(1+H_t^{-i})]\). If \(n_t>0\) this expectation is at most
\[
     f_t=E\frac{1}{1+{\rm Bin}(n_t-1,p)}
         =\frac{1-(1-p)^{n_t}}{n_t p}.
\]
Use \(f_t=1\) when \(n_t=0\). Summing over the possible outputs
and guesses gives a simultaneous family of bounds on success \(P\),
\[
     P\ \le\ \epsilon+S_t+D_t+
             2^b Kp^2\,t f_t/(1-p).                           \tag{1}
\]

## A simultaneous certificate for all column distributions

For a fixed \(b=35\), put
\[
 d=-\log(1-p),\quad L=Nd,\quad x_t=n_t d,\quad
 \alpha_r=q_r-q_{r+1},\quad
 c=\frac{p}{(1-p)d},\quad C=\frac{2^b Kpd}{1-p}.
\]
Take all \(K\le t\le T=136\). Every \(x_t\) lies in \([0,L]\).
Summation by parts gives
\[
 \begin{aligned}
 e^{x_t}S_t&=c\left(q_t x_t+\sum_{r=K}^{t-1}\alpha_r x_r\right),\\
 e^{x_t}D_t&\le q_{t+1}
       -\sum_{r=t+1}^{T}\alpha_r e^{x_t-x_r}
       - q_{T+1}e^{x_t-L}.
 \end{aligned}
\]
The inequality replaces all \(q_r\) beyond \(T\) by \(q_{T+1}\).
Writing \(h(x)=\int_0^1e^{ux}\,du\), the last term of (1) after
multiplication by \(e^{x_t}\) is \(Ct h(x_t)\).

If \(P\ge z+\epsilon\) for \(z=0.488648\), the following
inequalities must therefore hold jointly for every threshold,
\[
 G_t(x)=c\left(q_t x_t+\sum_{r=K}^{t-1}\alpha_r x_r\right)
   +q_{t+1}-\sum_{r=t+1}^{T}\alpha_r e^{x_t-x_r}
   -q_{T+1}e^{x_t-L}+Ct h(x_t)-z e^{x_t}\ \ge 0.
\]
Each \(G_t\) is concave on the box. The negative exponentials of
linear forms are concave. For the final pair of terms,
\(h''(x)\le e^x/3\) for \(x\ge0\) and \(CT<3z\).

The replay generates trial points \(a_t\) and positive weights
\(w_t\) in floating point. It independently checks the following
strict inequality with 160-bit Arb interval arithmetic, where
\(G=\sum w_tG_t\) and \(g=\nabla G(a)\),
\[
 G(x)\le G(a)+g\cdot(x-a)\le
 G(a)+\sum_{t=K}^T\left[g_t(L/2-a_t)+|g_t|L/2\right]
       <-8.72\cdot10^{-7}.
\]
The middle bound maximizes the tangent separately in each
coordinate. The strict sign contradicts the simultaneous
inequalities even after dropping monotonicity of the \(x_t\).
Consequently \(P<z+\epsilon<0.488649209\). Fewer bits can be
padded with zeros, so the conclusion applies throughout \(b\le35\).

### Reproducing the numerical witness

The trial generator approximately equalizes the threshold bounds
and chooses weights to make the combined tangent nearly horizontal.
In its continuous approximation take \(c=1,\ L=Np\) and
\(C=2^b Kp^2/(1-p)\). For the first threshold choose
\(a_K=0.6641632446705825\). With \(s_t=\sum_{r<t}\alpha_r a_r\)
and \(y_K=e^{-a_K}(1+a_K+CKh(a_K))\), solve successively
\[
   q_t(1+a_t)+s_t+Ct h(a_t)=y_t e^{a_t},
   \qquad y_{t+1}=y_t-\alpha_t e^{-a_t}.
\]
Stop when the next solution would pass the mass limit. For
\(W_t=\sum_{r<t}w_r,\ R_t=\sum_{r<t}w_r e^{a_r}\), use
\[
 w_t=\frac{\alpha_t(1-W_t+R_t e^{-a_t})}
 {q_t a_t+s_t+Ct(h(a_t)-h'(a_t))}.
\]
These recurrences propose numbers only. The interval certificate
uses the original finite Bernoulli constants, accepts the generated
values as given and needs only their positivity, the stated
concavity check and the negative tangent bound.

For six labels, four possible columns, two terminal guesses and
\(p=1/7\), the replay also enumerated all 84 sorted column lists,
64 flag configurations and all terminal pairs per output. All 420
exact comparisons to (1) passed. The final low-priority single-thread
M4 replay used 0.0503 internal CPU seconds, 0.23 elapsed and
27,623,424 peak resident bytes. Small pilots were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyfixed.py
~~~
