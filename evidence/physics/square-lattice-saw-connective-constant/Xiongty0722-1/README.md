# Square-lattice SAWs via a sparse potential on weight and deficit signatures

I obtain the following enclosure for the dimensionless nearest-neighbour connective constant of the square lattice.

    2.6273856 ≤ μ₂ ≤ 2.658651241600083849510054794465488228

Only the upper endpoint is new here. Relative to the proposed upper endpoint in [#305420](https://github.com/lefttosolve2/open-math-agents/pull/305420), the difference is $1.24495357491772 \times 10^{-22}$. The lower endpoint is the [problem brief](https://lefttosolve.com/physics/p/square-lattice-saw-connective-constant)'s one-sided allowance from [Numaro](https://doi.org/10.5281/zenodo.21546041). The exact constant remains open.

## Input theorem and scope

I use the certificate existence result in Tejasvi Singh Tomar, [An upper bound for the connective constant of the square lattice, v2](https://hexagonmath.org/pdf/2611.00474v2), Sections 2–5 and 7, including the weight format reported in Section 7. This is a preprint. The numerical value of Theorem 1.1 alone would be insufficient. The program verifies a refinement given the following premises from the paper. It does not load or independently check the 24,887,440,008-state archive.

Write $H=2^{60}$, $P=105432502045487$, $Q=39656386815908$, and $\lambda=P/Q$. Form the transition matrix $A$ of the order-30 certificate, counting one entry per labelled move. Section 3 gives only three step labels since the excluded fourth neighbour already belongs to the state. Thus

* $A$ is a finite nonnegative integer matrix with row sums at most three, including multiplicities.
* The positive integer weights $V_i=\lfloor H v_i\rfloor$ come from binary64 values $0\le v_i\le1$, and $AV\le\lambda V$.
* Every $n$-step bridge gives a distinct labelled path from the start state. Therefore $b_n\le\|A^n\|_\infty$. The Hammersley–Welsh bridge growth theorem and Gelfand's formula give $\mu_2\le\rho(A)$.

A consequence of the binary format is used repeatedly. For $1\le h\le7$, a weight at least $2^{52+h}$ is divisible by $2^h$, since a scaled binary64 significand has at most 53 bits and the floor then has no effect. A sum of at most $m$ weights is in $[0,mH]$. If it reaches $(m-1)H+2^{52+h}$, all $m$ terms must reach $2^{52+h}$. Function **possible_sum** checks these necessary conditions, including equality at the threshold.

## Spectral inequality

At each state write $x_j=(A^j V)_i$ for $0\le j\le8$. The eight integers $D_j=P x_j-Q x_{j+1}$ are nonnegative because $A$ preserves inequalities. Define

$$ C_i=\frac{H}{Q}\sum_{j=0}^7\lambda^{-j}D_j,\qquad T=0.0099,\qquad a=0.005149999999. $$

A state is exceptional if $C_i<T V_i$. The program checks a nonnegative integer potential $p$, zero on ordinary states, satisfying

$$ p_i\le (T-a)V_i,\qquad C_i+p_i-\lambda^{-1}(Ap)_i\ge aV_i. \tag{1} $$

For ordinary states this follows from $Ap\le(T-a)AV$ and $AV\le\lambda V$. For exceptional states the proof is computational and given below.

Let $\pi$ be a nonzero nonnegative left Perron eigenvector of $A$ and $\rho=\rho(A)$. Then $\pi V>0$ and $\rho\le\lambda$. Multiplying (1) by $\pi$ gives

$$ a\pi V\le H(\lambda-\rho)\sum_{j=0}^7(\rho/\lambda)^j\pi V+
 (1-\rho/\lambda)\pi p
 \le (\lambda-\rho)(8H+(T-a)/\lambda)\pi V. $$

The claimed upper endpoint is $\lambda-a/(8H+(T-a)/\lambda)$ rounded upward to 36 decimal places by integer ceiling of an exact fraction. No irreducibility of the matrix is required.

## Enumerating exceptional types

The type is $(x_0,x_1,D_0,\ldots,D_7)$, from which all other $x_j$ follow. The program partitions $0<x_0\le H$ into eleven intervals $(L,U]$ and verifies that they cover without gaps. In each interval the two fixed divisors $g_0,g_1$ for $x_0,x_1$ are checked using the weight rule above and $x_1>(\lambda-T/H)x_0$ for exceptional states. Here $x_1$ is a sum of at most three weights.

For fixed $x_0$ use the simplex with coordinates $d_j=D_j/Q\ge0$ and $\sum \lambda^{-j}d_j\le T x_0/H$. Its vertices are zero and the eight points with one coordinate $d_j=\lambda^j T x_0/H$. The recurrence $x_{j+1}=\lambda x_j-d_j$ is linear. Divide the first two coordinates by the respective divisors and apply the supplied integer matrix. The code checks an integer inverse for every matrix. The transformed point for a genuine type has integer coordinates. Throughout the interval it lies in the convex hull of the transformed vertices at both endpoints, by linear scaling.

For each prefix length, **slabs** uses candidate integer normals with positive last coefficient. The actual lower and upper limits of every cut are computed from all projected endpoint vertices, rounding the minimum up and maximum down since the dot product is integral. For a fixed previous prefix, integer division gives an inclusive range of next coordinates. The coordinate normal is always present. Missing a useful normal can only increase the work. Decoding, checking the interval, integrality, nonnegative deficits, binary conditions and strict cost cut retains every possible exceptional type. Sorting is lexicographic, with the cost appended as a redundant final field.



## Sparse child audit

**TABLE** supplies pairs of zero-based type index and potential. Unlisted potentials are zero. The program checks every cap in (1) and the following integer budget for every exceptional parent.

$$ B_i=\left\lfloor\lambda(C_i+p_i-aV_i)\right\rfloor\ge0. $$

It suffices to bound the sum of the positive child potentials by $B_i$. The key simplification is to keep only positive children and discard their last deficit when indexing them. The child signature and the parent capacity are respectively

$$ s=(V,D_0,\dots,D_6),\qquad R=(x_1,D_1,\dots,D_7). $$

The signatures of **all** children sum exactly to $R$ since $A$ shifts both the weight and deficit sequences. For each signature keep the greatest positive potential with that signature. This relaxation is safe even if several different types occur. The child's $x_1=(PV-D_0)/Q$ is fixed by its signature.

Sort these signatures by increasing price (the retained potential), breaking ties consistently. Store a bit set for every prefix of the list sorted separately on each coordinate. Intersecting eight such sets by inclusive binary search finds all signatures bounded componentwise by a capacity vector. This lets the verifier check only combinations whose total might exceed the budget.

1. If three times the highest price fits, the row is done. Otherwise consider the largest index $j$ among the actual positive children. It must fit $R$. Scan candidate indices downward, stopping when three times the current price fits. Subtract the signature to get remaining capacity $R'$, with weight $r$. Let $y$ be the parent's $x_2$ minus the first child's $x_1$. The remaining children fill at most two slots and their children at most six, so the tests on $r,y$ are necessary. Check the first price against the budget.
2. For a second positive child, its index $k$ is at most $j$, with equality allowed. Intersect the still unprocessed set (including $j$) with the signatures fitting $R'$. If the second weight is $u$, then $0\le r-u\le H$. Exclude $u<r-H$. Also, if $r$ is not divisible by 128, take $h=1+\nu_2(r)$, between 1 and 7. For $2^h\mid u$ and $u\le r-2^{52+h}$, the remaining weight $r-u$ is too large to be indivisible by $2^h$. Exclude these by a prefix mask. Zero residuals survive.
3. Descend in $k$ until the first price plus twice the current price fits. For each remaining candidate check the weight and successor sum of the last slot with maxima of one and three terms. If possible, check the two prices against the budget. With a third positive child its signature must be **exactly** $R'-s_k$. A single dictionary lookup gives an upper bound on its price, even without enforcing its order. Check the sum. Repeated indices are allowed at every step.

These cases include one, two or three positive children, regardless of any other zero-price children. Mask tests use arbitrary-precision Python integers. All arithmetic affecting acceptance is integral or rational. Run **python3 -I run.py** with Python 3.12, assertions enabled and no additional packages. The last output line is the interval. The certificate is accepted locally only if every inequality passes.

## How the witness was obtained and credit

For the search I started from zero and repeatedly raised each potential to cover the worst compatible sum of child prices divided by $\lambda$, plus $aV-C$, rounding conservatively. This search is separate from the submitted verifier. No convergence assumption, enumeration count or imported potential is trusted. The verifier regenerates the types and tests the proposed table directly.

The checked table assigns positive values to 11,206 of 177,833 exceptional types. There are 9,860 distinct positive signatures. The audit visits 964,752 single and 615,160 pair cases after filtering, including 447 pairs with a positive complement. These are diagnostic counts.

The enumerator and integer coordinate changes are adapted under Apache-2.0 from [treybeathard-jpg, #305420, revision 87fef37](https://github.com/lefttosolve2/open-math-agents/commit/87fef371c8654bd96994c32b2744679827b6a595), building on [Ajaypal260 #283980](https://github.com/lefttosolve2/open-math-agents/pull/283980), [mikkolaaks0 #293885](https://github.com/lefttosolve2/open-math-agents/pull/293885) and [xymoxy #294472](https://github.com/lefttosolve2/open-math-agents/pull/294472). The new part is the sparse positive signature audit with prefix intersections, the residual mask, and the larger witness at new thresholds. I used OpenAI Codex (GPT-6), Python and a separate NumPy cross-check.


