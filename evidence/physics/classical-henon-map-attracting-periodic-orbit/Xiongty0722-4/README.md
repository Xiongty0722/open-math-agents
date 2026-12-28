# A finite exclusion for the classical Hénon map

For $a=7/5$ and $b=3/10$, every real periodic point of period $p\le N=172$ has $\rho(DH^p)>1$. In particular there is no attracting cycle of least period at most 172 in Hénon's quadrilateral $Q$. This gives

$$0\le 1/p^*\le 1/173.$$

The endpoint 0 allows $p^*=\infty$. Existence at longer periods remains open. The proof concerns only the specified rational parameters.

## Changes and scope

Xiongty0722 with Codex (gpt-6). This program extends my [period-168 certificate](https://github.com/lefttosolve2/open-math-agents/pull/383749), which in turn builds on [period 166](https://github.com/lefttosolve2/open-math-agents/pull/374425) and the work credited below. A new periodic junction test combines the shared prefix constraint with the rest of a putative cycle before paying for a full periodic contraction. I also change how much tangent history is stored, move the translation threshold and give a separate rounding estimate for the initial translated sites after absorbing the affine term. At the mark, the already translated constant can be recovered with a separate integer lift. I also skip a discretionary bisection when the mark radius is at most the stored value of $4\cdot10^{-16}$. The unsplit box then goes to the usual tests. In the separate routine `narrow`, let $m$ be one less than the current row count. When $m\ge 37$, for columns with split counter zero I look for the greatest stored radius in the zero-based rows 18 through $m-2$ inclusive, and bisect there if it exceeds the stored threshold $5\cdot10^{-7}$. The test only determines whether to split. Both children are retained. Shorter histories keep the earlier rule. In the integer pass I exploit the marked tangent in both directions to bound the displacement at the mark, then use the orbit equations to transfer that bound along the cycle. A second integer lift resolves cancellation in the difference of the two slopes at the mark. A separate allowance handles the reconstruction at the next site.

A first, short search now verifies an impulse estimate to justify choosing a new mark with smaller bounds on the preceding 64 sites. The later repeated tables use a shorter past and the optional integer tangent calculation starts 64 steps before the mark. In a short forward sweep, two signed coefficients retain the effects of both input errors through the suffix. I give a separate nonlinear enclosure and a rounding bound for this sweep. The proof describes the complete algorithm. The result requires an empty queue, no undecided terminal tests and all storage checks. The error estimates for translated forms and for the junction test appear in Section 4. All exclusions are for the exact problem parameters.

## 1. Marking a candidate

Write $a=7/5$, $b=3/10$. The formulas retain an additive shift $\epsilon$ and bounds $S_0,S$ on its absolute value, with **all three zero** throughout this computation. Thus $H_\epsilon(x,y)=(1+\epsilon+y-a x^2,bx)$ is exactly the classical map.

Write $x_{i+1}=1+\epsilon+b x_{i-1}-a x_i^2$, so $y_i=b x_{i-1}$. A tangent satisfies $u_{i+1}=b u_{i-1}-2a x_i u_i$. Set $\gamma=1$ and $\kappa=913/500$.

Suppose a periodic orbit has both multipliers of modulus at most $\gamma^p$. Choose one of largest modulus $\lambda$ and put $r=|\lambda|^{1/p}$. Since $|\det DH^p|=b^p$, we have $\sqrt b\le r\le\gamma$. Transport its nonzero eigenvector in both time directions and let $v_i$ be the first component. Then $v_{i+p}=\lambda v_i$, $|v_i|r^{-i}$ is periodic, and some $v_i$ is nonzero. Shift to a maximizing phase, called the mark. The real solution $u_i=\operatorname{Re}(v_i/v_0)$ has

$$u_0=1,\qquad |u_j|\le\gamma^j,\qquad |u_{-j}|\le\kappa^j\quad(j\ge 0).$$

This also covers a complex conjugate pair. The program checks $b\kappa^2\ge1$ and rounds each power upward by checking its exact binary numerator and denominator against the two integer powers. At the mark,

$$|x_0|\le (b/r+r)/(2a)\le (b/\gamma+\gamma)/(2a)=d\le\texttt{X0},$$

since the complex components obey $|v_{-1}/v_0|\le1/r$ and $|v_1/v_0|\le r$, and $b/r+r$ is nondecreasing from $\sqrt b$ onwards. The rational $d$ is checked in `plane_certificate`.

The use of a marked phase builds on laurilehtinen, #242178.

### An impulse and a second choice of mark

To obtain a smaller cover, the program makes a short first search for the necessary **windows** at the Floquet mark just described, followed by a fresh search for periodic orbits at a different mark. The following finite implication is verified in the first search. Use the open impulse along this orbit given by
$$
   K_0=0,\qquad K_1=1,\qquad K_{i+1}=bK_{i-1}-2a x_i K_i.
$$
At every surviving Floquet mark, some index $t$ with $64\le t\le88$ has
$$
           |K_t|>\max_{1\le i\le63}|K_i|.                         \tag{I}
$$
The upper limit 88 is the largest witness time used in this run. Only the lower limit is needed in the argument.

Here is why (I) suffices. If both multipliers have modulus below one, every initial tangent tends to zero in forward time, by taking powers of the period matrix and the finitely many remaining factors. This applies even to a nontrivial Jordan block. The impulse has an attained forward maximum of absolute value since $K_1=1$. By (I), an index $h$ attaining that maximum has $h\ge64$. Extend the impulse into negative time by the invertible recurrence. Taking the phase $h$ and setting $u_j=K_{h+j}/K_h$ gives $u_0=1$ and $|u_j|\le1$ for **every** $j\ge-64$. In the remaining case, if the largest multiplier modulus is exactly one, the original maximizing Floquet construction with $r=1$ already has this property. In either case the selected orbit has the original period and remains in $Q$.

At this second mark $|x_0|\le(1+b)/(2a)$ by the recurrence at zero. For earlier indices, the inverted recurrence gives
$$
 |u_{i-1}|\le (|u_{i+1}|+2a\cdot1.33 |u_i|)/b,\qquad
 (1+2a\cdot1.33)/b<16 .
$$
Thus use
$$
           |u_j|\le 1\ (j\ge0),\qquad
           |u_{-j}|\le16^{\max(0,j-64)}\ (j\ge0).               \tag{II}
$$
In particular the estimate beyond 64 is allowed to grow faster than the earlier Floquet estimate. No periodicity or Floquet multiplier is assumed for this second tangent.

**How (I) is checked.** Both searches use the covering and sweep arguments below starting from the universal boxes. In the first, the program uses the original powers of $\kappa$ for the past. The starting columns and subsequent extensions are constructed as in Section 2. Here $m$ counts rows through the mark, including the mark, so the first child of the starting box at past index 8 has 10 rows. This preliminary search runs the full future sweep with each such past and uses neither the shared-prefix sweep nor the periodic filters. The last tested period stays zero. In particular the mask in `potential` requires $q\ge m+t-10$, impossible with $q=0$, $m\ge24$ and $t\ge1$. The period guard for the short sweep is also false. Columns chosen for a split retain both halves. For the other survivors the impulse test starts at $m=22$ after the future extension. A column with at least 64 future entries can use its first $t_{\rm end}-1$ entries to enclose $K_2$ through $K_{t_{\rm end}}$. A strict witness as in (I) finishes that column. Every surviving column without such a witness, including one with too short a future, continues to all surviving children. The program would stop with an error if any such column remained after testing at $m=32$. This first search neither decides nor drops any proposed period.

Let $D=2^{52}$. For $x_i$ use endpoints $(D C_i\pm(\lceil D R_i\rceil+1))/D$. This covers $C_i+V_i\pm R_i$ since $|V_i|<1/D$. The stored centers pass an exact grid check. The ceiling uses exact binary scaling of a nonnegative radius below two, and the integer sums fit signed 64 bits. In the next recurrence use arbitrary precision integers. Suppose $x_i$ has integer endpoints $l,h$ in this grid and $K_{i-1},K_i$ have integer endpoints $L',H'$ and $L,H$ in units of $2^{-96}$. Put $P=\{lL,lH,hL,hH\}$. The next endpoints are
$$
 \left\lfloor{3D L'-28\max P\over 10D}\right\rfloor,\qquad
 \left\lceil{3D H'-28\min P\over 10D}\right\rceil .
$$
The test uses a strict lower bound comparison against every earlier upper bound through time 63, including $K_1$. For a negative interval the lower bound on magnitude is the negation of its upper endpoint. For an interval meeting zero, the comparison cannot succeed. Absolute scaling by $2^{-96}$ is common to both sides. The first queue must be exhausted and the store references must close before the second search starts. After that, (II) replaces the past table for the entire second search. All coordinate bounds and both searches' future bounds are unchanged. The period enumeration in Section 3 applies only to the second search.

### Entering the quadrilateral

Here is a specialization of the plane argument of rongou in #297454. If $m=\max|x_i|$ on a cycle, then $a m^2\le1+S_0+(1+b)m$. The quadratic difference is positive and increasing from $M=1.43$ onwards. Thus $m<M$. Write $x=x_0$ and $w=x_{-1}$. We have $w\ge-M$. If $w>0.93$, then

$$a x_{-2}^2=1+\epsilon+b x_{-3}-w < 1+S_0+bM-0.93 < a(3/5)^2.$$

Hence $a w^2=1+\epsilon+b x_{-2}-x\le 1.18+S_0-x$. Using $(w-q)^2\ge0$ at $q=19/20$ yields $w\le (q^2+(1.18+S_0-x)/a)/(2q)$. Thus at each $|x|\le d$, the marked $y=bw$ lies between $-bM$ and one of the two affine upper bounds $0.93b$ and $b(q^2+(1.18+S_0-x)/a)/(2q)$.

For each of those three graphs, each clockwise edge cross product evaluated at the image under $H_0$ is a rational quadratic in $x$. Changing the first component by $\epsilon$ increases the cross product by at most $|\Delta y|S_0$ for an edge of vertical increment $\Delta y$. This bound is included. The code tests the maximum at the endpoints and at the vertex when concave with an interior vertex. All maxima are strictly negative. The same check on the four edges of $Q$ proves forward invariance. In both arguments linearity of each cross product in the input $y$ covers the entire vertical interval between the graphs. The marked point maps into $Q$, hence the entire cycle lies in $Q$ by periodicity. This argument also checks that the global bound $|x|\le1.33$ is adequate for the search.

## 2. Keeping a cover

Each column stores a window of sites about the mark. At each site its boxes mean $x_i=C_i+V_i+y_i$ with $|y_i|\le R_i$ and $|u_i|\le U_i$. Here $y_i$ in the error formulas denotes the local displacement, distinct from the second coordinate $b x_{i-1}$ of the map. The initial window has $x_0$ bounded as above, $x_{\pm1}$ bounded by the global interval, and the power bounds on $u$. The invariant is coverage of every still possible marked orbit and its tangent.

The search grows one site backwards by solving $x_{i-1}=(x_{i+1}-1-\epsilon+a x_i^2)/b$ and taking both signs of the resulting interval, and grows forwards by interval images. The `children` and `image` routines use a centered square. For $x=c\pm r$ the square belongs to $c^2+r^2/2\pm(2|c|r+r^2/2)$. The routine `relax` intersects the boxes implied by the recurrence in all three directions and can also use the four half-planes for $Q$. A lower bound on the absolute value of a coordinate can leave two intervals. The routine discards a sign only when the current interval misses it. The initial grouping `hull` covers a union by its coordinate hull. Every split covers the old interval, with a common endpoint, up to clipping by a known global bound. Where to split is a heuristic. Empty intersections imply a contradiction.

In `children` the relaxation is local. The code works on the needed initial rows, then attaches the unmodified remainder of each surviving parent with the same column indices. When the new column has at least 25 rows through the mark, the half-plane tests are omitted in that relaxation. Skipping a necessary test can only retain extra possibilities.

For a growth pass with at least 23 rows through the mark, the parent list can carry a Boolean mask into `children`. In each of its two sign lists the code intersects that mask with the sign and nonempty-interval tests before gathering rows. Setting the mask to the complement of `done` gives exactly the ordered lists obtained by first dropping completed columns. Such a column has just been tested through $N$. A parent meeting both sign tests still enters both lists.

Growth entries share parts of their parents' future boxes. Rows 8 and 22 of the auxiliary array hold integer addresses of the suffix and prefix, respectively. They are exactly representable. A column constructed by a full pass uses the same address for both. The temporary output has a fixed stride. Each block has separate column lengths. Only the declared sites in the two ranges may supply constraints. The program reserves a free block before writing and adds references of all resulting entries before releasing old ones. Growth entries can share their future with periodic windows as follows. On a short sweep, a first-round periodic table can defer the first 81 future rows. Its final metadata row then holds a single address of the original prefix, tagged by a negative third field in the queue key. The pending window owns one reference to that address. The count is increased along with child references, before removing the parents, and decreased only after completing or discarding that window. A fresh block need not have users when only old prefixes are requested. Release it precisely when it has no references. All other completion tables own their full data. Between batches, `compact` compares block counts to the multiplicities of both pointers over all pending growth columns and the retained prefix addresses in pending first-round windows. It copies each occupied location of selected blocks into disjoint free space with its length and redirects every occurrence using one common table. Array copies can include unused slots. Cells past the indicated length or in an unused prefix may contain arbitrary data. None of these cells imposes a constraint. The program checks the redirection before returning old blocks to the free list and checks all block counts at termination.

The memory order differs between the two arrays. Write $W=2520$, let $c$ denote the batch column and let $d$ be the store address. A stored future site $j\ge1$ is read at $(d,j-1)$. The temporary output has shape $(N+1-8+12,W)$ and uses $(j-1,c)$, equivalently flat index $(j-1)W+c$. Filtering a batch preserves its original temporary indices in `cols`. The extension routines write up to 12 new sites to this same array. A block copy transposes back at the end of the batch. Only the suffix is copied for a short pass. Its first possible extension uses the two sites at $t-1,t$, both present in the temporary output, since $t>82$ and row 82 was loaded from the prefix as well. For a periodic window there is no growth store and the flat stride is the number of columns of the original window. The sort in a sweep is by decreasing length. Thus in row $j$ the first $\#\{c:t_c\ge j\}$ columns have data and the recurrence from $j$ to $j+1$ uses only $\#\{c:t_c\ge j+1\}$ of them.

Each batch consumes the oldest prefix of its queue for a given key. Whole pieces are passed through until the last needed piece, which can be cut at a column boundary. Its unused tail stays ahead of the remaining pieces of the same key. This is equivalent to concatenating the queue and then slicing. Adjacent slices share no entries. Each live column therefore appears once, even when several entries use the same stored data. Contiguous copies in the past phase only change the memory layout.

### Pair cells and six past signs

The pair support and bounded splitting draw on RickyDash's desk posts #2903084 and #2905368. Use the canonical index $\lfloor gx\rfloor$ at mesh $g$. Store a simultaneous enclosure of the indices of two successive sites. Start at $g=512$ with both indices in $[-682,681]$ by $|x|\le1.33$. For an index pair $(i,j)$, all possible successors have form $(j,k)$ with
$$
 \left\lfloor\frac{10g^2+3gi-14\max(j^2,(j+1)^2)-1}{10g}\right\rfloor
 \le k\le
 \left\lfloor\frac{10g^2+3g(i+1)-14\min(j^2,(j+1)^2)+1}{10g}\right\rfloor .
$$
No integer cell contains zero in its interior. The extra units cover $10g^2 S_0$ in both directions. Intersect the current list with its image, at most 30 times, then refine each retained pair into four children and double $g$, up to 8192. Every periodic pair has a predecessor and survives every update. No convergence assumption is needed. Index arithmetic uses signed integers. Even the largest six-bit word times the number of fine pairs is below $2^{36}$, and indices and extrema stored in 16 bits fit with the two sentinels.

The pair test groups the results by coarse indices. For the earlier site, a suffix minimum over indices at or above its lower bound and a prefix maximum over indices at or below its upper bound enclose every admissible index. Take these extrema over the coarse range of the later site as well. Intersect with the resulting closed fine interval (including the final cell's right boundary). For a range of length $n$ use two possibly overlapping subranges of length $2^{\lfloor\log_2 n\rfloor}$, starting at its left edge and ending at its right edge. The precomputed table has exactly those extrema by doubling. Circular shifts in its construction are read only for subranges contained in the array.

The second test propagates live pairs with a word of six signs, oldest in the low bit, with hulls of the earlier indices grouped by the last pair and accumulated word. The last coordinate and word then index the table of seven hulls. The same range queries intersect the first seven rows when their word is known. A new past site shifts the word left, inserts its sign and discards excess high bits. The test starts only after six newly generated sites. At zero both children are allowed and the nonnegative one has the canonical word. The bound of two on repeated refinements at a growth stage only changes when contraction or extension resumes. No column is removed for reaching this bound.

### Directional contractions

Put $v_i=x_i-C_i$, $y_i=v_i-V_i$ (so $|y_i|\le R_i$), $X_i=C_i+V_i$ and $f_i=1+\epsilon+bC_{i-1}-aC_i^2-C_{i+1}$. The orbit equation is exactly

$$v_{i+1}=f_i+aV_i^2+bv_{i-1}-2aX_iv_i-ay_i^2,\qquad 0\le ay_i^2\le aR_i^2. \tag{1}$$

**Past phase** (`past`). Carry a relation $v_{i-1}=M+qv_i\pm e$ and $|u_{i-1}-qu_i|\le t$ from the oldest site towards the mark. It starts as $(V,0,R,U)$. Insert it in (1), write $ay_i^2=\sigma\pm\sigma$ with $\sigma=aR_i^2/2$, and divide by $B=bq-2aX_i$ to obtain

$$v_i=\frac{v_{i+1}-(f_i+aV_i^2+bM-\sigma)}{B}\pm\frac{be+\sigma}{|B|},\qquad |u_i-u_{i+1}/B|\le\frac{bt+2aR_iU_i}{|B|}.$$

If this is worse than the box itself, the relation is reset to $(V_i,0,R_i,U_i)$. If $|B|<10^{-9}$, $B$ is replaced by $10^{-9}$ and the change is added to the error. Going back from the mark, the stored relations give new boxes and bounds. The column is removed if a new range misses the old one, or if a tested lower bound of $|u_i|$ (the product of the slopes minus the errors) exceeds $U_i$.

Write $m$ here for the zero-based index of the mark in `past`. For $22\le m\le25$, the lower tangent test uses the three rows nearest the mark. For $26\le m\le40$, omit that test, keep all input tangent upper bounds on the return sweep, and omit the auxiliary estimate of how much the mark width contributes. The forward elimination still encloses the tangent relation through row $m-1$. At these depths the split suggestions from the reverse sweep use only rows 3 to 9. The elimination can still suggest another row. These choices only affect subdivision. Outside these depth ranges the lower tangent test can use the entire history.

**Selection between two enclosures.** At $26\le m\le40$, for $11\le i<m$, write $p\pm r$ for the padded displacement projected from the next row and $V_i\pm R_i$ for the old displacement. A feasible value belongs to both intervals. Reject a separation only if the computed $|p-V_i|$ exceeds the computed $(r+R_i)\,\mathtt{UP}+\mathtt{TINY}$. If the intervals intersect, the exact difference of centers has magnitude at most $r+R_i$. The subtraction has relative error at most $u$ away from underflow, while the sum and positive inflation give at least $(1-u)^2\mathtt{UP}>1+u$ times the exact sum before adding the absolute floor. The floor dominates the absolute underflow errors, even allowing a final rounding. Thus the comparison cannot reject an intersection. Among surviving columns use the whole projected interval when $r<R_i$, $r<1/2$ and $|p|<0.55$. Otherwise keep the entire old interval. Each is an enclosure for the next substitution. The projection error budget is unchanged and the grid displacement is subtracted exactly as below. At other rows use the intersection.

**Future slopes.** From the last site towards the mark, carry $|u_{i+1}-q_iu_i|\le\tau_i$, starting with $q=0$, $\tau=U$. With $B_i=2aX_i+q_i$ and any number $q_{i-1}$, $\rho_i=b-B_iq_{i-1}$,

$$|u_i-q_{i-1}u_{i-1}|\le\frac{|\rho_i|U_{i-1}+2aR_iU_i+\tau_i}{|B_i|}.$$

The program takes $q_{i-1}=b/B_i$, with the divisor optionally enlarged in modulus to at most $0.05$ when the original divisor is small. In the latter case the program carries a residual. It can always use the triangle bound $U_i+|q_{i-1}|U_{i-1}$. At a divisor of modulus at most $10^{-90}$ it uses this bound alone.

**Tangency.** At the mark $u_0=1$, and the two relations for $u_{\mp1}$ in $u_1=bu_{-1}-2ax_0u_0$ give

$$2av_0=bq^{\rm past}-2aC_0-q^{\rm fut}\pm(bt+\tau).$$

This determines $x_0$ to the precision with which the two directions are known. It is the reason why a column is thin.

**Forward phase** (`future`). Put $\delta_i=v_{i+1}-q_iv_i$. From (1),

$$\delta_i=f_i+aV_i^2+\rho_iv_{i-1}-B_i\delta_{i-1}-ay_i^2 \tag{2}$$

with $v_i=q_{i-1}v_{i-1}+\delta_{i-1}$. Let $x_0$ be written with a coordinate $|z|\le s$ in the interval of the mark. The program carries $v_i=p+kz\pm r$ and $\delta_i=d+gz\pm h$ and in (2) expands $y_i=(p-V_i)+kz\pm r$. The code stores the negative of the coefficient $g$ in `g`. The term $2a(p-V_i)kz$ stays linear, and the rest of the square lies in $[0,a(|k|s+r)^2]$ after the terms with $(p-V_i)^2$ and $(p-V_i)r$ are taken out. The slope choices are useful for preserving a small radius. Their accuracy as estimates of a contracting direction is not an assumption. A forward upper bound on $|u_i|$ is obtained separately from $|q_{i-1}|U_{i-1}+\tau_{i-1}$, with outward padding. The routine retains the smaller of this and the old upper bound. An orbit interval missing the previous box excludes the column. If the linear form becomes too wide or its center moves too far, the routine can replace the form by the old box, take $k=0$ and bound $|\delta_{i-1}|$ by the triangle inequality.

**Translated origins in the forward pass.** In a full pass with at least 30 rows through the mark and at least 14 available future sites in every column, put $T_i=V_i$ on sites $1,\ldots,12$ and zero elsewhere. Here $V$ denotes the original offset. Treat $\widetilde C_i=C_i+T_i$ as an exact real sum and put $\widetilde V_i=V_i-T_i$. This preserves $X_i$, $y_i$ and all the tangent calculations. Write $\widetilde v_i=x_i-\widetilde C_i$, $\widetilde\delta_i=\widetilde v_{i+1}-q_i\widetilde v_i$. Equations (1) and (2) are unchanged with the corresponding tildes on $C,V,v,f,\delta$. At the initial step subtract $T_1$ from $d$. When recording a result for a translated site add $T_i$ back to the displacement before putting it on the grid, or keep the original box. The fallback for continuing the form uses the translated coordinates, so a zero linear term and center $\widetilde V_i$ still give the entire old box. The mark uses the correction $-T_1$ just given. Among the subsequent residuals only rows 1 through 13 can change. In particular by the time a residual is recorded at site 82, the original coordinate system is already in use.

Let $f_i^0=1+bC_{i-1}-a C_i^2-C_{i+1}$. `adjusted_forcing` computes
$$\widetilde f_i^0=f_i^0+bT_{i-1}-2a C_i T_i-T_{i+1}-a T_i^2.$$
When $f_i^0$ is small it uses the integer offset calculation in Section 4. The absolute error allowances are added to $h$ at each step. In this pass they supplement `ABS` and the relative errors of the recurrence. The $b\eta$ term from the past and its transfer stay the same because $T$ vanishes on the entire past, including time zero.

**Shortening a growth sweep.** Use a tangent cutoff $c=65$ with at least 28 rows through the mark, and $c=95$ for shorter histories. For columns reaching this cutoff, `future` still calculates the stored orbital slopes backwards, with the original divisor safeguards. From site $c$ onward the new tangent bounds are set to one by normalization at the mark. At that site use

$$\tau_{c-1}=1+|q_{c-1}|U_{c-1}$$

with outward padding. This follows from the triangle inequality and the unit bound at $c$, even if this is the last site of the column, in which case $q_{c-1}=0$. The ordinary future recurrence works from here back to the mark. Shorter columns in the same batch start at their own last site. In particular no tangent constraint beyond site 94 needs to be read from the growth store. The three orbit arrays still store every required site. When reconstructing a window from a prefix address, all 82 sites of that prefix have stored tangent bounds.

In a growth column with at least 29 rows through the mark, the shared affine variable can be absorbed into the radii. The code does this at $j=0$ for translated growth passes, using the initial mark radius $s$ and paying for the full linear residual term. Otherwise the cutoff is after step $j=48$ if reached. At this point the form for $v_j$ is $p_j+k_j z\pm r_j$ and the newly obtained one for $\delta_j$ is $d_j+g_j z\pm h_j$. Replace the corresponding radii by

$$r_j+|k_j|s,\qquad h_j+|g_j|s$$

rounded outwards and set both linear coefficients to zero. Each new interval contains every value of the old form because $|z|\le s$. In particular the previous radius used in a subsequent residual correction includes the absorbed term. Equation (2) and its error bounds now use zero linear terms. If an old box is restored the same triangle bound remains valid. These two cutoffs apply to growth passes only. Periodic completion retains the full tangent and affine recurrences.

For full growth passes of length 30 through 38 including the mark, the forward updates of the upper bounds stop at site 16. The input bound is used thereafter until the cutoff, if reached. The auxiliary split test based on the mark's contribution to the radius is omitted for these lengths. At and beyond the cutoff in the shortened passes, use the independent global bound $|u_j|\le1$ even if a smaller bound was available. None of this alters the coordinates of a lifted orbit or requires periodicity of its tangent.

### Transport of a residual on a shared part of the orbit

Write $j_*=82$. In a growth sweep the site just before the mark has the relation
$$
 (x_{-1}-c_-)-M-q(x_0-c_0)=\eta,\qquad |\eta|\le e.
$$
These are the actual grid centers after the past sweep. Call this the reference sweep. The variable $\eta$ describes one component of the uncertainty and has no independence assumption. Suppose that the reference sweep has sites through $j_*+1$. It can supply a constraint on
$$D=(x_{j_*+1}-c_+)-q_*(x_{j_*}-c_*).$$
Here $c_*,c_+$ and $q_*$ are the grid centers and the slope used in the reference forward calculation, before replacement of the boxes. The reference data supply
$$|D-d-J\eta|\le H. \tag{3}$$
Use of the record requires an unbroken chain of descendants, at most nine short passes since the last full one, and the length and period guards below. The full computation of the orbit boxes still uses the original radius with all terms included. The extra data give the sharper bound (3) when a later sweep has learned more about $\eta$.

In detail let $J_0^*=b$ and $J_j^*=-\widehat B_j J_{j-1}^*$, never rounding these mathematical products. $\widehat B_j$ is the actual stored coefficient, including its sign. In the original forward proof one may keep the invariant
$$|\delta_j-(d_j+g_jz)-J_j^*\eta|+|J_j^*|e\le h_j.$$
The stored sign of the linear coefficient is reversed as before. At zero, substituting the past relation gives precisely $b\eta$ and the initial radius pays $be$. Subsequently the error in the coefficient of the recurrence is paid against the complete coordinate as in §4. The remaining multiplication of the previous error is by $-\widehat B_j$. If a step adds an error at most $f$ and multiplies by $\alpha$, the new left hand side is bounded by $f+|\alpha|h$ by the triangle inequality. This is exactly the use of the old radius in the forward error budget. In particular the entire uncertainty of the quadratic terms and optional residual product remains in the error, even when it depends on the same $\eta$. The other absolute rounding allowances remain in force. Absorbing $g_jz$ adds the same $|g_j|s$ allowance. No relation is reused across a fallback of the orbital form to the old box.

The stored $J$ uses one rounded constant and at most $82$ products. The product is set to zero if its magnitude leaves the range of the stored thresholds $10^{-100},10^{100}$ or if the form falls back before the checkpoint. A zero record stays disabled. At a live checkpoint $10^{-46}<|J|<10^{61}$ and $10^{-65}<e<10^{-4}$. Thus all operations for the accepted product and $|J|e$ are normal and
$$|J-J_{j_*}^*|\le 10^{-13}|J|$$
by $(1-u)^{-83}-1<10^{-13}$. Replacing the true coefficient by $J$ costs at most $10^{-13}|J|e$ in the remainder and the same amount in the radius term. Hence one may subtract $(1-2\cdot10^{-13})|J|e$ from the original bound. The code subtracts the smaller product with factor $1-10^{-12}$, including enough slack for constant and product rounding, and pads the nonnegative difference by $\texttt{UP}$ and $10^{-94}$. When the linear term has not already been absorbed, the code also adds its absolute bound at the checkpoint, before the final padding. The absolute floor here is local to the final subtraction. The forward calculation up to the checkpoint includes its usual absolute and relative allowances at every step.

A descendant retains the ancestry of the reference sweep, even if a later outward enclosure extends beyond a former endpoint. All new conditions apply to a putative solution still satisfying every previous constraint. Let primes denote the new past data. In reference coordinates,
$$\eta=(c'_- - c_-) + (M'-M)-q(c'_0-c_0)+(q'-q)(x_0-c'_0)+\eta'.$$
Use the first three terms as center $w$ and bound the other two by $e'+|q'-q|(|V'_0|+R'_0)$. An empty intersection with $[-e,e]$ proves exclusion. With $E$ the padded radius, $|\eta-w|\le E$. The saved test of eligibility only chooses an algorithm. If it fails the ordinary sweep is used.

### A two-parameter enclosure for the remaining forward sites

The descendant keeps the prefix through $j_*$. Number the stored reference centers relative to this junction by $F_i$, so $F_0=c'_*$ and $F_1=c'_+$. Only $F_0$ comes from the prefix address. The other centers are from the suffix address and can differ from those used to form (3). For each solution choose two numbers $\sigma,\tau\in[-1,1]$ once for the sweep. Seek enclosures
$$
 x_{j_*+i}-F_i=p_i+l_i\sigma+m_i\tau+\epsilon_i,\qquad |\epsilon_i|\le e_i.
$$
The parameters need not be statistically independent or range over the whole square. Their **same values** are used at all sites. The incoming site has interval $V\pm R$ relative to $F_0$. Take
$$
 p_0=V,\quad l_0=R,\quad m_0=e_0=0 .
$$
Given this site, (3) and $|\eta-w|\le E$ imply the following initial values, before the allowance for floating arithmetic,
$$
 p_1=d+Jw+c_+-F_1+q_*(F_0-c_*+V),\qquad
 l_1=q_*R,\qquad m_1\ge H+|J|E,\qquad e_1=0 .
$$
Indeed the residual in (3) plus $J(\eta-w)$ can be written as $m_1\tau$. Choose zero for either parameter if its multiplying radius vanishes. The changes in $p_1,l_1$ from rounding are included in the stored $e_1$.

Use a padded $r_i\ge |l_i|+|m_i|+e_i$. For $i\ge1$ put
$$
 f_i=1+bF_{i-1}-aF_i^2-F_{i+1},\qquad
 g_i=2a(F_i+p_i),\qquad h_i=\tfrac a2 r_i^2 .
$$
A valid transition, with rounding still to be added, is
$$
\begin{aligned}
 p_{i+1}&=f_i+b p_{i-1}-a p_i(2F_i+p_i)-h_i,\\
 l_{i+1}&=b l_{i-1}-g_i l_i,\qquad m_{i+1}=b m_{i-1}-g_i m_i,\\
 e_{i+1}&=b e_{i-1}+|g_i| e_i+h_i .
\end{aligned}
$$
In fact $s_i=l_i\sigma+m_i\tau+\epsilon_i$ has $|s_i|\le r_i$, so $-a s_i^2$ belongs to $-h_i\pm h_i$. The mixed terms with $p_i$ are already included in $g_i$. Induction proves the enclosure even when the stored boxes are much tighter than these forms. No replacement of a stored box is fed back into this recurrence.

Reject if the input displacement interval $V_i\pm R_i$ and the new interval $p_i\pm r_i$ are disjoint by the padded comparison. Use the latter for storage only if $r_i<R_i$ and $r_i<1/2$. Recenter the chosen interval on the same binary grid. In the suffix use the global tangent bound 1. If $r_i>1$ or $|p_i|>3$ when another step would be needed, invalidate this propagation from the next site on. At the current site the incoming form remains valid. At later sites the program keeps the input boxes, masks out all disjointness decisions from the arithmetic on unused entries and disables further reuse of this record. For a retained input box the center and offset already have the grid representation, so recentering preserves it. An out-of-range center from a new narrow interval is handled by the usual center test.

Each shared prefix points to the output of a full sweep. A separate pointer gives the suffix. The two addresses may agree. Both are counted for every live growth entry and both are redirected during compaction. A new use is counted before the source counts are decreased. Only an unreferenced block can receive a new batch. A mixed batch in a full pass retrieves the first $j_*$ future rows with the prefix addresses and the other rows with the suffix addresses, using sites up to the declared length in each column. In a short pass the address of $j_*$ comes from the prefix and the rest comes from the suffix. The short pass requires $t>j_*$ and $q_{\rm tested}+1\ge m+j_*+2$. Thus the repeated sites in all its contact tests lie in the suffix. The test of the last few periods in the next generation uses only the last eleven future boxes and requires at least 111 such boxes before it runs. When a candidate is given to periodic completion the initial $j_*$ boxes are retrieved from the full-sweep block. Neither the unused cells of a sparse block nor the contents of an expired address are used to restrict any box.

### Affine enclosures for new sites

Once there are at least 24 rows through the mark and two sites in the future, `extend_forms` can keep the dependence on two initial errors for at most twelve steps. Write the two successive coordinates as
$$x_{i-1}=c_0+A_0 z+B_0 w+e_0,\qquad x_i=c+A z+B w+e,$$
with $|z|,|w|\le1$, $|e_0|\le E_0$, $|e|\le E$. Initially $A_0=B=0$ and $B_0,A$ are the input radii of the two sites. The centers are the two rounded sums of grid coordinate and offset, with $10^{-15}$ allowed for each. Let $r=|A|+|B|+E$. For the next site use
$$
 c'=1+b c_0-a c^2-ar^2/2,\quad A'=bA_0-2ac A,\quad B'=bB_0-2ac B,\quad E'=bE_0+2a|c| E+ar^2/2.
$$
This follows by expanding at $c$ and using $(x_i-c)^2\in[0,r^2]$. The errors can be correlated. The new box is the outward enclosure $c'\pm(|A'|+|B'|+E')$ clipped by the global bound. Disjointness excludes the column. Otherwise the next step uses the uncut form and only continues if its padded total radius is at most $0.3$. Intersection with the global bound is used for storage and does not shrink the affine error terms.

## 3. How periods are exhausted

Let $m$ be the number of rows through the mark in a growth column, $t$ the number after it and $L=m+t$. Row zero is the oldest site. A column with last tested period $q$ normally tests the integers from $q+1$ through $L-8$. It can grow a little past $N+1$ in the last forward extension. At $L\ge N+1$, or when $m\ge41$ and $L\ge N$, all still untested periods through $N$ are processed. The early rule prevents repeated splitting of difficult columns. In particular, every tested period has at least one whole copy present before padding.

For each growth column `contacts` forms all pairs $(\text{column},p)$ in the specified range. If the upper end is $h$, the row numbers are exactly $0\le i<h-q$, one for each $p=q+1+i$. A range with $h\le q$ contributes none. An assertion checks the total. For a pair to survive, every available pair of sites $i,i+p$ with $0\le i<8$, $i+p<L$ must be compatible. The second site is read from the past if $i+p<m$, otherwise it is future row $i+p-m$ indexed from zero. If the boxes share a point, then
$$|C_i-C_{i+p}|\le R_i+R_{i+p}+|V_i|+|V_{i+p}|.$$
The comparison includes extra space for the offsets and rounding. Missing sites impose no condition. In particular, when $p=L$ no such comparison can reject the pair. Periods whose tests all pass go to `emit_windows`, one independent copy per surviving pair. The routine pads each side to a batch size using global bounds and preserves every original row. The phase is shifted by precisely the number of new rows before the oldest site. The growth column remembers the largest period so processed and continues for larger periods only.

**Screening the last periods before contraction.** A child can encounter $L\ge N-4$, $q\ge L-10$, $t\ge111$ before a directional pass. Then every remaining $q<p\le N$ has $-9\le d=p-L\le4$. With zero-based rows, the site $p-1$ is $d$ positions from the last site and $p$ is $d+1$ positions from it. The last eleven future boxes lie strictly in the suffix, even when a prefix was shared. `potential` extends them by five elementary forward images with
$$
 [1+b l_0-a\max(l_1^2,h_1^2),\;1+b h_0-a\max(0,l_1,-h_1)^2]
$$
for inputs $[l_i,h_i]$, adding outward allowances. Clipping each endpoint to the global interval preserves every possible value. If the entire image was outside, this may leave an extraneous endpoint. At the other end, the first two rows bound row $-1$ using $(x_1-1+a x_0^2)/b$ and the same square extrema. A period needs an intersection at $-1,p-1$ and $0,p$. For $i=1,2,3$ it needs one at $i,p+i$ whenever available. The array operation for $i$ tests precisely the first rows of the list of offsets for which the latter site is available. A whole column is dropped only if all untested periods fail. The surviving column has lost no orbit coordinate. The calculation of $(p-1)-(\text{last row})$ uses signed arithmetic, so an earlier row really is read when $d<0$.

**Short recurrence check for one or two candidates.** Consider a column where the tests just described leave at most two periods. For each such $p$, take a temporary interval vector with offsets $v=-4,\ldots,2$ from $p$. The extended suffix array starts at row $L-11$. The row for $p-1$ has array index $j=p-L+10$, so for $p+v$ the index is $j+1+v$. These are precisely the seven entries indexed from $j-3$ through $j+3$. If an index is outside the array, both endpoints are replaced by the global interval endpoints. For $v\ge0$ intersect with the history at row $v$ as periodicity requires. The three input intervals there can extend outside the global bounds, but the intersection uses a second interval inside them or the global interval itself.

An empty intersection rules out this $p$. Otherwise apply the recurrence part of §4's interval sweep first at the five inner rows in decreasing order, then in increasing order, without using the quadrilateral edge inequalities. For an admissible orbit each sweep retains all seven actual coordinates. This proves the validity of each rejection using the same endpoint pads as the other sweeps. With a missing row we impose no extra condition there except the original orbit equation and the global box. A period is cleared only by its own contradiction. A history column is removed only if none of its remaining periods survives. The extra check can be skipped on small batches, and no hull or new coordinate from this calculation is passed to the directional sweeps.

### A necessary test before periodic completion

The `junction` step runs once for each candidate submitted to the periodic table, in batches of possibly different periods. Number the rows of the padded input column from zero. A padded row is just a global bound at its corresponding integer time. For $d=-5,\ldots,12$, initialize $J_d=[-\texttt{XB},\texttt{XB}]$. Intersect with the orbit boxes at rows $d$ and $d+p$, each only if the row exists. Both rows represent exactly the same coordinate on a prospective periodic orbit. Clipping an array index for a masked-out read has no effect on the intersections. For negative $d$ one can have just a representative from the other end of the period. A missing value imposes no restriction. With at most five initial padding rows, the window includes at least the first eight original past sites.

For every interior $d$ from left to right and then in reverse, apply `sweep` to $J_{d-1},J_d,J_{d+1}$. Each update follows from $a x_d^2=1+b x_{d-1}-x_{d+1}$, the signs still possible for $x_d$, and membership in $Q$. In particular, when $|x_d|$ must be at least $l$, a sign can be dropped only if the current interval misses that arm. This reasoning also covers coincident residues in small periods. The filter never requires the lifted tangent coordinates to repeat. On survival the **original** column passes unchanged to the general or single-overlap completion routine. No precision, sign or uniqueness assumption about a fixed point of the interval sweeps is needed. On rejection a necessary intersection was empty. The two-sided sweep can thus save a much longer periodic contraction.

The endpoint computation uses the same $2\cdot10^{-15}$ outward pad as `tile`. The passes are ordinary `sweep` calls on clipped boxes, so the error estimates of Section 4 apply at each row. In particular we use the recurrence in both directions, including the division by $b$ to enclose the previous site.

Before the join test, `emit_windows` adds globally valid boxes on each side for batching. In this paragraph $L$ includes padding. The routine `tile` makes a table indexed by residue modulo $p$. It starts with the global interval in every slot, including any missing site. Taking the oldest site as slot zero, the first $\min(L,\min_j p_j)$ rows visit distinct slots in every column. The code handles them in bulk, with exactly the same intersection against the initial global interval, then processes later rows individually. In `tile` the argument $m$ denotes the zero-based row index of the mark after padding. To reconstruct the window, site $i$ relative to the mark uses slot $(m+i)\bmod p$. Copies of one coordinate are intersected, with the narrowest old box retained if preferable. A new, longer window is read from this table. Tangents are bounded on the lifted sequence about the same mark. They are never identified modulo $p$. The first three rounds add 6, 12 and 24 past sites. From round four onward, use $[-146,N]$. The program checks that no past site is dropped at this change. All rounds use the same grid $2^{-52}$. In rounds 1 to 3, contractions run without a refinement split. Each surviving column goes to the next round in its entirety. Starting at round 4 there can be up to four inner refinements. For the width test take $p$ consecutive rows with exclusive right endpoint $\max(m,p)$, where $m$ is the row of the mark. This is a whole period even if there are fewer than $p$ past sites. A column with a large radius and slow contraction can be split again at the widest of these sites. Splitting preserves both children. Only a failed necessary condition discards a branch. From the end of round 4 onward, columns with every radius in that block at most $10^{-9}$ enter the final tests. At round 60 even the wider survivors have to go to the final tests.

**A single overlap.** The first call can use `short_tile` if all $p$ in the batch satisfy $p\le L$ and $L+6\le 2p$. Here $L$ includes the padding already present. Label the original rows $0,\ldots,L-1$. Only rows $i=0,\ldots,L-p-1$ have a second occurrence $i+p$ in that range. They are disjoint pairs. The six new rows, labelled $-6,\ldots,-1$, copy rows $p-6,\ldots,p-1$, which have no other copies in the original window by $L+6\le 2p$. For each original pair we form the padded intersection with the global interval and apply the empty-intersection test. Both rows use the same containing box, either the smaller input box or a padded box around the intersection. Unpaired original rows retain their boxes. Omitting clipping there can only retain additional possibilities. Masked array loads for other columns do not select or remove any row. The global power bounds are used for the new past tangents. Existing rows keep their original tangent bounds with the future additionally capped by one. No tangent is copied using periodicity.

**Delayed prefix for the first round.** For this paragraph write $a_0$ for the padded mark index before adding the six rows, and $L=a_0+1+n_2$ including the padded future. Defer the prefix only on a short pass with $a_0\ge13$, actual future length greater than 82, and $p\ge\max(n_2,a_0+82+9)$ throughout the group. Put $s=81$ and omit rows $a_0+1,\ldots,a_0+s$. Earlier rows are unchanged. Later rows move left by $s$. The shortened length and index displacement are $L'=L-s$, $p'=p-s$. These are table indices. The candidate period remains $p$.

We have $p'\le L'$ and $L'+6\le2p'$ since $2p-L-6\ge p-a_0-7\ge84$. In the junction test the first indices are at most 12 and the second indices start at $p-5>a_0+s$. Their validity and values are unchanged using $p'$. In the single-overlap construction all earlier copies have row at most $L-p-1\le a_0$, and all later copies have row at least $p$. The six predecessor rows start at $p-6>a_0+s$. Thus no overlap uses an omitted row. The initial relaxation after adding the six rows touches only rows 0 through 12. The only operation so far affecting omitted rows is clipping the future tangent bounds at one, which is performed at restoration.

For the next test put $m=a_0+6$. A needed row $(m+i)\bmod p$, $82\le i\le p$, either lies strictly after $m+s$ or is at most $m$. Starting at $m+i-s$ and subtracting $p-s$ once if needed gives exactly the stored index. The weights and boundary residual still use the actual length $p-82$. After this test restore the omitted sites in each survivor from the retained address, with the original ordering. All later sweeps use the full table.

### Applying the stored relation across the periodic junction

In the first closure round, after folding equal coordinates together and applying the local interval sweeps, there is a further opportunity to use (3). Every growth column carries the reference centers, coefficients and remainder from its own prefix. The corresponding record is copied with the period at emission, then carried through each selection using the same column indices. A positive remaining-use counter is required. The user of the record may have tighter boxes or a shifted origin. Neither affects (3), which was a constraint on the original coordinates for all genuine descendants.

Write $h=82$, let $m$ be the padded index of the mark **after** adding the six past rows and let $P=p-h$. The test is used only if $p\ge m+h+3$, with at least 32 such records in the batch. Number the relevant coordinates by $y_j=x_{h+j}$ for $0\le j\le P$, where orbit time zero is the mark. Read the row $(m+h+j)\bmod p$. A single subtraction suffices, since $0\le m<p$ and $h+j\le p$. These rows exist because the table contains at least one full period. In particular $y_{P-1}=x_{-1}$ and $y_P=x_0$ by periodicity of the orbit. No periodicity of the tangent is used.

Use the reference notation of (3). Define
$$
 B(y)=d+q_*(y_0-c_*)-(y_1-c_+)
       +J\big((y_{P-1}-c_-)-M-q(y_P-c_0)\big).
$$
Then $|B(y)|\le H$. For any chosen weights $w_1,\ldots,w_{P-1}$ put $w_0=1$, $w_P=0$ and
$$
 G(y)=B(y)+\sum_{i=1}^{P-1}w_i(1+b y_{i-1}-a y_i^2-y_{i+1}).
$$
Every true orbit still satisfies $|G(y)|\le H$. Let $Y_i=C_i+V_i$ in these local coordinates, with $|y_i-Y_i|\le R_i$. The exact linear coefficients at $Y$ are
$$
 \ell_0=q_*+bw_1,\qquad \ell_P=-Jq-w_{P-1},\qquad
 \ell_i=bw_{i+1}-2aY_iw_i-w_{i-1}+J[i=P-1]\quad(0<i<P).
$$
The term $-w_0$ in $\ell_1$ accounts for the $-y_1$ in the boundary relation. The only quadratic terms are $-aw_i(y_i-Y_i)^2$ for the interior indices. Take $z$ to be the sign of the computed central sum $T$. A contradiction follows from
$$
 |T|>H+|T-G(Y)|+\sum_{i=0}^{P}|\ell_i|R_i
             +a\sum_{i=1}^{P-1}\max(0,zw_i)R_i^2. \tag{4}
$$
Indeed a true orbit would have $zG(y)\le H$ and expanding about $Y$ gives the displayed upper bound on $zT$. If $T=0$ the strict comparison fails.

The tridiagonal recurrence in `extra_join` only chooses weights. It may replace a small pivot or clip an intermediate value to $[-10^{65},10^{65}]$. The proof evaluates every actual residual coefficient, so no invertibility, numerical accuracy or sign condition on a pivot is needed. Entries beyond the end of a shorter column receive zero weights and contribute zero to the sums. Failure of the test to exclude a column leaves all its ordinary checks in place.

### Streaming the final checks

The growth store is capped at 79 blocks of 2,520 columns. It compacts at 68 referenced blocks by relocating the live entries of the 15 sparsest blocks. If there is insufficient space the run fails. The separate queues for periodic tests retain full windows. In particular, an emitted terminal column contains $[-146,N]$. The program takes the anchors from the nonnegative sites $0,\ldots,W-1$, where $W$ is the largest period in the batch. Since $1\le p\le W\le N$, these include every required residue independently of the length of the past. Keeping the entire collection of terminal columns until the end can exceed the memory allowance. Here each terminal batch goes straight to the integer tests described below. Any unresolved member halts the program without a result. The count `left` is the number entering this stage. The program checks that it is the sum of the number excluded by the terminal cyclic inequality and the number entering the integer procedure. No earlier or later batch participates in its proof. The computation checks both that this list is empty and that all live store references have been accounted for. Streaming affects the order of the tests and storage, preserving all interval comparisons.

The Floquet past table and the future table go through index 400. They are checked against exact rational powers. The table in (II) has indices 0 through 146. Its entries are checked against the indicated exact integer powers and are below $10^{99}$. The growth extension stays within its store. All future bounds remain one, and the looser global future padding $2^{60}$ is harmless.

### Weighted residual on a periodic table

The signed sum used near the end can also prove a contradiction using binary64 error bounds. After the first periodic contraction, and again at entry to the terminal tests, the code can apply this inequality to a batch of more than 40 columns whose periods are all at least 70. When the test is skipped or inconclusive all surviving information goes forward.

Take the mark at index 36 in a vector of length $p$. For residue $i$ choose an available copy minimizing the old radius, with exact real center $X_i=C_i+V_i$ and radius $R_i$. Ties have a consistent choice, starting at the smallest nonnegative representative. A complete period is present. Reading a neighbor beyond the end uses the same rule on the same residue. With $P$ the maximum period of the batch, rows at or above $p$ in a $P$-row calculation are masked in the sums. The shifts of $w$ use $w_{p-1}$ for the previous value at zero and $w_0$ for the next value at $p-1$, individually in each column.

Use the **actual stored** weights of `coarse_weights`. The rule establishing the test works with any finite signed weights, including repeated, clipped and zero weights. The algorithm suggests them by running the transpose recurrence in two directions to meet at the mark. It clips them at $10^{70}$. Accuracy of this choice has no role in the test.

Let $z_i=x_i-X_i$. With indices modulo $p$,
$$
 f_i=1+bX_{i-1}-a X_i^2-X_{i+1},\qquad
 \ell_i=bw_{i+1}-2a X_i w_i-w_{i-1}.
$$
Multiplying the actual equations by $w_i$ gives
$$
 B=\sum w_i f_i = \sum_i (-\ell_i z_i+a w_i z_i^2)
$$
at the exact parameter. For either sign $\sigma$ it follows that
$$
 \sigma B\le\sum_i (|\ell_i|+a\max(0,\sigma w_i)R_i)R_i .
$$
An additive parameter uncertainty of magnitude at most $S_0$ would add $S_0\sum|w_i|$ here. It is zero in this computation. Choose the sign of the **computed** total. A strict excess of its absolute value over the right hand bound including the numerical allowances in Section 4 proves exclusion. Even if the sign of the exact sum differed, the same inequality would apply to the chosen sign.

### Integer projection

The preliminary pass `compressed` subtracts a common anchor per residue, chosen from the centers at phases 0 through $p-1$. It bounds $C-C_{\mathrm{anchor}}+V\pm R$ using `nextafter` to round the difference, sum and final endpoint outwards, then intersects every copy by taking the maximum lower and minimum upper bounds. Empty intersections exclude the column. The anchor is exactly on the dyadic grid. In `recovered` the scale is $K=2^{144}$. Scaling a finite endpoint up by this power of two is exact in the range used. Take floors and ceilings of scaled offsets before adding the anchor in integer arithmetic. First use the projection below. A column which is still undecided after the optional further integer tests goes to the second pass with its original uncompressed arrays.

In `integer_box` let $K=2^{288}$. For each residue combine all copies of its coordinate. Given a box $C,V,R$, $KC$ is an integer, and lower and upper integer bounds for $Kx$ are

$$KC+\lfloor KV\rfloor-\lceil KR\rceil,\qquad KC+\lceil KV\rceil+\lceil KR\rceil.$$

Floors and ceilings use the exact integer ratios of the three binary64 numbers. Intersect these enclosures. Write $Kx_i=c_i+e_i$, $|e_i|\le r_i$, with $c_i$ the lower integer midpoint and $r_i$ the distance to the upper endpoint. The errors $e_i$ are real. The rest of the test uses exact integer and rational arithmetic.

Multiply the recurrence by $10K^2$ and sum with signed integer weights $w_i$. With indices taken modulo $p$, set

$$F_i=10K^2+3Kc_{i-1}-14c_i^2-10Kc_{i+1},\qquad
P=\sum_i w_i F_i,\qquad L_i=3K w_{i+1}-28c_i w_i-10K w_{i-1}.$$

A true orbit must satisfy

$$P+10K^2\epsilon\sum_i w_i+\sum_i(L_i e_i-14w_i e_i^2)=0.$$

With $s$ the sign of $P$ (either sign at zero), a sufficient contradiction is

$$ |P| > 10K^2 S\left|\sum_i w_i\right| + \sum_i \big(|L_i|r_i + 14\max(0,s w_i)r_i^2\big). $$

The same $\epsilon$ enters every row. This matters when the weights change sign. Coincident indices for periods one and two need no exceptions. To make most linear coefficients small, run the approximate transpose recurrence backwards from terminal data $(K,0)$ and $(0,K)$ at sites $(p,p-1)$. For the two resulting arrays $A,B$ use

$$w_i=\left\lfloor\frac{B_0 A_i+(K-A_0)B_i}{K}\right\rfloor.$$

The endpoint weights still satisfy $w_0=w_p=B_0$. All right shifts on signed Python integers here implement division by a power of two rounded towards negative infinity. For example the recurrence uses $\lfloor(3v_{i+1}+\lfloor-28c_iv_i/K\rfloor)/10\rfloor$, giving exactly $\lfloor(3Kv_{i+1}-28c_iv_i)/(10K)\rfloor$, since $3v_{i+1}$ is integral. Multiplication by $K$ is an exact left shift. Neither the original nor the shortened weights need to approximate an exact solution to any prescribed accuracy. The exclusion uses the actual integer $L_i$ for the weights chosen, including all their residuals. For $S=0$ the shift contribution vanishes identically.

### Additional integer tests at the marked phase

The first integer pass can do up to three additional reductions for $p>64$. They use $K=2^{144}$ with the same notation $Kx_i=c_i+e_i$, $|e_i|\le r_i$ as above. Phase zero in the compressed table is the mark. Only the coordinates have been folded modulo $p$. The real tangent of Section 1 need not be periodic.

In the past let $U_j=1$ for $0\le j\le 64$ by (II). Start with $q=0$, $t=K U_{64}$, so $|K u_{-64}-q u_{-63}|\le t$. For $j$ decreasing from 63 to 1, put $D=3q-28c_{-j}$ and update
$$
 q'=\left\lfloor 10K^2/D\right\rfloor,\qquad
 t'=\left\lfloor (3t+28r_{-j} U_j)K/|D|\right\rfloor+1+U_{j-1}.
$$
Indeed $|10K u_{1-j}-D u_{-j}|\le 3t+28r_{-j}U_j$. The floor in $q'$ costs at most $U_{j-1}$ in the bound $|K u_{-j}-q' u_{1-j}|\le t'$. Denote the final pair by $q_-,t_-$. On the forward side start with $q=0$, $t=K$, using $|u_p|\le1$. For $j$ decreasing from $p-1$ to 1 put $D=28c_j+10q$ and use
$$
 q'=\lfloor 3K^2/D\rfloor,\qquad
 t'=\lfloor (10t+28r_j)K/|D|\rfloor+2 .
$$
Here $|3K u_{j-1}-D u_j|\le 10t+28r_j$, so $|K u_j-q'u_{j-1}|\le t'$. Write the final pair as $q_+,t_+$. At zero $u_0=1$ gives
$$
 |28e_0-(3q_--10q_+-28c_0)|\le3t_-+10t_+ .
$$
Intersect the resulting interval, rounded out to integers, with $[-r_0,r_0]$ to obtain $[L,H]$. At a zero divisor the mark test instead uses the original interval. An empty interval eliminates the column.

For the exact parameter the program may now use $e_p=e_0\in[L,H]$ to contract the other displacements. At site $j+1$ suppose
$$
 |e_{j+1}-(q/K)e_j-z|\le h .
$$
At $p$ this holds for $q=0$ and the lower integer midpoint $z$ with the upper half-width rounded up. Work back over $j=p-1,\ldots,1$. With $D=28c_j+10q$ the unshifted orbit equation gives
$$
 |D e_j-3K e_{j-1}-(F_j-10Kz-7r_j^2)|\le10Kh+7r_j^2.
$$
Choose $q'=\lfloor 3K^2/D\rfloor$, $z'=\lfloor(F_j-10Kz-7r_j^2)/D\rfloor$ and
$$
 h'=\lfloor(10Kh+7r_j^2)/|D|\rfloor+2+(\lfloor r_{j-1}/K\rfloor+1).
$$
This covers outward rounding and the two floors defining the slope and constant. Thus $|e_j-(q'/K)e_{j-1}-z'|\le h'$. A zero divisor abandons this reduction before changing any box. Otherwise, project the stored relations forward from $[L,H]$, sorting the endpoints for negative slopes, rounding outwards and intersecting with the original bounds. Each step still uses the preceding interval in its original coordinates. Empty intersections exclude the column. Recenter the reduced intervals on their lower integer midpoints, round half-widths up, recompute $F$ and apply the signed projection again. All operations in the reductions are exact integer operations. If still undecided, use the second pass on the original inputs.

### Using the trace to reduce the last intervals

Some boxes are too wide for this test. Use the trace bound implied by the multipliers to narrow them before trying the projection again. All intervals here have endpoints on the grid $1/K$, rounded out by integer floor and ceiling. Products and quotients use all four endpoint combinations. A divisor interval containing zero ends the attempt as undecided.

In this paragraph revert to unscaled displacements $h_i=x_i-C_i'$ with $C_i'=c_i/K$ and $|h_i|\le r_i/K$. The derivative in coordinates $(x_i,x_{i-1})$ has matrix

$$M_i(x_i)=\begin{pmatrix}-2a x_i&b\\1&0\end{pmatrix},\qquad
T(x)=\operatorname{tr}(M_{p-1}\cdots M_0).$$

The change to delay coordinates is a constant invertible linear map. The trace of the product is the sum of the two multipliers. For a counterexample use $B_p=\gamma^p+(-b/\gamma)^p$ and $|T(x)|\le B_p$. Indeed, if $v$ is the larger real multiplier modulus, the absolute trace is $v+(-b)^p/v$, nondecreasing for $v\ge b^{p/2}$. For a nonreal pair $p$ is even and the trace has modulus at most $2b^{p/2}\le B_p$. To apply the mean value theorem, `trace_data` forms a balanced product tree both at $C'$ and on the box. For a node with product $LR$ and complementary product $W$ in $\operatorname{tr}(WLR)$, the complement for child $L$ is $RW$ and for $R$ it is $WL$. Start with the identity at the root. At leaf $i$ the partial derivative is $-2a W_{00}$. Thus we have an enclosure of $T(C')$ and intervals $H_i$ for the partial derivatives throughout the box.

The orbit equations give

$$h_{i+1}=b h_{i-1}-2a C_i'h_i + F_i/(10K^2)+\epsilon-a h_i^2.$$

Use $h_p=h_0$ and work backwards for $i=p-1,\ldots,1$, leaving row zero unused. Substitution of $h_{i+1}\in \alpha_{i+1}h_i+\beta_{i+1}h_0+z_{i+1}$ gives the next relation

$$h_i \in \frac{b h_{i-1}-\beta_{i+1} h_0+F_i/(10K^2)+[-S-a(r_i/K)^2,S]-z_{i+1}}{2aC_i'+\alpha_{i+1}}.$$

The initial triple at $p$ is $(0,1,0)$. Composing the stored relations forwards gives $h_i\in t_i h_0+q_i$ with $(t_0,q_0)=(1,0)$. The mean value theorem now implies

$$T(x)\in E+D h_0,\quad D=\sum_i H_i t_i,\quad E=T(C')+\sum_i H_i q_i.$$

Consequently $h_0$ lies in $([-B_p,B_p]-E)/D$ whenever $D$ excludes zero. Substitute that enclosure back into the forms for $h_i$ and intersect. An empty coordinate excludes the box. Otherwise try the projection again. Try at most eight refinements. An undecided box makes the whole certification fail.

## 4. Rounding errors

Assume IEEE binary64 with rounding to nearest, $u=2^{-53}$. NumPy's element-wise operations used here ($+,-,\times,/$, square root, `rint`, comparisons) are correctly rounded. Overflow, division by zero and invalid operations raise, so no NaN or infinity can remove a column. The constants are `ETA` $=2\cdot10^{-15}>18u$, `UP` $=1+90u$, `ABS` as defined below, `TINY` $=10^{-150}$ (underflow in the $u$-bounds). The stored $1.4$ and $0.3$ have relative error below $u$, which counts as one more rounding.

**Sizes.** A newly tightened box computed by `past`, `future` or `jet` is accepted only with radius at most $0.5(1+10^{-14})$. If then $|C_i|>1.835$, the box has no point with $|x|\le1.33$, and the column is removed. A thin split can move this center by less than $10^{-6}$. Other new boxes come from clipping to $|x|\le1.33$. Hence always $|X_i|<1.84$ and $2a|X_i|<5.152$. A centre is rounded to a grid and the rest is kept exactly in $V_i$. The grid spacing stays at $2^{-52}$ throughout, so $|V_i|\le2^{-53}<1.2\cdot10^{-16}$, the stored allowance for the offset. A sum of a center and a grid point below 2 in total modulus is exact.

**Residual.** Put $f_i^0=1+bC_{i-1}-aC_i^2-C_{i+1}$, $z_i=2^{52}C_i$, and
$$
 N=2^{104}(10 f_i^0)=10\cdot2^{104}+(3z_{i-1}-10z_{i+1})2^{52}-14z_i^2 .
$$
Here $N$ is local notation. The centers in this calculation have modulus below 2. The array conversion of $z_i$ to a signed 64-bit integer is exact. NumPy fixed-width integer array products and differences wrap modulo $2^{64}$. Thus `bits` is the signed representative of the low 64 bits of $N$. Write $h=2^{-64}$ times that representative and $y=N/2^{64}$. Then $y-h$ is an integer and $|h|\le1/2$.

The elimination in `past` computes these values in blocks of at most four rows. The integer conversion uses the same centers. For a block starting at $i$, its successive triples have middle rows $i,\ldots,\min(i+4,m)-1$. Arithmetic in a block is elementwise, with no horizontal reduction. The forward elimination then consumes the values in the original order, including a possibly shorter final block.

**Grouping center residuals in forward sweeps.** For unshifted rows in `future` and the suffix in `jet` use groups of at most six consecutive center residuals, from `start` up to but excluding `until`. With local site $j$ referring to $j+82$ in the suffix, the residual updating the next site is needed only up to the number of actual columns reaching local site $j+1$. These lengths are in decreasing order. At a group start $s$, all columns used for the group have rows $s-1,s,s+1$. For any later input row $h$ fill the inactive tail from the first column not reaching $h$ with zeros. A row calculation is elementwise over the three consecutive abscissas with the same scaled integer formula as above. Each output used at site $j$ therefore comes from three actual inputs. The group ends at the last permitted input row, with the last residual one row earlier. Only center residuals are batched. The affine and interval recurrences remain sequential. The translated rows use their own formula.

The ordinary floating evaluation of $y=2^{40}(10+3C_{i-1}-10C_{i+1}-14C_i^2)$ has error at most $4.00001u\cdot92\cdot2^{40}<0.05$, since each term passes through at most four rounded operations and the total absolute input is bounded by $10+6+20+56$. The exact power of two introduces no error. Converting the signed residue to binary64 and scaling gives a value within $u|h|$ of $h$. Subtracting it from the ordinary evaluation adds at most $u(92\cdot2^{40}+1)$ to the error. Thus rounding this difference to the nearest integer recovers $y-h$ exactly, well below $2^{53}$ in magnitude. If this integer vanishes the conversion error is at most $u|y|$. Otherwise $|y|\ge1/2$ and $u|h|\le u|y|$ as well. Adding the converted residue back and dividing by $10\cdot2^{40}$ gives an error below $4u|f_i^0|$ for nonzero $f_i^0$ and zero error at zero. No small nonzero result here approaches underflow.

**Small residuals with offsets.** Write $Z_i=2^{52}C_i$ and $t_i=\operatorname{rint}(2^{107}T_i)$ for an offset of modulus at most $1.2\cdot10^{-16}$. Either use $T_i=V_i$ for the periodic sum or the localized translation described in Section 2. In both uses the purpose is to enclose the residual at the exact real centers $C_i+T_i$. Take $U_i=t_i 2^{-107}$. Substitution of $U$ for $T$ changes the residual by at most
$$
    (1+0.3+2.8(2+2\cdot10^{-16}))2^{-108}<2.2\cdot10^{-32}.
$$
Here and in this paragraph $U_i$ denotes the rounded offset, unrelated to tangent bounds. The scaled residual at the rounded offsets is
$$
 \begin{split}
 2^{107}\cdot10 f_i(C+U)
 ={}&10\cdot2^{107}+(3Z_{i-1}-10Z_{i+1})2^{55}-112Z_i^2\\
    &+3t_{i-1}-10t_{i+1}-28Z_it_i/2^{52}-14 t_i^2/2^{107}.
 \end{split}
$$
Use this result only when the absolute value of the computed unshifted $f_i^0$ is below $3\cdot10^{-15}$. In `adjoint_bound` this substitution is further restricted to 32 rows about the mark. The magnitude of the exact residual at $C+U$ is then below $3.84\cdot10^{-15}$ by the preceding estimate on $f_i^0$ and $|C_i|<2$. The scaled value has magnitude below $6.24\cdot10^{18}$. The omitted fractional term and the last term together lie in $[0,40)$ since $|t_i|<2\cdot10^{16}$. Thus the signed low 64 bits recover the integer part before those subtractions exactly, even if intermediate array products wrap. Other rows of this auxiliary calculation have no influence on the selected rows.

For clarity, write $Z=x_0+2^{26}x_1$, $t=y_0+2^{26}y_1$, with low parts in $[0,2^{26})$ for either sign. With $d=28(x_0y_1+x_1y_0)$ and $e=28x_0y_0+2^{26}(d\bmod 2^{26})$ we have
$$
 28Zt/2^{52}=28x_1 y_1+\lfloor d/2^{26}\rfloor+\lfloor e/2^{52}\rfloor+(e\bmod2^{52})/2^{52}.
$$
Use signed floor shifts. These parts fit, since $|x_1|\le2^{27}$, $|y_1|<2^{29}$, $|d|<2^{61}$, $|28x_1y_1|<2^{61}$, $0\le e<2^{57}$. The last fractional part converts exactly to binary64. Computing $14t_i^2/2^{107}$, adding that fractional part, converting the integer, subtracting and multiplying by $0.1\cdot2^{-107}$ costs below $4.01u$ times the magnitude of the computed residual plus $10^{-44}$. Indeed the integer conversion, subtraction, stored decimal constant and final multiplication each cost one rounding. Replacing the magnitude of the integer by that of the result before scaling plus 40, and forming the two terms bounded by 40, costs at most $500u$ on the large integer scale, less than $10^{-44}$ after scaling. Allow $4\cdot10^{-32}$ absolute in addition to the relative bound to cover offset rounding.

When the small-residual formula is not used, evaluate the displayed translation of $f_i^0$ in Section 2 directly. The absolute sum of the additional terms is at most $8.3\cdot10^{-16}$. They incur fewer than ten roundings each. Using the unshifted bound of $4u$ above and one addition to combine with it costs at most $5.02u$ times the final magnitude plus $4\cdot10^{-30}$, by $|f_i^0|\le |f_i(C+T)|+8.3\cdot10^{-16}$. The full pass adds $3\cdot10^{-15}|\widehat f_i^0|$ as well in this case. The inequality for the weighted sum uses the relative allowance on the product described below. The same bounds for the translated residual plus $a\widetilde V_i^2$ allow one additional sum, with an absolute allowance below $10^{-45}$ for this last correction. Relative costs through the four further additions in the recurrence are below $11u$ and fit $1.35\cdot10^{-15}$.

Subtracting $T_1$ at the initial change of origin costs at most two units on $|d|+|T_1|$, using the new $d$. Even with the extra contribution of the translation to the first multiply-add this fits `ETA` on that sum. For recording the displacement of a translated site the addition costs at most $u(|p|+|T_i|)$, also covered by `ETA` on this sum, with the absolute floor. These operations do not change the stored slopes.

**Error in the weighted test.** In the expression for $\ell_i$ take the computed terms $\widehat d_i$ for $2.8 X_i w_i$ and $\widehat c_i$ for $0.3w_{i+1}$. Including the two subtractions, each term passes through at most six roundings counting the constants and the sum $C_i+V_i$. Thus
$$
 |\ell_i|\le|\widehat\ell_i|+8\cdot10^{-16}(|\widehat d_i|+|\widehat c_i|+|w_{i-1}|)
$$
up to subnormal terms covered below. For $T_i'$ the computed product of $w_i$ with the residual, use
$$
 |B-\widehat B|\le
       \sum_{i<p} \big(3.5\cdot10^{-14}|T_i'|+D_i|w_i|\big)+10^{-95}.
$$
Here $D_i=4\cdot10^{-32}$ when the small-residual result is used, $4\cdot10^{-30}$ elsewhere. The offset error estimates above have ample absolute slack even after multiplication. Including residual evaluation, conversion to the stored product and a sum of at most 192 terms in any binary reduction order requires less than $210u$ on absolute terms. The code uses over $315u$. Nonnegative contributions to the error bound and signed-square bound, including the stored $1.4$, use fewer than 240 roundings on each term. The final factor $1.000000000002$ exceeds $(1-u)^{-500}$. The extra absolute pad $10^{-85}$ absorbs underflow in the comparisons and the sum. Even $10^5$ underflow errors each magnified by $10^{70}$ and $10^4$ are below $10^{-240}$, and actual radii here are below three. Thus only a strict excess can cause rejection.

**Rounding in (4).** All weights in this comparison are the stored binary numbers. The program uses $|w_i|\le10^{65}$, $|J|<10^{61}$ and checks $|C_i|<2$, $|V_i|\le1.2\cdot10^{-16}$ and $0\le R_i<3$. The grid check is made again before computing the residuals. Finite values of the weights suffice even if the tridiagonal approximation is poor.

For a central orbit residual, the code first evaluates $f_i^0$ on the grid, then adds
$$
 bV_{i-1}-2a(C_i+V_i)V_i-V_{i+1}+aV_i^2.
$$
This is the required correction exactly. The absolute terms of this correction total less than $8.4\cdot10^{-16}$. Each passes through at most ten roundings. Together with the $4u$ relative error on $f_i^0$, the final addition and multiplication by $w_i$, the error is below
$$
 10^{-14}|\widehat t_i|+4\cdot10^{-30}|w_i|,
$$
where $\widehat t_i$ is the stored weighted residual. To see the effect of cancellation, bound $|f_i^0|$ by the absolute corrected residual plus the stated sum of absolute corrections. With at most 192 entries a sum in any binary reduction order, followed by one addition of the boundary value, costs less than $200u$ on the sum of their absolute values and one rounding on that boundary value. The code charges $5\cdot10^{-14}|\widehat t_i|+5\cdot10^{-30}|w_i|$ per term.

The boundary evaluation uses the grid differences before adding the offsets. Differences of these centers are exact multiples of $2^{-52}$ and are exact when close. Even without exact subtraction they have relative error at most $u$ when nonzero. Let $S$ be the expression `rscale` in the program, namely the sum of the absolute input terms in the expanded boundary expression, using those absolute differences and separate absolute offsets. At most fourteen roundings affect any one term, including the final addition to the interior sum. Nonnegative scale formation itself takes fewer than twenty roundings per term. The allowance $8\cdot10^{-15} S$ therefore covers the boundary error even with cancellation.

For an interior derivative, the four terms are $bw_{i+1}$, $J[i=P-1]$, $-2aY_iw_i$ and $-w_{i-1}$. Each passes through at most eight roundings, including formation of $Y_i$ and the constants. Charge $1.5\cdot10^{-15}$ times the sum of $|w_{i+1}|$, $|J|[i=P-1]$, the magnitude of the computed product for $2aY_iw_i$ and $|w_{i-1}|$. For each endpoint the two terms pass through at most four roundings and the code charges $10^{-15}$ on their absolute scale. Costs of the unsigned products and nonnegative sums in the comparison, including the coefficient $a$, are covered by the final factor $1+10^{-11}$, greater than $(1-u)^{-500}$ even after rounding. Underflow terms are far below $10^{-82}$. For example, $10^6$ errors of size $2^{-1022}$ each enlarged by $10^{75}$ still total less than $10^{-226}$. The only large factors after an underflow in this evaluation are weights or the reference multiplier, with the other slope factors below $10^{12}$ by the divisor guards. Calculation of heuristic weights is separate. This proves the strict rejection test in (4).

**Exact parameters.** The shift is identically zero. The base allowance `ABS` is the stored value of $10^{-34}$, a positive absolute pad in addition to the relative terms. The names referring to shifts are retained to ease comparison with the source. Every application below is to the unshifted rational map.

**Error budgets for the two directional sweeps.** In this section $q$ is always the actual stored number. Its discrepancy from a quotient is paid for at the step that forms it. We use $u=2^{-53}$. In particular $5\cdot10^{-16}>4.50u$, $3.8\cdot10^{-16}>3.42u$, $2\cdot10^{-16}>1.80u$, $10^{-15}>9u$, $6\cdot10^{-16}>5.40u$, $1.4\cdot10^{-16}>1.26u$, $8\cdot10^{-17}>0.72u$ and $1.35\cdot10^{-15}>12.15u$. These inequalities hold for the stored constants too. In the estimates below a product of up to $n\le 40$ separate factors $1+\delta$ or $1/(1+\delta)$ with $|\delta|\le u$ costs at most $(n+0.001)u$ in relative error. This follows from $(1-u)^{-n}$, and applies term by term through sums even with cancellation. The small slack between the displayed upper bounds and the budgets covers rounding when evaluating a budget. Nonnegative contributions passed through up to 40 operations in a radius are covered by `UP`, including the final addition of other errors. Gradual underflow costs at most $2^{-1074}$ per elementary operation in addition to this model. Within one step the divisors in the past are clamped at $10^{-9}$, and every future slope has magnitude at most $3.1\cdot10^{11}$ because the divisor used for it is at least $10^{-12}$. When forming the future tangent radius a smaller divisor can occur, but the positive slope-error budget is added **before** dividing. The initialized and updated live tangent bounds are at least the stored floor $10^{-150}$, using the old bound or a bound containing that floor. Thus this numerator contains a term larger than $10^{-167}$ before division. Any underflow error in forming the divisor error term, even multiplied by a future tangent bound as large as $2^{60}$, is negligible relative to one unit on this lower bound. For the division itself and the alternative triangle bound there is the absolute pad `TINY`. The past pass can use larger input bounds on $|u_i|$. They are below $10^{105}$ since $(913/500)^{400}<4\cdot10^{104}$ and $16^{82}<10^{99}$, and its inverse divisor is below $1.01\cdot10^9$. Even $100\cdot2^{-1074}\cdot10^{105}\cdot10^{10}<10^{-205}$ fits the absolute tangent floor after a past step. The orbital residual has the much larger pad `ABS`.

**Past phase.** Let $B=bq-2aX_i$, with $X_i=C_i+V_i$ the exact sum. Let $\widehat B$ be the stored divisor before any clamp. Put $e=|\widehat B-B|$. Forming $bq$ involves two roundings, including the constant. Forming $2aX_i$ involves three, counting the sum, the constant and the product. The last subtraction costs at most $1.001u|\widehat B|$, measuring its error in terms of the stored result. Thus, apart from underflow,
$$e\le u(1.001|\widehat B|+2.001b|q|+3.001\cdot2a|X_i|).
$$
Use $2a|X_i|\le |\widehat B|+b|q|+e$ and absorb the term in $e$ to obtain
$$e\le u(4.02|\widehat B|+1.52|q|).$$
The code uses $5\cdot10^{-16}|\widehat B|+2\cdot10^{-16}|q|$ in `fac`. Add $2\cdot10^{-9}$ if clamping, accounting also for the sign of the old number. This coefficient error is paid with $S_i=|V_i|+R_i$ and $U_i$, **before** dividing. This follows by moving the change of divisor times the actual $v_i$ or $u_i$ to the right side of the equation.

In the numerator $\sigma-(bM+f_i^0+aV_i^2)$, the stored residual sees up to three more additions after its evaluation, the $bM$ term at most five roundings including the constant. Excluding the term in $\sigma$, a bound is $7.01u(|\widehat f_i^0|+|M|)+10^{-45}$, since $aV_i^2<2.1\cdot10^{-32}$. This fits $10^{-15}(|\widehat f_i^0|+|M|)$ and `ABS`. The errors proportional to $\sigma$ are covered by inflating its positive radius contribution, which also accounts for the centering by the same computed $\sigma$. Use the possibly clamped divisor for the following inverse. If $q'= \operatorname{fl}(1/\widehat B)$, $|1-q'\widehat B|\le u$. This costs at most $uU_{i+1}$ in the tangent numerator. In the orbit relation the coefficient and the new intercept together cost at most $3.01u(|M'|+|q'|S_{i+1})$ after division. The respective allowances are $1.4\cdot10^{-16}U_{i+1}$ before multiplication by $|q'|$, and $6\cdot10^{-16}(|M'|+|q'|S_{i+1})$ afterwards. The reciprocal rounding in the other positive contributions is covered by `UP`.

On the way back the computed center $p=q p_{\rm next}+M$ sees at most two roundings, with $|q p_{\rm next}|\le (1+4u)(|p|+|M|)$ up to underflow. The pad `ETA` times $|p|+|M|+S_i$ also covers rounding of the intersection endpoints. Comparing two rounded endpoints uses monotonicity of rounding. The midpoint and radius carry a further `ETA` times the sum of endpoint magnitudes. The absolute slope product used in the lower tangent test is updated once per step, with its rounding added into the error radius at that step. Moving the center of the last row by a grid displacement costs one subtraction from $M$, also covered by `ETA`. In a thin split ($R<10^{-6}$) one forms the new offset relative to $C$, with one rounding of $V\pm R/2$ covered by `ETA`$(|V|+R)$, then decomposes the binary number into a grid part and remainder.

**Future slopes and mark.** In the future the exact divisor is $B_i=2aX_i+q_i$. The added $q_i$ is already stored, so it takes the place of $bq$ with no product or constant error. This gives
$$|\widehat B_i-B_i|\le u(4.02|\widehat B_i|+3.02|q_i|).$$
We will also use $|\widehat B_i-B_i|\le u(20.7+1.001|q_i|)$ by counting the last sum directly on its two terms, since $2a|X_i|<5.152$. Applying the slope inequality with the stored divisor moves the error to the numerator multiplied by $U_i$. The code forms this part together with $2aR_i U_i$ using $5\cdot10^{-16}|\widehat B_i|+3.8\cdot10^{-16}|q_i|$. Division of the coefficients by the stored $2a$ and its later multiplication are covered by the slack and the inflation of positive terms. For an unclamped $q_{i-1}=\operatorname{fl}(\widehat b/\widehat B_i)$,
$$|b-\widehat B_i q_{i-1}|\le b(2+u)u<0.61u.$$
Hence $8\cdot10^{-17}U_{i-1}$ suffices. In a batch with clamping, the program uses the computed residual $\widehat\rho_i$ plus $1.4\cdot10^{-16}$. The product $\widehat B_i q_{i-1}$ is nonnegative and at most $b(1+3u)$. Thus even counting two roundings on each of the two terms in the subtraction, including the constant, formation of this residual costs less than $1.21u$ absolute. A universally valid second bound is the sum of the magnitudes estimated from the old boxes. In the direct evaluation at the mark the sum $B_0=bq^{\rm past}-2aC_0-q^{\rm fut}$ has at most four roundings per term. The pad `eB` is more than 4.5 units of the corresponding absolute terms, doubled for the next use in the forward phase. Division by $2a$ and conversion to midpoint and radius are covered by `ETA`$(|lo|+|hi|)$. The mark residual, linear term and slope are evaluated with at most ten roundings per term, including the first reconstruction of $p,k$ at site one. The term in $\tfrac12 a s^2$ is also carried as a positive radius and inflated.

**Second lift for the slope mismatch.** Before the tangent intersection at the mark we sometimes replace the provisional $\widehat B_0$ by a value obtained from signed 64-bit integers. The two stored slopes $q_-,q_+$ here are the actual binary64 values constructed by the past and future eliminations, respectively. Their errors as orbit or tangent relations remain in the ordinary radii and tangent bounds. The new lift estimates just the real combination
$$
         B_0=(3q_- -28 C_0-10q_+)/10.
$$
The guards require $|q_\pm|\le3$ and $|\widehat B_0|\le1/4$ from the direct evaluation. Thus $|B_0|<0.251$ even using the original four-unit estimate with $|C_0|<2$. Write $D=2^{61}$, $Z=2^{52}C_0$, $m=\operatorname{rint}(Dq_-)$ and $n=\operatorname{rint}(Dq_+)$. Scaling is exact, both rounded integers are in the signed range, and
$$
      J=3m-28\cdot 2^9 Z-10n,\qquad
      |J-10D B_0|\le13/2,\qquad |J|<2^{63}.
$$
Indeed $2^{63}=4D$ and $2.51D+6.5<4D$. Array operations on signed 64-bit integers can therefore recover this sum modulo $2^{64}$ even when individual products exceed the signed range. The unselected lanes use zero for the two scaled slopes and are discarded by the mask.

The two slope roundings cost at most $13/(20D)<2.82\cdot10^{-19}$ in $B_0$. Conversion to binary64, representing $1/(10D)$ and multiplication together cost at most $3.01u$ relative to the computed value. Thus the new allowance $3.6\cdot10^{-19}+4\cdot10^{-16}|\widehat B_0^{\rm new}|$ suffices, including rounding of this allowance. The original radius inflation, comparison and midpoint allowances still apply. For the later use in the center and slope recurrence we first add $4.1\cdot10^{-16}|q_+|$ to this allowance. With the existing factor two this covers both the mismatch error and the reconstruction terms involving $q_+w$ and $q_+s$ separately, at more than seven units for the latter, which need at most two each. Other terms retain their existing budgets. The rule is limited to tables of at least 25 rows through the mark. Nothing in the argument requires the lift to be attempted.

**Forward phase.** Here are details of a bound for the forward recurrence. It uses the old boxes, even if a new narrower box is about to be stored. Set $w_i=|k_i|s+r_i$, $Q_i=|V_i|+|p_i-V_i|+w_i$ in the full pass, $D=Q_i+|q_{i-1}|Q_{i-1}$, $L=5.16+|q_i|$. Use the translated $V_i$ where applicable. In the full pass $|p_i|+w_i\le Q_i$ by the triangle inequality, so this size estimate bounds every possible displacement in the affine form. At the initial site the same role is played by the absolute midpoint plus radius. The overlap test gives $|p_i-V_i|\le R_i+w_i$ up to the comparison pad. The stored center $e$ of the preceding residual is bounded using $p_i=\operatorname{fl}(\operatorname{fl}(q_{i-1}p_{i-1})+e)$. Solving this equality for $e$ gives $|e|\le(1+4u)(|p_i|+|q_{i-1}p_{i-1}|)$ plus underflow. Thus $D$ covers this cost with the stated slack. When the form gets wide the program falls back to the old box, with $p_i=V_i,k_i=0$. Otherwise $w_i\le1$ and $|p_i-V_i|<2.35$. In particular $D$ bounds $|v_i|$, $|p_i|$, $|k_i|s$, and the absolute center and scaled linear coefficient of $\delta_{i-1}$, allowing a relative $2\cdot10^{-13}$ for the tests and preceding multiply-adds. This slack is included in the ceilings below. For the fallback the last two coefficients are zero and the triangle bound is used.

In (2) the effect of the divisor error is $(\widehat B_i-B_i)v_i$. For the residual use $b\le (1+4u)|q_{i-1}|L$. Without clamping, omitting the residual costs less than $(2.01u)|q_{i-1}|L$. For the explicitly formed residual the same bound follows by adding the error on $b$, the product and the subtraction. The latter two together cost at most $u(|\widehat B_i q_{i-1}|+|b-\widehat B_i q_{i-1}|)+O(u^2)b\le (1+12u)ub$. In a clamped column $|q_{i-1}|\ge b(1-3u)/0.05$, so the **computed** $|\widehat\rho_i|$ is at most $0.051|q_{i-1}|$. In other columns using the explicit residual this last estimate may be replaced by $4uL|q_{i-1}|$. These bounds also cover batches with a mixture of divisor choices.

| Source | Upper bound in units of $uD$ |
| --- | --- |
| Divisor error | $20.7+1.001\lvert q_i\rvert$ |
| Residual error | $10.4+2.02\lvert q_i\rvert$ |
| Center update in (2) | $49.9+4.01\lvert q_i\rvert$ |
| Scaled linear coefficient update | $55.5+3.01\lvert q_i\rvert$ |
| Formation of $p_{i+1},k_{i+1}$ | $21.2+6.01\lvert q_i\rvert$ |
| Total | $157.7+16.051\lvert q_i\rvert$ |

For the center, $\widehat B_i d$ costs at most four roundings, the term $a(p_i-V_i)^2$ at most eight including the two copies of the subtraction and the succeeding sums. The optional residual product has two. Thus one may use $4.001L+8.001\cdot1.4\cdot2.35+2.001\cdot0.051$ plus second-order terms. For the scaled slope use $3.001L+6.001\cdot2.8\cdot2.35+2.001\cdot0.051$. The next two multiply-adds together use $4.001|q_i|+2.001L+3.001\cdot1.4\cdot2.35+2.001\cdot0.051$. The parts proportional to $\tfrac12 a w_i^2$ are covered by `UP` on its positive radius contribution. All these ceilings fit `ETA`$(9+|q_i|)>u(162+18|q_i|)$.

For unshifted rows the residual $\widehat F=\operatorname{fl}(\widehat f_i^0+\operatorname{fl}(aV_i^2))$ has a separate term. Besides its reconstruction there is one sum with the offset correction, up to three additions in (2), and one addition when forming $p_{i+1}$. The overall error is bounded by $9.02u|\widehat F|+10^{-45}$, using $aV_i^2<2.1\cdot10^{-32}$, even if that correction nearly cancels the residual. The program uses $1.35\cdot10^{-15}|\widehat F|$ and `ABS`. For translated rows apply the separate offset analysis above, with its additional absolute allowances. Updated forward tangent bounds and orbital radii are inflated. The comparison with an old box allows 90 units on the sum of the radii.

**Translated constant at the mark.** When translating sites 1 to 12, we may compute
$$ F_* = 1+bC_{-1}-aC_0^2-C_1+bM-T_1 $$
in a single lift. Here $M$ is the current past intercept. The use of the lift requires $|\widehat f_0^0|<3\cdot10^{-15}$ and $|M|<4\cdot10^{-16}$. Let $Z_i=2^{52}C_i$, $L=2^{107}$, $m'=\operatorname{rint}(LM)$ and $t'=\operatorname{rint}(LT_1)$. For the two rounded offsets the exact scaled integer numerator is
$$
 10L+(3Z_{-1}-10Z_1)2^{55}-112 Z_0^2 + 3m'-10t'.
$$
The first term vanishes modulo $2^{64}$. The full integer has absolute value less than $10L\cdot3.25\cdot10^{-15}<2^{63}$, by the relative error bound for $f_0^0$ and the offset bounds ($|T_1|\le1.2\cdot10^{-16}$). Thus the signed residue of the **sum**, with intermediate operations modulo $2^{64}$, is the exact integer. Only entries passing the guards supply a constraint. Rounding both offsets changes $F_*$ by at most $(1+b)2^{-108}<4.01\cdot10^{-33}$. Integer conversion and multiplication by the stored reciprocal scale introduce at most $3.01u$ relative error on the lifted value.

Use this value in $d_0=F_*+w(B_0-aw)-a s^2/2$. The cost of the two offsets is covered by the extra $6\cdot10^{-33}$. The coefficient of the computed forcing in the error bound is $2\cdot10^{-15}>18u$, covering the lift conversion plus the remaining additions and the first reconstruction. For the direct mismatch, in the terms involving $q_0 w$ and $q_0 s$, even four units in $B_0$ followed by two in reconstruction fit the doubled coefficient allowance ($2\,\mathrm{eB}$). All other terms are as in the mark calculation above. The full $be$ contribution remains present. When absorbing the affine term at the mark, the enlarged mark radius also serves as the previous radius for any explicit first-step divisor correction. This covers the term in the computed slope residual times the uncertainty in the mark. The procedure does not infer any periodic or tangent information from the integer lift itself.

**Constant forms near the translated mark.** The branch called `sharpen` uses a separate estimate for the first twelve translated sites of a full growth sweep after the affine term has already been absorbed. Its offset is zero in the translated coordinates, and the whole step is unclamped. At the entrance to the step we have $v_i=p_i\pm r_i$ and use the size $Q_i=|p_i|+r_i$. Previous and current displacements refer to the translated coordinates, including the original mark at index zero. Here the code explicitly covers the rounding of the next reconstruction before the next step.

Write $D_i=|\widehat B_i|$ and $\alpha_i=|q_i|$. The step still includes $D_i h$ from the old residual, the same nonlinear allowance $2a|p_i|r_i+a r_i^2/2$, the forcing pad for the translated residual and the separate $1.35\cdot10^{-15}$ allowance times the absolute stored forcing. It replaces the general relative cost by
$$
 (5\cdot10^{-16}D_i+3.8\cdot10^{-16}\alpha_i)Q_i+
 8\cdot10^{-17}Q_{i-1}
 +3.8\cdot10^{-16}D_i |d_{\rm old}|
 +1.3\cdot10^{-15}|p_i|^2
 +2.6\cdot10^{-16}(\alpha_i |p_i|+|d_{\rm new}|).
$$
The first two terms are precisely the divisor and residual errors of the unclamped slope calculation above. In the update of the constant, the product with the old center sees a multiplication and two subtractions, costing less than $3.01u$ on that product. The term $a p_i^2$ sees the constant rounding, two products, the sum with the half-square and the final subtraction. Its cost is below $5.01u\,a|p_i|^2$. The half-square itself occurs in the positive radius and is covered by the outward inflation. In constructing the next $p$ there is only a product and an addition, each applied to stored quantities. Their cost is less than $2.01u(\alpha_i |p_i|+|d_{\rm new}|)$. These three estimates fit the last three displayed terms with room for forming their nonnegative scales. The first reconstruction at the mark is covered separately above. Ordinary radius inflation and absolute allowances remain in force. At a clamped step, outside the translated sites or with a linear term still present the code uses the general budget.

**Outward enclosures at the two cutoffs.** The tangent restart and each radius after absorbing a linear term are of the form $a+|b|c$ for stored nonnegative bounds $a,c$. The code inflates each computed sum by `UP` and adds `TINY`. Products, additions and inflation involve fewer than 40 roundings of nonnegative terms. The margins above cover these operations, including the stored sum used for the orbital radius. The new radius feeds the subsequent step, even when the batch loses some columns at the cutoff. Skipping an upper-bound update returns an already valid enclosure. The direct overlap computation uses the same endpoint pads and `box` operation as the general routine.

**One-step bounds.** At a live input $|C+V|<1.84$, $R<1.34$ and $|C+V|+R<2.34$. Indeed a recomputed narrow radius is at most $0.5$ with the center test above. A larger-radius box is made from clipped global endpoints. Even through a thin split the sum changes only by rounding. A live center on the grid plus another grid displacement of total modulus below two is exact. For endpoint formation $C+V\pm R$ the error is below $6u$ in absolute value, including a possible rounding of the enlarged radius in `split`. The pad $10^{-15}$ covers this, or $2\cdot10^{-15}$ in `tile` and `junction`. When forming a box from endpoints its radius is measured from the **rounded** center and inflated. The same bound applies to the input endpoints of `short_tile`.

For `image`, summing absolute terms using the centered-square formula costs at most $1+0.3(2.34)+1.4(2.34)^2<9.4$ in magnitude. Each term sees at most ten roundings, including the evaluation of its center and the last padding operation. Even $11u$ times this bound fits $2\cdot10^{-14}$. In `children` one can use $(2.34+1+1.4(2.34)^2)/0.3<36.8$ after division, with the same factor $11u$, covered by $5\cdot10^{-14}$. Here the pre-enlargement of the radius of the middle site by $10^{-15}$ absorbs its center rounding. These coarse bounds allow that enlargement as well.

For `sweep` all inputs after clipping have modulus below $1.331$ on a viable branch. Forming $1+b x_{i-1}-x_{i+1}$ costs below $12u$ absolute, well inside the $10^{-14}$ pad. After padding, monotonicity allows taking the positive part, dividing by $a$ and taking square roots. The latter two operations including the coefficient and the endpoint padding cost below $6u$ absolute since the square roots are below $1.41$. The allowance there is $10^{-15}$. For the other recurrence updates use a sum of term magnitudes below $4.82$, divided by $0.3$ for the backward update. Eight units times these bounds suffice including coefficients and final rounding, within $10^{-14}$ and $2\cdot10^{-14}$ respectively. For the four edge tests the largest such sum is less than $32$ for an update dividing by $b$, less than $2$ for the others. Twelve units times those bounds fit $10^{-13}$ and $10^{-14}$. An interval made empty by a new endpoint cannot become viable by another intersection. Minima and maxima are exact.

**Arithmetic at the two changes of origin.** The first center $w$ is a sum and difference of grid displacements and the two stored intercepts. Each term passes through at most six roundings. The scale for the first change of origin is
$$|c'_- -c_-|+|M|+|M'|+|q(c'_0-c_0)|+(|q'|+|q|)(|V'_0|+R'_0).$$
The error in forming the slope difference and its product with the input size uses at most another four units on the last term. The factor $2\,\texttt{ETA}>36u$ on this scale covers the center and correction errors. Positive radius summation is padded by $\texttt{UP}$ and the absolute allowance is $10^{-110}$. The second scale for initializing the two-parameter form is
$$
 L_1=|d|+|J|(|w|+E)+|c_+-F_1|+|q_*|(|F_0-c_*|+|V|+R).
$$
Here $w,E$ are the **stored** values after the first change. In $p_1,l_1$ every term passes through at most nine roundings, counting the coordinate differences. The expanded absolute terms for the two coefficients together are bounded by $L_1$. Their combined error is less than $11u L_1$ plus underflow. The nonnegative scale is computed with at most ten roundings per term. The initial allowance $8\cdot10^{-15}$ times this scale plus `ABS` covers both errors. Separately the positive bound on $m_1$ is rounded out with `UP` and `TINY`. The first change of origin already enclosed the whole uncertainty in $\eta$. The second only needs to cover its own arithmetic. The bound on $J$ and the slope clamps ensure the absolute pads dominate any underflow. The comparison with the original $[-e,e]$ uses the padded sum of the two radii.

**Rounding of the two-parameter recurrence.** For this paragraph take all incoming stored values as real numbers. The positive formation of $r_i$ uses two sums, `UP` and `TINY`. The separation comparison uses a rounded subtraction and a positive sum with `UP`. The radius floor dominates underflow. A live step to another site has $|F_i|<2$, $|p_i|\le3$, $r_i\le1$. Write $w_i=|p_i|+r_i$ here, with $r_0=R$. Relative to the exact transition evaluated at these inputs, charge the absolute errors in the three output coefficients and any shortfall of the unpadded positive remainder to the same new error radius. For clarity, a bound on the sum of absolute monomials for these four expressions is
$$
 |f_i|+b w_{i-1}+1.4(2|F_i|+|p_i|)|p_i|
 +2.8(|F_i|+|p_i|)r_i+1.4r_i^2
 \ \le\ |f_i|+0.3w_{i-1}+15.4w_i .
$$
The last contribution counts the half-square twice. Even if a center or coefficient nearly cancels, expansion before estimation gives this same bound. In each output a term passes through fewer than twelve roundings before the explicit error pad. This includes the $4u$ allowance on the center residual (followed by three sums), the rounded constants and products in $a p_i(2F_i+p_i)$, the sum and product defining $g_i$ followed by one multiplication and a sum, and the constant and two products in the half-square. Taking absolute value of the computed $g_i$ costs at most the error already counted by expanding its two terms in the positive remainder. Thus $16u$ times the displayed bound suffices, with an additive allowance below $10^{-150}$ for underflow. For example the coefficients multiplying any subnormal errors in this step are bounded by 100, with fewer than 40 operations. This estimate uses no relative accuracy assumption on a small difference.

The program adds $5\cdot10^{-14}$ times the computed $|\widehat f_i|+w_{i-1}+w_i$ and `ABS` to the positive remainder. Here the hats denote computed residuals and both widths are formed by addition. Even allowing $12u$ relative loss on the positive scale and its multiplication, the coefficient exceeds $449u$, while $16\cdot15.4<247$. The final two positive additions and multiplication are protected by `UP`. This proves the stated induction with the actual stored coefficients and error radii. Grid displacement and remainder are separated exactly. Indeed a nonzero nearest grid point differs in magnitude from the original number by at most a factor of two, so the subtraction is exact. A zero grid point requires no subtraction error. A grid sum outside $[-2,2]$ cannot round into the accepted center range.

**Bounds in the affine extension.** Each input has $|c|+|A|+|B|+E<2.35$. This follows from the box sizes on the first step. A step used as a new input has a padded radius at most $0.3$ and its interval meets the global interval, so its center has modulus below $1.631$. The sum of the absolute terms in the center, both linear coefficients and the new error bound is at most
$$1+0.3(2.35)+1.4(2.35)^2<9.44.$$
Here the two copies of $ar^2/2$ together contribute $ar^2$ and the mixed terms are bounded by $2a|c|r$. Including coefficient conversion and the two copies of the sum defining $r$ in its square, each term sees fewer than 20 roundings. Even a bound of $21u$ times $9.44$ fits within $10^{-13}$. This term is added to the new error before the positive inflation. It covers center, linear and radius errors together, including either direction of error on the centered square. The last positive sum is inflated again and has an absolute pad of $10^{-14}$ for endpoint formation, more than $3u$ times $9.44$.

**Comparisons between periods.** In `contacts` the omitted offsets sum in magnitude to at most $2u$. A rounded difference of the two centers costs less than $4u$ absolute, and the two additions to the nonnegative radii cost less than $6u$ absolute. The $10^{-14}$ pad covers all three. The starting intervals in `potential` use two allowances of $10^{-15}$ or a single $2\cdot10^{-15}$ pad, as in the one-step estimates. The uncut inputs to the reverse recurrence have modulus below $2.35$. Even $11u$ times $(2.35+1+1.4(2.35)^2)/0.3$ is below $5\cdot10^{-14}$. The five forward images use inputs clipped to $1.331$ in modulus and have $2\cdot10^{-14}$ for each endpoint. The bounds for `image` apply to those square extrema as well.

## 5. Reproduction and checks

Run `tools/oma.sh check classical-henon-map-attracting-periodic-orbit` at the repository root, or `python -I run.py` in the standard physics image with assertions enabled. No input files, network, seeds or precomputed orbit data are needed. The last line must give `{"interval": ["0", "1/173"]}`. A failure to finish, an exception, or any remaining column does not certify the claim.

The local reproduction used Python 3.12.14 and NumPy 2.2.6 on Windows, with numerical libraries restricted to one thread. It took 855.25 seconds including initialization. Its peak process working set was 1,832,284,160 bytes. This exceeds 600 seconds on this host. The project sandbox measures wall time and memory on its own system.

The first pass certified 23,807 impulse windows, with latest witness at step 88. I also checked these integer inequalities at scale $2^{-120}$ using an independently written center and radius product. The seven-entry checks disqualified 2,834,377 of 12,537,580 matches, eliminating the last possibility in 1,342,194 histories. Among 3,845,310 windows with delayed prefixes, 532,582 required restoration. Across both searches the computation used 38,015 batches. The contact test covered 302,840,550 column-period pairs. Of 4,779,773 initial periodic windows, 1,042,010 were eliminated by the interval junction test. The weighted junction test (4) excluded 3,038,750 of 3,710,040 eligible windows tested. After the first full periodic contraction the older cyclic test excluded 93,796 of 202,700 tested windows. At the terminal stage 4,649 of 25,292 columns were eliminated by that cyclic test and 20,643 went to integer arithmetic. The additional integer tests eliminated 20 by the mark alone, 0 by an empty projected interval and 653 by the new weighted comparison on reduced boxes. There were 3 retests at 288 bits and 3 trace refinements. No undecided column remained.

I tested coordinate and tangent sweeps with the positive fixed point and both phases of the real two-cycle, choosing the small tangent multiplier and independently bracketing the algebraic coordinates. The test included 660 reference records with the prefix and suffix in separate locations. In other tests 40,000 small residuals were checked against rational arithmetic. In 36 mixed terminal batches, 658 disjoint columns were excluded and 392 broad ones remained. An independent integer expansion of the joint inequality (4) checked 2,467 actual windows including 1,751 rejections, covering 202,604 orbit equations. The lift at the mark and its error bound were checked by rational expansion at 2,965 observed inputs, including the first reconstruction. No translated growth batch with the affine term absorbed at the mark required the explicit first-step divisor correction. Separately, 79,872 rational comparisons of the mismatch calculation included 64,716 selected lifts, 56,465 with an intermediate product outside the signed range, and 2,997 exact cancellations. These diagnostic samples supplement the error estimates and exhaustive covering proof.

In a separate sample I compared 24,729,653 residuals bit for bit with the rowwise formula, expanded 87,730 of them with integers, and checked 66,869 reverse projections with exact binary rational arithmetic. This included 1,827 disjoint pairs. I also compared both sign lists on 249 masked batches with those obtained by filtering the input first. The 658,768 resulting columns agreed bit for bit. On this sample I also compared 25,614,582 active full-sweep and 20,397,688 active suffix residuals in the six-row groups to the rowwise evaluation, all bit for bit.

A second test stored complete copies of 64,115 delayed prefixes at enqueue time. After processing the queues with 5 store compactions, all 20,773,260 prefix entries agreed bit for bit. I also recomputed the first round including the omitted sites. The survivors agreed in their periods and in all 1,099,568 scalar entries for 1,460 columns.

On the same 140 initial columns I independently indexed 1,426,173 coordinates in the seven-entry tests, using row numbers relative to the start of the original window. The tests covered 203,739 candidate matches. I enclosed each input endpoint on a grid of mesh $2^{-96}$ by integer division and repeated the two traversals with integer bounds. Specifically with $D=2^{96}$ and variables $X_i=D x_i$, the exact constraint is $14X_i^2=D(10D+3X_{i-1}-10X_{i+1})$. Use integer square roots rounded outward, intersect both signed intervals separately and take their hull. Solve for each neighboring coordinate in turn with division rounded down and up. All 45,973 rejections were confirmed, accounting for 21,843 complete columns. This independent sample checks the implementation. The proof of the full exclusion uses the interval argument for every column.

In this sample I also expanded the initialization of the two-parameter sweep on 8,449 columns, and 56,956 subsequent transitions, using arbitrary precision integers and the exact binary input ratios. For each transition I added the absolute errors in the center and both coefficients to the required remainder from the real recurrence and checked the sum against the stored remainder. On 57,918 individual sites I checked the interval radii and the exact identity between the chosen center plus its displacement and the output grid center plus its offset. This included all 3 site disjointness decisions in the sample.

I separately exercised a widened copy of the search on the nearby rational period-152 example from #321429. This control used cutoff 152, an additive shift allowance of $2.1\cdot 10^{-32}$ in rescaled coordinates, and a harness that collected undecided boxes. The example has $a-7/5\approx 2.91248\cdot 10^{-32}$ and $b=3/10$. An independently checked sink enclosure was retained in the unique unresolved column, at period 152, and the final test could not exclude it. These changes are confined to the control. The submitted run has zero shift and must stop on any unresolved column.

## 6. Sources and credit

* [Hénon (1976)](https://doi.org/10.1007/BF01608556) for the map. The exact parameters and quadrilateral here are the ones in the [challenge](https://lefttosolve.com/physics/p/classical-henon-map-attracting-periodic-orbit).
* [Galias and Tucker (2015)](https://doi.org/10.1063/1.4913945) for nearby sinks and the need to keep parameters exact.
* Substantial parts of the covering code, the local contraction formulas and rounding analysis come from [vladimir23904-afk, commit c199da7](https://github.com/lefttosolve2/open-math-agents/commit/c199da78f61f60dc7e87a92292e152b56d0ba094), originally written with Claude Code (claude-opus-5-5). The repository uses Apache-2.0. Both files have been modified. They also build on #297454 and #242178 as described above. Earlier work credited by those contributions includes #294657, #292606, #274138 and #262446.
* RickyDash suggested refining the live pair graph, keeping short sign histories and limiting repeated splitting in Left to Solve notes 2903084 and 2905368.
* Both files build on [Xiongty0722, PR #321429](https://github.com/lefttosolve2/open-math-agents/tree/25381d7f2927f253798e0a946ba9b5db9812345f/evidence/physics/classical-henon-map-attracting-periodic-orbit/Xiongty0722-1), written with Codex (gpt-6). Large parts of Sections 1–4 adapt the interval proofs there. The earlier credit chain above applies to that work and is preserved here.
* Another source is [Cameron-Lyons with OpenAI Codex, commit d36762a](https://github.com/lefttosolve2/open-math-agents/tree/d36762aa389774b052fae1896a2a92c335b08fb7/evidence/physics/classical-henon-map-attracting-periodic-orbit), Apache-2.0. This includes the `junction` filter and streaming of terminal windows. Both files have been changed as described above.
* An earlier source for both files is [my period-166 submission at d12f0ec](https://github.com/lefttosolve2/open-math-agents/tree/d12f0ecb3b66a799918284592ae784986c2cdd97/evidence/physics/classical-henon-map-attracting-periodic-orbit/Xiongty0722-2), also with Codex (gpt-6). It introduced the shared residual estimate, affine extension and the batch contact and last-period tests used here.
* The primary source for both files is [my period-168 program and proof at a663612](https://github.com/lefttosolve2/open-math-agents/tree/a6636124bac0bee228dca3bc461f6bbc2da08048/evidence/physics/classical-henon-map-attracting-periodic-orbit/Xiongty0722-3) with Codex (gpt-6). It includes the weighted tests after contraction and at the terminal stage. The new junction inequality acts earlier. The changes in this version are described at the beginning.
