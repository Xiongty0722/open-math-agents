# A finite exclusion for the classical Hénon map

For $a=7/5$ and $b=3/10$, every real periodic point of period $p\le N=166$ has $\rho(DH^p)>1$. In particular there is no attracting cycle of least period at most 166 in Hénon's quadrilateral $Q$. This gives

$$0\le 1/p^*\le 1/167.$$

The endpoint 0 allows $p^*=\infty$. Existence at longer periods remains open. The proof concerns only the specified rational parameters.

## Changes and scope

Xiongty0722 with Codex (gpt-6). This modifies both the code and the proof in [Cameron-Lyons #332113](https://github.com/lefttosolve2/open-math-agents/pull/332113), which used a two-sided test at a periodic join to reach 164. That version in turn adapted my [#321429](https://github.com/lefttosolve2/open-math-agents/pull/321429). Section 4 below separates the error budgets for a rounded slope, a divisor and a reconstructed residual. I use these bounds to reduce overestimation, transfer suitably small boxes to integer arithmetic from round 4, change the depth and availability conditions for completion and increase the period limit. I bound a divisor error using its stored value together with the old slope, and use six local rows in each direction of the new-site relaxation. The finer support graph runs through mesh 8192. The proof uses only the map at the specified rational parameters. The nearby example in the diagnostics is a separate test.

The first revision of this contribution timed out in the project sandbox. The revision here keeps all periods and the same error budgets. It evaluates some necessary conditions on fewer rows, retains inherited tangent bounds there, and simplifies long forward sweeps using an outward enclosure of the affine terms. It also handles a single overlap directly in the first completion round and shortens the integer weights. All program paths must still exhaust the queue and leave no undecided terminal column.

## 1. Marking a candidate

Write $a=7/5$, $b=3/10$. The formulas retain an additive shift $\epsilon$ and bounds $S_0,S$ on its absolute value, with **all three zero** throughout this computation. Thus $H_\epsilon(x,y)=(1+\epsilon+y-a x^2,bx)$ is exactly the classical map.

Write $x_{i+1}=1+\epsilon+b x_{i-1}-a x_i^2$, so $y_i=b x_{i-1}$. A tangent satisfies $u_{i+1}=b u_{i-1}-2a x_i u_i$. Set $\gamma=1$ and $\kappa=913/500$.

Suppose a periodic orbit has both multipliers of modulus at most $\gamma^p$. Choose one of largest modulus $\lambda$ and put $r=|\lambda|^{1/p}$. Since $|\det DH^p|=b^p$, we have $\sqrt b\le r\le\gamma$. Transport its nonzero eigenvector in both time directions and let $v_i$ be the first component. Then $v_{i+p}=\lambda v_i$, $|v_i|r^{-i}$ is periodic, and some $v_i$ is nonzero. Shift to a maximizing phase, called the mark. The real solution $u_i=\operatorname{Re}(v_i/v_0)$ has

$$u_0=1,\qquad |u_j|\le\gamma^j,\qquad |u_{-j}|\le\kappa^j\quad(j\ge 0).$$

This also covers a complex conjugate pair. The program checks $b\kappa^2\ge1$ and rounds each power upward by checking its exact binary numerator and denominator against the two integer powers. At the mark,

$$|x_0|\le (b/r+r)/(2a)\le (b/\gamma+\gamma)/(2a)=d\le\texttt{X0},$$

since the complex components obey $|v_{-1}/v_0|\le1/r$ and $|v_1/v_0|\le r$, and $b/r+r$ is nondecreasing from $\sqrt b$ onwards. The rational $d$ is checked in `plane_certificate`.

The use of a marked phase builds on laurilehtinen, #242178.

### Entering the quadrilateral

Here is a specialization of the plane argument of rongou in #297454. If $m=\max|x_i|$ on a cycle, then $a m^2\le1+S_0+(1+b)m$. The quadratic difference is positive and increasing from $M=1.43$ onwards. Thus $m<M$. Write $x=x_0$ and $w=x_{-1}$. We have $w\ge-M$. If $w>0.93$, then

$$a x_{-2}^2=1+\epsilon+b x_{-3}-w < 1+S_0+bM-0.93 < a(3/5)^2.$$

Hence $a w^2=1+\epsilon+b x_{-2}-x\le 1.18+S_0-x$. Using $(w-q)^2\ge0$ at $q=19/20$ yields $w\le (q^2+(1.18+S_0-x)/a)/(2q)$. Thus at each $|x|\le d$, the marked $y=bw$ lies between $-bM$ and one of the two affine upper bounds $0.93b$ and $b(q^2+(1.18+S_0-x)/a)/(2q)$.

For each of those three graphs, each clockwise edge cross product evaluated at the image under $H_0$ is a rational quadratic in $x$. Changing the first component by $\epsilon$ increases the cross product by at most $|\Delta y|S_0$ for an edge of vertical increment $\Delta y$. This bound is included. The code tests the maximum at the endpoints and at the vertex when concave with an interior vertex. All maxima are strictly negative. The same check on the four edges of $Q$ proves forward invariance. In both arguments linearity of each cross product in the input $y$ covers the entire vertical interval between the graphs. The marked point maps into $Q$, hence the entire cycle lies in $Q$ by periodicity. This argument also checks that the global bound $|x|\le1.33$ is adequate for the search.

## 2. Keeping a cover

Each column stores a window of sites about the mark. At each site its boxes mean $x_i=C_i+V_i+y_i$ with $|y_i|\le R_i$ and $|u_i|\le U_i$. Here $y_i$ in the error formulas denotes the local displacement, distinct from the second coordinate $b x_{i-1}$ of the map. The initial window has $x_0$ bounded as above, $x_{\pm1}$ bounded by the global interval, and the power bounds on $u$. The invariant is coverage of every still possible marked orbit and its tangent.

The search grows one site backwards by solving $x_{i-1}=(x_{i+1}-1-\epsilon+a x_i^2)/b$ and taking both signs of the resulting interval, and grows forwards by interval images. The `children` and `image` routines use a centered square. For $x=c\pm r$ the square belongs to $c^2+r^2/2\pm(2|c|r+r^2/2)$. The routine `relax` intersects the boxes implied by the recurrence in all three directions and the four half-planes for $Q$. A lower bound on the absolute value of a coordinate can leave two intervals. The routine discards a sign only when the current interval misses it. The initial grouping `hull` covers a union by its coordinate hull. Every split covers the old interval, with a common endpoint, up to clipping by a known global bound. Where to split is a heuristic. Empty intersections imply a contradiction.

Children share their parent's stored future. In growth queue entries, row 8 of the auxiliary array stores the exact integer address of the first future site. The stride of the store is fixed. Only prefixes up to the stored lengths are read. Before writing results the program reserves a free block. It releases a block when no entry refers to it. Between batches `compact` can collect live prefixes from sparsely used blocks. It compares the queued references with independent block counts, copies all four arrays and lengths into disjoint free blocks, redirects every occurrence of each address by one common table, and checks the mapping before recycling old blocks. Entries in periodic completion hold their own full windows. Their data do not refer to that store. The program also checks that all blocks are returned at the end.

Each batch consumes the oldest prefix of its queue for a given key. Whole pieces are passed through until the last needed piece, which can be cut at a column boundary. Its unused tail stays ahead of the remaining pieces of the same key. This is equivalent to concatenating the queue and then slicing. Adjacent slices share no entries. Each live column therefore appears once, even when repeated values in row 8 refer to a shared future. Contiguous copies in the past phase only change the memory layout.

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

For $22\le m_{\rm past}\le 40$, where $m_{\rm past}$ is the zero-based mark index passed to `past`, the test using a **lower** tangent bound is made only at the six rows nearest the mark. Its recurrence starts at the mark, so these six tests have their full inputs. The upper-bound sweep still visits every row. At these lengths the auxiliary estimate of the mark's share in a radius uses up to ten rows, and several split choices use only indices through 16. These estimates select splits only. They never supply an exclusion or an interval radius.

**Future slopes.** From the last site towards the mark, carry $|u_{i+1}-q_iu_i|\le\tau_i$, starting with $q=0$, $\tau=U$. With $B_i=2aX_i+q_i$ and any number $q_{i-1}$, $\rho_i=b-B_iq_{i-1}$,

$$|u_i-q_{i-1}u_{i-1}|\le\frac{|\rho_i|U_{i-1}+2aR_iU_i+\tau_i}{|B_i|}.$$

The program takes $q_{i-1}=b/B_i$, with the divisor optionally enlarged in modulus to at most $0.05$ when the original divisor is small. In the latter case the program carries a residual. It can always use the triangle bound $U_i+|q_{i-1}|U_{i-1}$. At a divisor of modulus at most $10^{-300}$ it uses this bound alone.

**Tangency.** At the mark $u_0=1$, and the two relations for $u_{\mp1}$ in $u_1=bu_{-1}-2ax_0u_0$ give

$$2av_0=bq^{\rm past}-2aC_0-q^{\rm fut}\pm(bt+\tau).$$

This determines $x_0$ to the precision with which the two directions are known. It is the reason why a column is thin.

**Forward phase** (`future`). Put $\delta_i=v_{i+1}-q_iv_i$. From (1),

$$\delta_i=f_i+aV_i^2+\rho_iv_{i-1}-B_i\delta_{i-1}-ay_i^2 \tag{2}$$

with $v_i=q_{i-1}v_{i-1}+\delta_{i-1}$. Let $x_0$ be written with a coordinate $|z|\le s$ in the interval of the mark. The program carries $v_i=p+kz\pm r$ and $\delta_i=d+gz\pm h$ and in (2) expands $y_i=(p-V_i)+kz\pm r$. The code stores the negative of the coefficient $g$ in `g`. The term $2a(p-V_i)kz$ stays linear, and the rest of the square lies in $[0,a(|k|s+r)^2]$ after the terms with $(p-V_i)^2$ and $(p-V_i)r$ are taken out. The slope choices are useful for preserving a small radius. Their accuracy as estimates of a contracting direction is not an assumption. A forward upper bound on $|u_i|$ is obtained separately from $|q_{i-1}|U_{i-1}+\tau_{i-1}$, with outward padding. The routine retains the smaller of this and the old upper bound. An orbit interval missing the previous box excludes the column. If the linear form becomes too wide or its center moves too far, the routine can replace the form by the old box, take $k=0$ and bound $|\delta_{i-1}|$ by the triangle inequality.

**Shortening a growth sweep.** Suppose the growth column has at least 28 rows through the mark. If it extends to site 65 or later, `future` still calculates the stored orbital slopes backwards, with the original divisor safeguards. From site 65 onward the new upper tangent bounds simply copy the old ones. When reaching that site the program takes

$$\tau_{64}=U_{65}+|q_{64}|U_{64}$$

with outward padding. This follows directly by the triangle inequality, even in a column ending exactly there, for which $q_{64}=0$. The usual recurrence works from here down to the mark. Shorter columns in the same batch still start at their own last site.

In a growth column with at least 29 rows through the mark, after completing the step $j=48$ the code can continue without the shared affine variable. At this point the form for $v_j$ is $p_j+k_j z\pm r_j$ and the newly obtained one for $\delta_j$ is $d_j+g_j z\pm h_j$. Replace the corresponding radii by

$$r_j+|k_j|s,\qquad h_j+|g_j|s$$

rounded outwards and set both linear coefficients to zero. Each new interval contains every value of the old form because $|z|\le s$. In particular the previous radius used in a subsequent residual correction includes the absorbed term. Equation (2) and its error bounds now use zero linear terms. If an old box is restored the same triangle bound remains valid. Both shortcuts are confined to growth sweeps. The periodic completion still uses the full tangent and affine recurrences.

## 3. How periods are exhausted

Let $m$ be the number of rows through the mark in a growth column, $t$ the number after it and $L=m+t$. Row zero is the oldest site. A column with last tested period $q$ normally tests the integers from $q+1$ through $L-8$. It can grow a little past $N+1$ in the last forward extension. At $L\ge N+1$, or when $m\ge41$ and $L\ge N$, all still untested periods through $N$ are processed. The early rule prevents repeated splitting of difficult columns. In particular, every tested period has at least one whole copy present before padding.

For a given $p$, `meets` checks the first eight row pairs with indices $i$ and $i+p$ whenever present. For short overlaps with $p\ge m+2$ and $p\le L<p+6$, `seam` starts from rows $p-2,p-1$ and uses the map to generate enclosures for rows $p,\ldots,p+7$. At each step it intersects with row $i$ and with row $p+i$ if present. In detail, given intervals $[l_0,h_0],[l_1,h_1]$, the next interval before intersection is

$$[1-S_0+b l_0-a\max(l_1^2,h_1^2),\,1+S_0+b h_0-a\max(0,l_1,-h_1)^2].$$

All intersections are necessary for a periodic sequence. With exactly $p$ sites there are no repeated coordinates yet, but the seam can still close the last two sites onto the first. Each surviving pair of column and period goes to its own periodic completion. The growth branch remembers the largest period tested and continues for larger periods only. The limit is reached on every live branch of a completed search.

The comparison loop can omit testing the presence of a site when the length is guaranteed by the scheduling rule. At $m<41$, all tested columns satisfy $L-p\ge\min(8,N+1-p)$. At $m\ge41$ the common bound is $\min(8,N-p)$. The first inequality follows because a nonterminal column tests only through $L-8$ and a terminal one has at least $N+1$ sites. The second also allows the early terminal rule.

### A necessary test before periodic completion

The `junction` step runs once for each candidate submitted to the periodic table, in batches of possibly different periods. Number the rows of the padded input column from zero. A padded row is just a global bound at its corresponding integer time. For $d=-6,\ldots,14$, initialize $J_d=[-\texttt{XB},\texttt{XB}]$. Intersect with the orbit boxes at rows $d$ and $d+p$, each only if the row exists. Both rows represent exactly the same coordinate on a prospective periodic orbit. Clipping an array index for a masked-out read has no effect on the intersections. For negative $d$ one can have just a representative from the other end of the period. A missing value imposes no restriction. With at most seven initial padding rows, the window includes at least the first eight original past sites.

For every interior $d$ from left to right and then in reverse, apply `sweep` to $J_{d-1},J_d,J_{d+1}$. Each update follows from $a x_d^2=1+b x_{d-1}-x_{d+1}$, the signs still possible for $x_d$, and membership in $Q$. In particular, when $|x_d|$ must be at least $l$, a sign can be dropped only if the current interval misses that arm. This reasoning also covers coincident residues in small periods. The filter never requires the lifted tangent coordinates to repeat. On survival the **original** column passes unchanged to the general or single-overlap completion routine. No precision, sign or uniqueness assumption about a fixed point of the interval sweeps is needed. On rejection a necessary intersection was empty. The two-sided sweep can thus save a much longer periodic contraction.

The endpoint computation uses the same $2\cdot10^{-15}$ outward pad as `tile`. The passes are ordinary `sweep` calls on clipped boxes, so the error estimates of Section 4 apply at each row. In particular we use the recurrence in both directions, including the division by $b$ to enclose the previous site.

Before the join test, `pad` adds globally valid boxes on each side for batching. In this paragraph $L$ includes padding. The routine `tile` makes a table indexed by residue modulo $p$. It starts with the global interval in every slot, including any missing site. Taking the oldest site as slot zero, the first $\min(L,\min_j p_j)$ rows visit distinct slots in every column. The code handles them in bulk, with exactly the same intersection against the initial global interval, then processes later rows individually. In `tile` the argument $m$ denotes the zero-based row index of the mark after padding. To reconstruct the window, site $i$ relative to the mark uses slot $(m+i)\bmod p$. Copies of one coordinate are intersected, with the narrowest old box retained if preferable. A new, longer window is read from this table. Tangents are bounded on the lifted sequence about the same mark. They are never identified modulo $p$. The first three rounds add 6, 12 and 24 past sites. Rounds four through six use $[-N-32,N]$, then subsequent rounds use $[-2N,N]$. All rounds use the same grid $2^{-52}$. Within the first round, the code performs the contraction without a refinement split. A column that cannot be eliminated goes to the second round in its entirety. Later rounds use the same contraction and splitting rules as before. Splitting preserves both children. Only a failed necessary condition discards a branch. From the end of round 4 onward, columns with every radius in the last past period at most $10^{-9}$ enter the final tests. At round 60 even the wider survivors have to go to the final tests.

**A single overlap.** The first call can use `short_tile` if all $p$ in the batch satisfy $p\le L$ and $L+6\le 2p$. Here $L$ includes the padding already present. Label the original rows $0,\ldots,L-1$. Only rows $i=0,\ldots,L-p-1$ have a second occurrence $i+p$ in that range. They are disjoint pairs. The six new rows, labelled $-6,\ldots,-1$, copy rows $p-6,\ldots,p-1$, which have no other copies in the original window by $L+6\le 2p$. For each original pair we form the padded intersection with the global interval and apply the empty-intersection test. Both rows use the same containing box, either the smaller input box or a padded box around the intersection. Unpaired original rows retain their boxes. Omitting clipping there can only retain additional possibilities. Masked array loads for other columns do not select or remove any row. The global power bounds are used for the new past tangents. Existing rows keep their original tangent bounds with the future additionally capped by one. No tangent is copied using periodicity.

### Streaming the final checks

The growth store is capped at 56 blocks. It compacts when at least 40 blocks are referenced. The separate queues for periodic tests retain full windows. In particular, an emitted terminal column contains $[-N-32,N]$, which suffices to read an anchor for every residue in every period under consideration. Keeping the entire collection of terminal columns until the end can exceed the memory allowance. Here each terminal batch goes straight to the integer tests described below. Any unresolved member halts the program without a result. No earlier or later batch participates in its proof. The computation checks both that this list is empty and that all live store references have been accounted for. Streaming affects the order of the tests and storage, preserving all interval comparisons.

Both tangent power tables extend through index 400. The program checks the bounds against exact rational powers. The growth extension never writes sites past the store capacity. In completion the generated past length is at most $2N$ for the final rounds, and the arrays bound all actual padded windows in this run. All powers used for future coordinates equal one. The looser global future padding $2^{60}$ is harmless.

### Integer projection

The preliminary pass `compressed` subtracts a common anchor per residue, chosen from the centers at phases 0 through $p-1$. It bounds $C-C_{\mathrm{anchor}}+V\pm R$ using `nextafter` to round the difference, sum and final endpoint outwards, then intersects every copy by taking the maximum lower and minimum upper bounds. Empty intersections exclude the column. The anchor is exactly on the dyadic grid. In `recovered` the scale is $K=2^{144}$. Scaling a finite endpoint up by this power of two is exact in the range used. Take floors and ceilings of scaled offsets before adding the anchor in integer arithmetic. Use the projection below once on these bounds. Failure to exclude a column sends its original uncompressed arrays to the second pass.

In `integer_box` let $K=2^{288}$. For each residue combine all copies of its coordinate. Given a box $C,V,R$, $KC$ is an integer, and lower and upper integer bounds for $Kx$ are

$$KC+\lfloor KV\rfloor-\lceil KR\rceil,\qquad KC+\lceil KV\rceil+\lceil KR\rceil.$$

Floors and ceilings use the exact integer ratios of the three binary64 numbers. Intersect these enclosures. Write $Kx_i=c_i+e_i$, $|e_i|\le r_i$, with $c_i$ the lower integer midpoint and $r_i$ the distance to the upper endpoint. The errors $e_i$ are real. The rest of the test uses integer arithmetic.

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

**Sizes.** A box computed by `past` or `future` is accepted only with radius at most $0.5(1+10^{-14})$. If then $|C_i|>1.835$, the box has no point with $|x|\le1.33$, and the column is removed. A thin split can move this center by less than $10^{-6}$. Other new boxes come from clipping to $|x|\le1.33$. Hence always $|X_i|<1.84$ and $2a|X_i|<5.152$. A centre is rounded to a grid and the rest is kept exactly in $V_i$. Both grid names in the program refer to $2^{-52}$ throughout, so $|V_i|\le2^{-53}<1.2\cdot10^{-16}$, the stored allowance for the offset. A sum of a center and a grid point below 2 in total modulus is exact.

**Residual.** Put $f_i^0=1+bC_{i-1}-aC_i^2-C_{i+1}$, $z_i=2^{52}C_i$, and
$$
 N=2^{104}(10 f_i^0)=10\cdot2^{104}+(3z_{i-1}-10z_{i+1})2^{52}-14z_i^2 .
$$
Here $N$ is local notation. The centers in this calculation have modulus below 2. The array conversion of $z_i$ to a signed 64-bit integer is exact. NumPy fixed-width integer array products and differences wrap modulo $2^{64}$. Thus `bits` is the signed representative of the low 64 bits of $N$. Write $h=2^{-64}$ times that representative and $y=N/2^{64}$. Then $y-h$ is an integer and $|h|\le1/2$.

The ordinary floating evaluation of $y=2^{40}(10+3C_{i-1}-10C_{i+1}-14C_i^2)$ has error at most $4.00001u\cdot92\cdot2^{40}<0.05$, since each term passes through at most four rounded operations and the total absolute input is bounded by $10+6+20+56$. The exact power of two introduces no error. Converting the signed residue to binary64 and scaling gives a value within $u|h|$ of $h$. Subtracting it from the ordinary evaluation adds at most $u(92\cdot2^{40}+1)$ to the error. Thus rounding this difference to the nearest integer recovers $y-h$ exactly, well below $2^{53}$ in magnitude. If this integer vanishes the conversion error is at most $u|y|$. Otherwise $|y|\ge1/2$ and $u|h|\le u|y|$ as well. Adding the converted residue back and dividing by $10\cdot2^{40}$ gives an error below $4u|f_i^0|$ for nonzero $f_i^0$ and zero error at zero. No small nonzero result here approaches underflow.

**Exact parameters.** The shift is identically zero. The base allowance `ABS` is the stored value of $10^{-34}$, a positive absolute pad in addition to the relative terms. The names referring to shifts are retained to ease comparison with the source. Every application below is to the unshifted rational map.

**Error budgets for the two directional sweeps.** In this section $q$ is always the actual stored number. Its discrepancy from a quotient is paid for at the step that forms it. We use $u=2^{-53}$. In particular $5\cdot10^{-16}>4.50u$, $3.8\cdot10^{-16}>3.42u$, $2\cdot10^{-16}>1.80u$, $10^{-15}>9u$, $6\cdot10^{-16}>5.40u$, $1.4\cdot10^{-16}>1.26u$, $8\cdot10^{-17}>0.72u$ and $1.35\cdot10^{-15}>12.15u$. These inequalities hold for the stored constants too. In the estimates below a product of up to $n\le 40$ separate factors $1+\delta$ or $1/(1+\delta)$ with $|\delta|\le u$ costs at most $(n+0.001)u$ in relative error. This follows from $(1-u)^{-n}$, and applies term by term through sums even with cancellation. The small slack between the displayed upper bounds and the budgets covers rounding when evaluating a budget. Nonnegative contributions passed through up to 40 operations in a radius are covered by `UP`, including the final addition of other errors. Gradual underflow costs at most $2^{-1074}$ per elementary operation in addition to this model. Within one step the divisors in the past are clamped at $10^{-9}$, and every future slope has magnitude at most $3.1\cdot10^{11}$ because the divisor used for it is at least $10^{-12}$. When forming the future tangent radius a smaller divisor can occur, but the positive slope-error budget is added **before** dividing. The initialized and updated live tangent bounds are at least the stored floor $10^{-150}$, using the old bound or a bound containing that floor. Thus this numerator contains a term larger than $10^{-167}$ before division. Any underflow error in forming the divisor error term, even multiplied by a future tangent bound as large as $2^{60}$, is negligible relative to one unit on this lower bound. For the division itself and the alternative triangle bound there is the absolute pad `TINY`. The past pass can use larger input bounds on $|u_i|$. They are below $10^{105}$ since $(913/500)^{400}<4\cdot10^{104}$, and its inverse divisor is below $1.01\cdot10^9$. Even $100\cdot2^{-1074}\cdot10^{105}\cdot10^{10}<10^{-205}$ fits the absolute tangent floor after a past step. The orbital residual has the much larger pad `ABS`.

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
Hence $8\cdot10^{-17}U_{i-1}$ suffices. In a batch with clamping, the program uses the computed residual $\widehat\rho_i$ plus $1.4\cdot10^{-16}$. The product $\widehat B_i q_{i-1}$ is nonnegative and at most $b(1+3u)$. Thus even counting two roundings on each of the two terms in the subtraction, including the constant, formation of this residual costs less than $1.21u$ absolute. A universally valid second bound is the sum of the magnitudes estimated from the old boxes. At the mark the sum $B_0=bq^{\rm past}-2aC_0-q^{\rm fut}$ has at most four roundings per term. The pad `eB` is more than 4.5 units of the corresponding absolute terms, doubled for the next use in the forward phase. Division by $2a$ and conversion to midpoint and radius are covered by `ETA`$(|lo|+|hi|)$. The mark residual, linear term and slope are evaluated with at most ten roundings per term, including the first reconstruction of $p,k$ at site one. The term in $\tfrac12 a s^2$ is also carried as a positive radius and inflated.

**Forward phase.** Here are details of a bound for the forward recurrence. It uses the old boxes, even if a new narrower box is about to be stored. Set $w_i=|k_i|s+r_i$, $Q_i=|V_i|+R_i+w_i$, $D=Q_i+|q_{i-1}|Q_{i-1}$, $L=5.16+|q_i|$. For a surviving column, $|p_i-V_i|\le R_i+w_i$, up to the comparison pad. When the form gets wide the program falls back to the old box, with $p_i=V_i,k_i=0$. Otherwise $w_i\le1$ and $|p_i-V_i|<2.35$. In particular $D$ bounds $|v_i|$, $|p_i|$, $|k_i|s$, and the absolute center and scaled linear coefficient of $\delta_{i-1}$, allowing a relative $2\cdot10^{-13}$ for the tests and preceding multiply-adds. This slack is included in the ceilings below. For the fallback the last two coefficients are zero and the triangle bound is used.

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

The residual $\widehat F=\operatorname{fl}(\widehat f_i^0+\operatorname{fl}(aV_i^2))$ has a separate term. Besides its reconstruction there is one sum with the offset correction, up to three additions in (2), and one addition when forming $p_{i+1}$. The overall error is bounded by $9.02u|\widehat F|+10^{-45}$, using $aV_i^2<2.1\cdot10^{-32}$, even if that correction nearly cancels the residual. The program uses $1.35\cdot10^{-15}|\widehat F|$ and `ABS`. Updated forward tangent bounds and orbital radii are inflated. The comparison with an old box allows 90 units on the sum of the radii.

**Outward enclosures at the two cutoffs.** The tangent restart and each radius after absorbing a linear term are of the form $a+|b|c$ for stored nonnegative bounds $a,c$. The code inflates each computed sum by `UP` and adds `TINY`. Products, additions and inflation involve fewer than 40 roundings of nonnegative terms. The margins above cover these operations, including the stored sum used for the orbital radius. The new radius feeds the subsequent step, even when the batch loses some columns at the cutoff. Skipping an upper-bound update returns an already valid enclosure. The direct overlap computation uses the same endpoint pads and `box` operation as the general routine.

**One-step bounds.** At a live input $|C+V|<1.84$, $R<1.34$ and $|C+V|+R<2.34$. Indeed a recomputed narrow radius is at most $0.5$ with the center test above. A larger-radius box is made from clipped global endpoints. Even through a thin split the sum changes only by rounding. A live center on the grid plus another grid displacement of total modulus below two is exact. For endpoint formation $C+V\pm R$ the error is below $6u$ in absolute value, including a possible rounding of the enlarged radius in `split`. The pad $10^{-15}$ covers this, or $2\cdot10^{-15}$ in `tile` and `junction`. When forming a box from endpoints its radius is measured from the **rounded** center and inflated. In the direct overlap test the center difference and the final addition of the offset difference cost less than $8u$ absolute. The nonnegative radius sum is inflated separately.

For `image`, summing absolute terms using the centered-square formula costs at most $1+0.3(2.34)+1.4(2.34)^2<9.4$ in magnitude. Each term sees at most ten roundings, including the evaluation of its center and the last padding operation. Even $11u$ times this bound fits $2\cdot10^{-14}$. In `children` one can use $(2.34+1+1.4(2.34)^2)/0.3<36.8$ after division, with the same factor $11u$, covered by $5\cdot10^{-14}$. Here the pre-enlargement of the radius of the middle site by $10^{-15}$ absorbs its center rounding. These coarse bounds allow that enlargement as well.

For `sweep` all inputs after clipping have modulus below $1.331$ on a viable branch. Forming $1+b x_{i-1}-x_{i+1}$ costs below $12u$ absolute, well inside the $10^{-14}$ pad. After padding, monotonicity allows taking the positive part, dividing by $a$ and taking square roots. The latter two operations including the coefficient and the endpoint padding cost below $6u$ absolute since the square roots are below $1.41$. The allowance there is $10^{-15}$. For the other recurrence updates use a sum of term magnitudes below $4.82$, divided by $0.3$ for the backward update. Eight units times these bounds suffice including coefficients and final rounding, within $10^{-14}$ and $2\cdot10^{-14}$ respectively. For the four edge tests the largest such sum is less than $32$ for an update dividing by $b$, less than $2$ for the others. Twelve units times those bounds fit $10^{-13}$ and $10^{-14}$. An interval made empty by a new endpoint cannot become viable by another intersection. Minima and maxima are exact.

For the added seam pass, an input centre and a radius are each bounded by 2 in absolute value in a live column. Forming $C+V\pm R$ has absolute error below $7u$ before a $2\cdot10^{-15}$ pad. The clipped inputs of each recurrence step have modulus at most $1.33+10^{-15}$. In computing either endpoint the linear term has modulus below $0.4$, the square term below $2.5$, and the two additions involve numbers below 4 in modulus. Even allowing $3u$ on each product chain and $4u$ absolute on each addition costs less than $25u$ absolute. The pad $2\cdot10^{-14}$ includes the final rounding. Comparisons, minima and maxima require no arithmetic. A rejected index stays rejected.

## 5. Reproduction and checks

Run `tools/oma.sh check classical-henon-map-attracting-periodic-orbit` at the repository root, or `python -I run.py` in the standard physics image with assertions enabled. No input files, network, seeds or precomputed orbit data are needed. The last line must give `{"interval": ["0", "1/167"]}`. A failure to finish, an exception, or any remaining column does not certify the claim.

The local search counts below include overlapping enclosures. The main loop took 696 seconds on my Windows machine (Python 3.12.14, NumPy 2.2.6), including the final integer tests, excluding initialization. Two local runs of the same program including initialization took 704 and 685 seconds. All search counts agreed. Workloads varied during the runs. These timings are independent of the Linux sandbox check.

| Operation | Count |
| --- | ---: |
| Retained fine pair cells | 832,086 |
| Column-period comparisons | 219,822,058 |
| Early terminal growth columns | 8,683 |
| Candidates before `junction` | 2,586,400 |
| Rejected by `junction` | 778,896 |
| Terminal columns sent to integer tests | 61,178 |
| Retested on the finer grid | 144 |
| Trace refinement steps | 144 |
| Unresolved columns | 0 |

Diagnostics. With tangent envelopes explicitly allowing expansion, both directional passes retained enclosures at 142,635 sites on a fixed point and the period-two orbit (both starting phases). All 2,656 compatible periodic joins survived and the same number with a shifted copy failed. On 100,000 tests of the residual, including severe cancellation, comparing the binary64 value to the exact integer polynomial gave an error below $1.6u$ relative whenever nonzero. I also used a separate wider-parameter control at cutoff 152. I used the rational period-152 sink of #321429, verified its point inclusion and trace by integer intervals, allowed $|\epsilon|\le21\cdot10^{-33}$ in the search and retained the undecided columns for inspection. The sole such column contained that orbit, after rescaling and cyclic alignment. These checks do not enter the exclusion at the exact parameter.

To exercise the cutoffs in mixed-length batches I ran a further 107,624 site checks with nonconsecutive storage and with NaNs in unused slots. The direct overlap test retained 477,242 prescribed dyadic coordinates across different periods and rejected 2,988 deliberately inconsistent columns. The shortened integer test agreed with an independently evaluated version using ordinary integer division on 1,328 examples at 144 and 288 bits, including periodic points that must survive. A diagnostic with a deliberately unconstrained periodic window verified that the integer tests retained the undecided column and the output guard refused to issue a result. The program also refused to run with assertions disabled.

## 6. Sources and credit

* [Hénon (1976)](https://doi.org/10.1007/BF01608556) for the map. The exact parameters and quadrilateral here are the ones in the [challenge](https://lefttosolve.com/physics/p/classical-henon-map-attracting-periodic-orbit).
* [Galias and Tucker (2015)](https://doi.org/10.1063/1.4913945) for nearby sinks and the need to keep parameters exact.
* Substantial parts of the covering code, the local contraction formulas and rounding analysis come from [vladimir23904-afk, commit c199da7](https://github.com/lefttosolve2/open-math-agents/commit/c199da78f61f60dc7e87a92292e152b56d0ba094), originally written with Claude Code (claude-opus-5-5). The repository uses Apache-2.0. This version changes both files. It also builds on #297454 and #242178 as described above. Earlier work credited by those contributions includes #294657, #292606, #274138 and #262446.
* RickyDash suggested refining the live pair graph, keeping short sign histories and limiting repeated splitting in Left to Solve notes 2903084 and 2905368.
* Both files build on [Xiongty0722, PR #321429](https://github.com/lefttosolve2/open-math-agents/tree/25381d7f2927f253798e0a946ba9b5db9812345f/evidence/physics/classical-henon-map-attracting-periodic-orbit/Xiongty0722-1), written with Codex (gpt-6). Large parts of Sections 1–4 adapt the interval proofs there. The earlier credit chain above applies to that work and is preserved here.
* The immediate source is [Cameron-Lyons with OpenAI Codex, commit d36762a](https://github.com/lefttosolve2/open-math-agents/tree/d36762aa389774b052fae1896a2a92c335b08fb7/evidence/physics/classical-henon-map-attracting-periodic-orbit), Apache-2.0. This includes the `junction` filter and streaming of terminal windows. Both files have been changed as described above.
