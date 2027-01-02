# The fold law: how many numbers an Eichler integral carries at a special point of $X_0(N)$, with tests at weights 4 to 12

[Author]

Draft, 2 January 2027

**Abstract.** Let $g$ be a weight-$2k$ newform on $\Gamma_0(N)$ with rational coefficients, or an Eisenstein series, and let $e\in\mathbb H$ be a special point: a CM point fixed by an Atkin–Lehner involution. The Eichler polynomial of $g$ at $e$ has $2k-1$ complex coordinates. This note gives a rule, the *fold law*, that bounds the number of these coordinates that are not in the span of the critical values $L(g,j)/\pi^j$, and a finite algorithm that evaluates the bound exactly. The rule has three parts: a local count at an involution's fixed point (eigenvalues $(+1,-1,-1)$ on $V_2$, multiplicities $k$ and $k-1$ in weight $2k$), a halving under antiholomorphic folds, and global folds from the vanishing traces $\mathrm{Tr}_{N\to M}\,g=0$ of a newform, taken jointly over every $\Gamma_0(N)^+$-class of the orbit $\mathrm{SL}_2(\mathbb Z)\cdot e$ and at every Atkin–Lehner representative of each class. All three parts are proved as bounds. The bound is compared with lattice reductions of the actual values at 114 special points of the weight-4 newforms of levels 10, 15, 21, 22, 26, 30, 42, 66, 70, 78 and at 13 points in weight 6. Evaluated exactly, the bound equals the observed count at 113 of 114 points in their value/gradient entries and at 42 of 42 full counts with the trace folds alone; the one remaining point, of conductor 2, is closed by the Atkin–Lehner representatives, and in weight 6 the bound equals all 13 observed counts. At levels 42, 66, 70, 78 every one of 54 points agrees. The count extends to one-parameter families of Calabi–Yau threefolds, where at four fixed points all eight surviving numbers are products of critical values of the modular factors of the fibre, not determined by the sign of the functional equation, and at the Hodge point $t=-1/64$ of AESZ 36 found independently in [GGKP] the two survivors are critical values of a weight-4 newform of level 96 (Remark 7.6). For the Eisenstein series $E_4$ the same counting leaves one real number per odd Fricke point; that case is the subject of the companion note [EP]. In weight 8 the bound equals all 13 observed counts. At the non-squarefree levels 18 and 50 it equals 11 of 12; the one exception is a form that is a twist of a form of lower level, and an elementary twist fold (Theorem 3.6) accounts for it. The four kinds of fold are one statement (Theorem 3.8): the coordinates of the twist class of $g$ satisfy every relation that covariance under $\Gamma_0(N)$ and the Atkin–Lehner elements, reflection, vanishing traces and the identities of $q$-expansions under rational translations impose, and the free count is bounded by the solution space of those relations. A test of the twist fold at levels 45, 63, 75, 98 holds at 16 of 16 points; the Atkin–Lehner folds alone hold at 15. A scan of every twisted form up to level 200 (90 points) holds at 87; two of the three misses, at level 64, lay below every bound then known. A fourth fold, from the translations of the normalizer of $\Gamma_0(N)$ at $4\mid N$ (Theorem 3.7), closes both, and a test at weight 6, level 64, holds at 7 of 7. With all four parts evaluated at every discriminant, a further test at 26 weight-6 points of six levels holds at 26, one at 15 weight-8 points of levels 16, 48, 72 holds at 15 (the Atkin–Lehner folds alone at 7), one at 16 weight-10 points of levels 6, 16, 48 holds at 16 (the Atkin–Lehner folds alone at 9), and two at 23 weight-6 points of the levels 25, 50, 75, 98, divisible by $p^2$ with $p=5$ or $7$, hold at 22; the one miss, at level 50, lies below the minimum of the separate bounds and equals the bound of Theorem 3.8 solved jointly for a pair of forms that are twists of each other at the same level. That joint bound holds at 16 of 16 weight-8 points of level 50, including the 3 where it lies below the Atkin–Lehner bound. A further batch of 21 points at weights 6, 8, 10 and levels 25, 50, 75, 100 holds at 21, and a test at the 15 special points of the three weight-12 newforms of level 6 holds at 15. An appendix lists every count, so that the comparison can be rerun from this note alone.

## 1 Introduction

At a special point the values of an Eichler integral are periods of the motive of $g$ evaluated along paths that end at a CM point. Some of them are critical $L$-values up to algebraic factors, because the path can be closed by a symmetry of the point; the others are not, and there is no general rule in the literature for how many are left. The question arises concretely in [GC]: the conservative 5PM-2SF scattering angle is written in terms of Eichler data of weight-4 forms on $\Gamma_0(6)$ and $\Gamma_0(14)$ at CM points, and every constant of the angle was named except four odd Fricke values. The fold law explains why exactly those remain, and it predicts the analogous count at every special point of every level.

The content is:

1. the local fold theorem: an Atkin–Lehner involution fixing $e$ gives $k-1$ or $k$ linear equations on the $2k-1$ coordinates, by its sign, and a twisted reflection halves the real data (§2);
2. global folds: the traces of a newform to lower levels vanish, and evaluated at every point of the orbit of $e$ they couple the data at all classes of that orbit; the coupled system is rational, splits into two real systems, and is solved exactly by ranks modulo primes (§3, §4);
3. tests: the bound equals the observed count at every point tested, with the exceptions listed (§5);
4. the Eisenstein case, where the free coordinate at an odd Fricke point is one period of $\tau E_4\,d\tau$, is treated in the companion note [EP] (§6 records the move).

§7 lists what is open. Appendix A maps every claim to its check and says where the records are.

The audience assumed is a reader who reruns the checks; every computed claim names its entry of `CHECKS.py`.

### 1.1 Conventions

**Status labels.** Exactly one per result. **[PROVED]**: a proof is given here (or in `PROOFS.txt`, block named), possibly by exact computation. **[COMPUTED]**: verified numerically or by exact computation on finitely many cases. **[CITED]**: taken from the literature. **[OPEN]**: not settled; strength words are *conjecture*, *expected*, *undecided*, *question*.

**Checks.** `name` is the entry `CHECKS['name']` of `CHECKS.py`, run as `python3 CHECKS.py name` or `name:mode,arg`. Each entry prints `PASS`/`FAIL` lines and the values it compares.

**Notation.** $V_{2k-2}$ is the space of polynomials of degree $\le 2k-2$ in $s$; $h\in\mathrm{GL}_2^+(\mathbb Q)$ acts by $(P|h)(s)=\det(h)^{1-k}(cs+d)^{2k-2}P(hs)$. The Eichler polynomial of $g$ at $\tau$ is $\mathcal E_g(\tau;s)=\int_\tau^{i\infty}g(t)(t-s)^{2k-2}\,dt$, with coordinates $D_\tau\in\mathbb C^{2k-1}$ in the basis $1,s,\dots,s^{2k-2}$. The *data* at $\tau$ are $S_j(g,\tau)/\pi^j$, $S_j=\sum_n a_n q^n/n^j$, $j=1,\dots,2k-1$; they are an invertible linear image of $D_\tau$ with coefficients in $\mathbb Q(\tau)$. The *named span* is the span of $L(g,j)/\pi^j$, $j=1,\dots,2k-1$ (for $E_{2k}$: $1$ and $\zeta(2k-1)/\pi^{2k-1}$), over the field $F=\mathbb Q(\sqrt{|D|},\sqrt N,\sqrt{|D|N})$ of the point. The *free count* at $e$ is the real dimension of the data at $e$ modulo the named span. A special point $e$ of discriminant $D$ is a root of a primitive form $[A,B,C]$, $B^2-4AC=D$, fixed by an Atkin–Lehner involution $W_Q$.

## 2 The local fold theorem

**Theorem 2.1** (holomorphic folds). **[PROVED]** (PR.A57.13 (1), (2), (6), (7)) Let $W$ be an Atkin–Lehner involution of level $N$ with $g|W=\varepsilon g$, and $We=e$. Then $W$ acts on $V_{2k-2}$ with eigenvalue $(-1)^{k-1}$ of multiplicity $k$ and $(-1)^k$ of multiplicity $k-1$, and the coordinates satisfy $(I-\varepsilon M_W)D_e=-\psi_W$ with $\psi_W$ in the named span. Hence $\varepsilon$ gives $2k-1-\mathrm{mult}(\varepsilon)$ equations: $k-1$ or $k$.

For $k=2$ the eigenvalues are $(+1,-1,-1)$: two equations on the even sign, one on the odd. At a real point (real $q$) the data are real and the bound on the free count is $1$ (even) or $2$ (odd); at a complex point $2$ or $4$.

**Theorem 2.2** (antiholomorphic folds). **[PROVED]** (PR.A57.13 (8)) If $f$ has real coefficients and $\sigma\circ W'$, $\sigma(\tau)=-\bar\tau$, fixes $e$ modulo $\Gamma_0(N)$, the data satisfy $\bar D=AD+b$ with $A\bar A=1$ and $b$ named; the solutions form a real affine space of half the real dimension.

## 3 Global folds

**Theorem 3.1** (trace folds). **[PROVED]** (PR.A57.15 (2), PR.A57.16) Let $g$ be a newform of level $N$ and $M\mid N$, $M<N$. For every $w$ in the orbit $\mathrm{SL}_2(\mathbb Z)\cdot e$, $$\sum_j M_{\gamma_j}D_{\gamma_j w}\in\text{named span},$$ $\gamma_j$ running over $\Gamma_0(N)\backslash\Gamma_0(M)$. Every $D_{\gamma_jw}$ is a linear image of the coordinates at a representative of its $\Gamma_0(N)^+$-class plus a named vector, so these are linear equations on $\bigoplus_{w\in S}V_{2k-2}$, $S$ the (finite) set of classes of the orbit.

**Theorem 3.2** (Atkin–Lehner representatives). **[PROVED]** (PR.A57.17 (1)) The same identity evaluated at $W_Qw$ for every Atkin–Lehner element $W_Q$ gives further valid equations; the points $\gamma_jW_Qw$ lie in other $\mathrm{SL}_2(\mathbb Z)$-orbits, of discriminant $D$, $Dp^2$ or $D/p^2$ for $p\mid Q$. Keeping only the orbits of those discriminants drops equations and keeps the bound valid.

**Theorem 3.3** (the fold law as a bound). **[PROVED]** The free count at $e$ is at most the real dimension of the projection on the $e$-summand of the solution space of the equations of Theorems 2.1, 2.2, 3.1, 3.2 at every class of $S$. A real functional of $D_e$ (the value or the gradient of $\mathcal E_g$ at $e$) is named if it vanishes on that projection.

**Remark 3.4** (Hecke links). **[COMPUTED]** For $p\parallel N$ the $U_p$-relations $\sum_j M_{\beta_j}D_{\beta_je}=a_pp^{1-k}D_e+\text{named}$, $\beta_j=\begin{pmatrix}1&j\\0&p\end{pmatrix}$, add no rank to the joint system at the levels tested (on a newform $a_p=-p^{k-1}\varepsilon_p$; at level 10 the $U_2$ images of a discriminant $-20$ point are carried back to discriminant $-20$ by $W_2$).

**Remark 3.5** (complete stabilizers). **[PROVED]** (PR.A57.16 (3)) For a point with primitive form $[A,B,C]$, the holomorphic stabilizer elements of determinant $Q$ are $\begin{pmatrix}\alpha&-uC\\uA&\alpha+uB\end{pmatrix}$ with $(2\alpha+uB)^2=4Q-u^2|D|$, and the antiholomorphic ones $\sigma\circ h$, $h=\begin{pmatrix}\alpha&\beta\\ \gamma&\alpha\end{pmatrix}$, satisfy $A\alpha^2-B\alpha\gamma+C\gamma^2=QA$; both lists are finite. A bounded search misses elements with $|\gamma|$ large when $A$ is large; at level 30 this changed the predicted value/gradient entries at the $W_6$ points.

**Theorem 3.6** (twist folds). **[PROVED]** (termwise; PR.A57.19) Let $g=h\otimes\chi$ with $\chi$ primitive of conductor $p$ and $h$ a newform of a level prime to $p$ or with $p\,\|$ its level, so that $a_n(g)=\chi(n)a_n(h)$ for all $n$. Then for every $\tau$ and $j$
$$S_j(g,\tau)=\frac{1}{G(\bar\chi)}\sum_{k\bmod p}\bar\chi(k)\,S_j(h,\tau+k/p),$$
so the coordinates of $g$ at $e$ are a fixed combination of the coordinates of $h$ at the shifted points $e+k/p$, and the free count of $g$ at $e$ is at most the free count of that combination under the folds of $h$. For $\chi$ real and odd and $e+k/p\mapsto-\overline{(e+k/p)}$ a permutation of the shifted points (mod 1), the combination is $(2/\sqrt p)\,\mathrm{Im}\,S_j(h,\cdot)$ at one shifted point.

**Theorem 3.7** (shift folds). **[PROVED]** (termwise; PR.A57.20) Let $4\mid N$, so that $a_n(f)=0$ for even $n$. For $m\mid8$ and every $k$,
$$S_j(f,\tau+k/m)=\sum_{\chi}d_\chi(k,m)\,S_j(f\otimes\chi,\tau),\qquad d_\chi(k,m)=\tfrac14\sum_{t\in\{1,3,5,7\}}\chi(t)\,e^{2\pi ikt/m},$$
the sum over the four characters mod 8 on odd $n$ ($\chi_0,\chi_{-4},\chi_8,\chi_{-8}$); for $m=2$ it reads $S_j(f,\tau+1/2)=-S_j(f,\tau)$. Imposed at $\tau=e$ for every member of the twist class of $f$, jointly with the folds of every member, these relations bound the free count of each member at $e$. The coefficients lie in $\mathbb Q(i,\sqrt2)$; for points with $|D|$ a square the system is exact modulo primes $p\equiv1\pmod 8$.

**Theorem 3.8** (the fold law). **[PROVED]** (PR.A57.21) Let $\mathcal C$ be the twist class of $g$: the smallest set of newforms that contains $g$ and contains, with $f$, every newform $f'$ with $a_n(f')=\chi(n)a_n(f)$ for all $n$ or $a_n(f)=\chi(n)a_n(f')$ for all $n$, $\chi$ a real primitive character. Let $\mathcal N$ be the span over $F$ of the values $L(f,j)/\pi^j$, $f\in\mathcal C$, $1\le j\le 2k-1$ (it contains the twisted critical values of $g$). For a finite set $\Sigma$ of pairs $(f,z)$, $f\in\mathcal C$, $z\in\mathbb H$, let $U(\Sigma)$ be the solution space of every relation among the coordinates $D_f(z)$ modulo $\mathcal N$ of the following kinds that involves only pairs of $\Sigma$:

1. *covariance*: $D_f(\gamma z)=\varepsilon_f(\gamma)\,D_f(z)|\gamma^{-1}$ for $\gamma$ in $\Gamma_0(N_f)$ or an Atkin–Lehner coset of level $N_f$, $\varepsilon_f(\gamma)=\pm1$ its eigenvalue (Theorem 2.1);
2. *reflection*: the relation of Theorem 2.2 between $D_f(z)$ and $D_f(-\bar z)$;
3. *traces*: $\sum_{\gamma\in\Gamma_0(N_f)\backslash\Gamma_0(M)}D_f(\gamma z)|\gamma=0$ for $M\mid N_f$, $M<N_f$ (Theorems 3.1, 3.2);
4. *translations*: every identity $\sum_i c_i\,S_j(f_i,z+t_i)=0$, $t_i\in\mathbb Q$, that holds for the $q$-expansions, in particular those of Theorem 3.6 ($g=h\otimes\chi$ through $h$ at $z+k/p$) and of Theorem 3.7 ($f$ at $z+k/m$ through $f\otimes\chi$ at $z$).

Then the free count of $g$ at $e$, over the field $K$ generated by $F$ and the coefficients of the relations used, is at most the dimension of the projection of $U(\Sigma)$ on the $(g,e)$-coordinates, for every $\Sigma\ni(g,e)$. The bound can only decrease as $\Sigma$ grows; let $b(g,e)$ be its least value. Theorems 3.3, 3.6 and 3.7 are the cases where $\Sigma$ is the set of classes of $\mathrm{SL}_2(\mathbb Z)\cdot e$ for $g$ alone, the shifted points of one source, and $e$ with its shifts for every member of $\mathcal C$.

**Corollary 3.9.** **[PROVED]** (PR.A57.21 (4)) $b(g,e)\le\min$ of the bounds of Theorems 3.3, 3.6 and 3.7. So wherever that minimum equals the observed count, $b(g,e)$ equals it too, provided the relations found by the observer are true relations; in this note that holds at every point evaluated with all three bounds except the level-48 point of §5.6, Remark (b), where it holds once $\mathcal N$ contains the source's values (see the table of §5.6).

**Conjecture 3.10** (sharpness). **[OPEN]** The free count of $g$ at $e$ equals $b(g,e)$: every linear relation over $K$ among the coordinates of the twist class at points of $\mathbb H$, modulo $\mathcal N$, is generated by relations of the kinds 1 to 4. (Question 7.2.)

**Example 3.11.** **[COMPUTED]** (`fold_weight_level:every6p`) The bound $b(g,e)$ can be strictly smaller than the minimum of Corollary 3.9. At level 50, weight 6, the newform with $(a_2,a_3)=(4,11)$ and its twist by $(5/\cdot)$, the newform with $(a_2,a_3)=(-4,-11)$, at the $W_{25}$ point of the form $[50,550,1513]$ ($D=-100$): the Atkin–Lehner bound is 3, no lower level carries a twist source, and the joint system of the pair gives 2, the observed count (§5.6 T10). So the bound of Theorem 3.8 is to be evaluated as one system over the twist class, not as a minimum of its parts. Found at weight 6, the joint pair bound was then evaluated at weight 8, level 50 (§5.6 T12): it lies below the Atkin–Lehner bound at 3 of 16 points (2, 1, 1 against 3), and all three were observed at the lowered value.

**Remark 3.12** (characters of every order). **[PROVED]** (PROOFS PR.A62.14; `i0_twist:conv`) The class $\mathcal C$ may be closed under twists by primitive characters of any order, its members then carrying characters, provided it is also closed under complex conjugation and under the Atkin–Lehner partners $f|W_Q=\lambda f_Q$. Covariance reads $D_f(z)\equiv\psi_f(a_h)M_hD_f(hz)$ for $h\in\Gamma_0(N_f)$, the traces carry the weights $\bar\psi_f(d)$ and exist for the divisors $M$ divisible by the conductor of $\psi_f$, and the translations of kind 4 use the Gauss sums of the characters; the system is linear over $\mathbb Q(\zeta_L)$, complex conjugation acts on it as an antilinear involution $\sigma$, and the real free count at $e$ is at most the complex rank of the data at $e$ and their $\sigma$-images on the solution space, so the reflection folds of Theorem 2.2 need no rows of their own. **[COMPUTED]** (`i0_twist:p109`) Evaluated at the entry $R$ of T17 (Remark (i)): 0 at the vanishing 400 #4 through the newform of level 10 with $(5/\cdot)$, 0 at 256 #7 and 1 at 256 #5 (the observed counts) through the newforms of level 128 with $\chi_8$; 0 at 600 #17 with its folds at level 600 joined to the level-120 source (2 through the source alone); 1 at 243 #4 over its class at level 243 (cubic source), against 0.

## 4 Exact evaluation

**Proposition 4.1.** **[PROVED]** (PR.A57.17 (2), (3), PR.A57.18) Every entry of $M_h$ is an integer divided by $\det(h)^{k-1}$ and every character is $\pm1$, so the system of Theorem 3.3 has rational coefficients. In real coordinates it is block diagonal in $(\mathrm{Re},\mathrm{Im})$: holomorphic and trace rows act alike on both parts, and the antiholomorphic row is $I+\chi D_0M_{h^{-1}}$ on the real part and $I-\chi D_0M_{h^{-1}}$ on the imaginary part, $D_0=\mathrm{diag}((-1)^j)$. The free count is the sum of two dimensions $(2k-1)-\mathrm{rank}\,A+\mathrm{rank}\,A'$ ($A'$: $A$ without the $e$-columns).

The ranks are taken modulo $p=131071$ and $65521$ after a random compression $RA$ (two seeds, the larger rank kept); the rank mod $p$ is at most the rational rank, and the compression keeps it with probability at least $1-\mathrm{rank}/p$. The null-space basis on the $e$-summand is lifted by Chinese remaindering and rational reconstruction, which gives exact rational vectors such as $(1,\,240/1441,\,10/1441)$ at the level-10 point $[10,240,1441]$. A floating-point solution of the same system is not reliable once the Atkin–Lehner representatives are included (entries near $10^8$; at level 10 it returned counts above the exact ones).

## 5 Tests

### 5.1 The observer

The observed count at $e$ is the number of real data at $e$ not in the named span, found by LLL on the data and the named numbers multiplied by a basis of $F$ (gp `qflll`, 800 digits, lattice scale $10^{760}$, height cap $10^{12}$; repeated at 1400 digits with scale $10^{1350}$ and cap $10^{40}$ where noted). Two observables are used: the *entries* (whether the value and the gradient of $\mathcal E_g$ at $e$ are named, two bits per point; `lambda_incomplete:heldout`) and the *full count* (`fold_weight_level`, points with $\mathrm{Im}\,e\ge0.08$). The full count requires the twisted critical values $L(g\otimes\chi_d,j)/\pi^j$, $d$ a genus character of the field of $e$, in the named span: at level 21 ($a_2=-3$, $W_3$, $D=-12$) the count is $2$ without them and $1$, the bound, with $d=-3$. **[COMPUTED]** At the other 41 full counts no affordable twist (twist level $\le1500$) changes the count.

### 5.2 Results by level

All counts below are exact (§4). *Entries*: the value and the gradient at the point, compared with the observed named/free pattern; *full counts*: points with $\mathrm{Im}\,e\ge0.08$ (`fold_weight_level`). **[COMPUTED]**

| level | primes | points | entries (joint traces, exact) | full counts (joint traces, exact) | entries (all folds, exact) |
|:--|:--|:--|:--|:--|:--|
| 10 | 2 | 4 | 4 of 4 | — | 4 of 4 |
| 15 | 2 | 12 | 12 of 12 | — | 12 of 12 |
| 21 | 2 | 8 | 8 of 8 | 6 of 6 | 8 of 8 |
| 22 | 2 | 15 | 15 of 15 | — | 15 of 15 |
| 26 | 2 | 9 | 9 of 9 | 6 of 6 | 9 of 9 |
| 30 | 3 | 12 | 11 of 12 | 6 of 6 | 1 of 1 |
| 42 | 3 | 10 | 10 of 10 | 6 of 6 | 1 of 1 |
| 66 | 3 | 8 | 8 of 8 | 4 of 4 | not run |
| 70 | 3 | 20 | 20 of 20 | 6 of 6 | not run |
| 78 | 3 | 16 | 16 of 16 | 8 of 8 | not run |
| all | | 114 | 113 of 114 | 42 of 42 | |

The single miss of the joint traces is the level-30 point of the newform with $a_2=-2$, $W_{15}$, $D=-60$, $[120,330,227]$, of conductor 2 in $\mathbb Q(\sqrt{-15})$: the joint traces leave its value free (count 1), the observed value is named. With the Atkin–Lehner representatives of Theorem 3.2 the exact bound is 0 with value and gradient named (1132 classes), the observed pattern. The all-folds column also contains, from `fold_weight_level:exact`, the three level-30 points of discriminant $-15$ (counts 2, 2, 0, as observed). The floating-point evaluation of the joint traces, used at the time, gave a full count of 1 at the level-78 point $W_{78}$, $D=-312$ of the newform with $a_2=2$, $a_3=-3$; the exact rank of the same system is 2, the observed count.

### 5.3 Levels 42, 66, 70, 78

At levels 42, 66, 70, 78 the bounds used the joint traces of Theorem 3.1 with complete stabilizers; the Atkin–Lehner representatives of Theorem 3.2 were added afterwards and are tested in §5.2 by the exact rerun. **[COMPUTED]** 54 of 54 points agree in their entries (the local law with single-point traces: 51 of 54), and 24 of 24 full counts in exact arithmetic (23 of 24 in the floating-point evaluation; the difference is the level-78 rounding error of §5.2).

### 5.4 Weight 6

At levels 6 and 14 the rational weight-6 newforms have 13 special points with $\mathrm{Im}\,e\ge0.08$; the data have five complex coordinates and the named span is $L(g,j)/\pi^j$, $j=1,\dots,5$. **[COMPUTED]**

| point | form $a_2$ | involution | $D$ | form | observed | exact, joint traces | exact, all folds | float predictor of V140 part 3 |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| 1 | 6.6, $a_2=4$ | $W_{2}$ | -8 | [6, 44, 81] | 2 | 2 | 2 | 2 |
| 2 | 6.6, $a_2=4$ | $W_{3}$ | -3 | [3, 33, 91] | 2 | 2 | 2 | 2 |
| 3 | 6.6, $a_2=4$ | $W_{3}$ | -12 | [12, 66, 91] | 2 | 3 | 2 | 2 |
| 4 | 6.6, $a_2=4$ | $W_{6}$ | -24 | [6, 144, 865] | 2 | 2 | 2 | 2 |
| 5 | 6.6, $a_2=4$ | $W_{6}$ | -24 | [30, 144, 173] | 2 | 2 | 2 | 2 |
| 6 | 14.6, $a_2=4$ | $W_{7}$ | -7 | [7, 77, 212] | 2 | 2 | 2 | 3 |
| 7 | 14.6, $a_2=4$ | $W_{7}$ | -7 | [14, 77, 106] | 3 | 3 | 3 | 3 |
| 8 | 14.6, $a_2=4$ | $W_{14}$ | -56 | [14, 336, 2017] | 2 | 2 | 2 | 2 |
| 9 | 14.6, $a_2=4$ | $W_{14}$ | -56 | [42, 308, 565] | 2 | 2 | 2 | 2 |
| 10 | 14.6, $a_2=-4$ | $W_{7}$ | -7 | [7, 77, 212] | 2 | 2 | 2 | 2 |
| 11 | 14.6, $a_2=-4$ | $W_{7}$ | -7 | [14, 77, 106] | 2 | 2 | 2 | 2 |
| 12 | 14.6, $a_2=-4$ | $W_{14}$ | -56 | [14, 336, 2017] | 2 | 2 | 2 | 2 |
| 13 | 14.6, $a_2=-4$ | $W_{14}$ | -56 | [42, 308, 565] | 2 | 2 | 2 | 2 |

With all folds the exact bound equals the observed count at 13 of 13 points. With the joint traces alone it misses the conductor-2 point 3 ($D=-12$, the half of the $D=-3$ point), the same pattern as in weight 4. The floating-point predictor of the earlier run reached 12 of 13 only after an upward $U_2$ link was added post hoc and missed point 6 by rounding; neither is needed with the exact evaluation.

### 5.5 Weight 8

At levels 6 and 14 the rational weight-8 newforms have 13 special points with $\mathrm{Im}\,e\ge0.08$; the data have seven complex coordinates and the named span is $L(g,j)/\pi^j$, $j=1,\dots,7$. **[COMPUTED]**

| point | form ($a_2$, $a_3$) | involution | $D$ | form | observed | exact, joint traces | exact, all folds |
|:--|:--|:--|:--|:--|:--|:--|:--|
| 1 | 6.8, (8, 27) | $W_{2}$ | -8 | [6, 44, 81] | 4 | 4 | 4 |
| 2 | 6.8, (8, 27) | $W_{3}$ | -3 | [3, 33, 91] | 2 | 2 | 2 |
| 3 | 6.8, (8, 27) | $W_{3}$ | -12 | [12, 66, 91] | 2 | 4 | 2 |
| 4 | 6.8, (8, 27) | $W_{6}$ | -24 | [6, 144, 865] | 3 | 3 | 3 |
| 5 | 6.8, (8, 27) | $W_{6}$ | -24 | [30, 144, 173] | 3 | 3 | 3 |
| 6 | 14.8, (-8, -82) | $W_{7}$ | -7 | [7, 77, 212] | 3 | 3 | 3 |
| 7 | 14.8, (-8, -82) | $W_{7}$ | -7 | [14, 77, 106] | 3 | 3 | 3 |
| 8 | 14.8, (-8, -82) | $W_{14}$ | -56 | [14, 336, 2017] | 3 | 3 | 3 |
| 9 | 14.8, (-8, -82) | $W_{14}$ | -56 | [42, 308, 565] | 3 | 3 | 3 |
| 10 | 14.8, (8, -66) | $W_{7}$ | -7 | [7, 77, 212] | 2 | 2 | 2 |
| 11 | 14.8, (8, -66) | $W_{7}$ | -7 | [14, 77, 106] | 3 | 3 | 3 |
| 12 | 14.8, (8, -66) | $W_{14}$ | -56 | [14, 336, 2017] | 4 | 4 | 4 |
| 13 | 14.8, (8, -66) | $W_{14}$ | -56 | [42, 308, 565] | 4 | 4 | 4 |

With all folds the exact bound equals the observed count at 13 of 13 points. With the joint traces alone it misses only point 3, the conductor-2 point of discriminant $-12$, as in weights 4 and 6.

### 5.6 Further tests

Each row is one test of the bound $\min(\text{Atkin–Lehner},\ \text{twist},\ \text{shift})$ (Theorems 3.1–3.3, 3.6, 3.7) against the observer of §5.1 at 800 digits (1400 where noted). The detailed rows are in `VAULT.txt` V140 parts 10 to 15; each test has a check that reproduces it. **[COMPUTED]**

| test | weight | levels | points | folds | bound = observed | Atkin–Lehner alone | record, check |
|:--|:--|:--|:--|:--|:--|:--|:--|
| T1 non-squarefree levels | 4 | 18, 50 | 12 | AL; twist | 12 of 12 | 11 | part 10, `exact3` |
| T2 twist fold | 4 | 45, 63, 75, 98 | 16 | AL, twist | 16 of 16 | 15 | part 11, `twist` |
| T3 scan to level 200 | 4 | 20 levels from 16 to 153, with 24, 40 | 90 | AL, twist | 87 of 90 | 80 | part 12, `scan` |
| T4 shift fold at 64 | 4 | 64 | 5 | AL, twist, shift | 5 of 5 | 3 | part 13, `shift` |
| T5 shift fold | 6 | 64 | 7 | AL, shift | 7 of 7 | 4 | part 13, `shift` |
| T6 every fold | 6 | 16, 32, 36, 48, 72, 80 | 26 | AL, twist, shift | 26 of 26 | 23 | part 14, `every` |
| T7 every fold, consistency | 4 | levels of T1–T3 with $4\mid N$ or $9\mid N$ | 48 | AL, twist, shift | 47 of 48 | — | part 14, `every` |
| T8 every fold | 8 | 16, 48, 72 | 15 | AL, twist, shift | 15 of 15 | 7 | part 15, `every8` |
| T9 every fold | 10 | 6, 16, 48 | 16 | AL (all folds at 6), twist, shift | 16 of 16 | 9 | part 16, `every10` |
| T10 $p^2\mid N$, $p=5$ | 6 | 25, 50 | 16 | AL (all folds at 25), twist | 15 of 16; 16 of 16 with Theorem 3.8 solved jointly | 14 | part 17, `every6p` |
| T11 $p^2\mid N$, $p=5,7$ | 6 | 75, 98 | 7 | AL, twist, joint twist pair | 7 of 7 | 7 | part 18, `every6p` |
| T12 joint twist pair | 8 | 50 | 16 | AL, twist, joint twist pair | 16 of 16 | 13 | part 19, `every6p` |
| T13 every fold at $25\mid N$ | 6, 8, 10 | 25, 50, 75, 100 | 21 | AL, twist, shift, joint twist pair | 21 of 21 | 19 | part 20, `every6p` |
| T14 weight 12 | 12 | 6 | 15 | all folds (Theorem 3.8, exact) | 15 of 15 | not computed | V142 part 5, `r5_w12` |
| T15 primes above 13 | 4 | 46, 51 | 21 | AL, joint traces (Theorem 3.8 solved jointly); $L(g\otimes\chi_D,j)/\pi^j$ named | 21 of 21 | not computed | V156, `lev4651` |
| T16 weight 6, primes 17, 19 | 6 | 34, 38, 57 | 21 | all folds (Theorem 3.8, exact); $L(g\otimes\chi_D,j)/\pi^j$ named | 21 of 21 (two points at 800 digits) | not computed | V158 part 4, `r7:w6` |
| T17 the entry $R$ at $i/\sqrt N$ of twisted forms | 4 | 48 to 688 (sources of levels 5 to 264) | 97 | twist through the source; Theorem 3.8 solved jointly over the source's twist partners (from V180 with the traces to $M/q$ only, an upper bound) | named entry: bound 0 at 18 of 19 on the real class (the exception 400 #4: 1, Remark (i)), 19 of 19 with characters of order 4 (Remark 3.12); free entry: bound ≥ 1 at 78 of 78 | not computed | V178, V179, V180, `i0_twist:bound`, `i0_twist:joint`, `i0_twist:rest`, `i0_twist:unread`, `i0_twist:own` |

**Remarks.** (a) *Level 18 (T1).* The level-18 newform is $h\otimes\chi_{-3}$ with $h$ the level-6 form ($a_2=-2$, $a_3=-3$); its coordinates at $W_{18}$, $D=-72$ are $(2/\sqrt3)\,\mathrm{Im}\,S_j(h,e+1/3)$ at the discriminant $-8$ point of $X_0(6)$, where the free number lies in the real part only, so Theorem 3.6 gives 0, the observed count; the Atkin–Lehner bound is 1. (b) *Level 48 (T3, T7).* The point 48, $a_2=0$ (the twist of 12.4 by $\chi_{-4}$) is 1 over $L(g,j)/\pi^j$ and 0, the bound, once the source's values $L(h,j)/\pi^j$, twisted critical values of $g$, are named. (c) *Level 64 (T3, T4).* At $W_{64}$, $D=-256$ two forms of five counted 0 and 1 (confirmed at 1400 digits) below the Atkin–Lehner and twist bounds; this was the first failure of the law without Theorem 3.7, which gives 0 and 1. (d) *Translations by $k/3$.* At $9\mid N$ they link a form only to twists that are newforms of its class; at the level-18 point the $\chi_{-3}$-twist is the 3-depleted level-6 form, so they add nothing and Theorem 3.6 does the work (Question 7.5). (e) Of the 8 points in T8 and the 7 in T9 where a further fold lowered the Atkin–Lehner bound, all were observed at the lowered value. (f) *Level 50 (T10).* The forms 50.6 with $(a_2,a_3)=(4,11)$ and $(-4,-11)$ are twists of each other by $(5/\cdot)$, and so are $(4,-14)$ and $(-4,14)$; neither pair has a source of lower level. At $W_{25}$, $D=-100$ the first form was observed at 2, one below the bound 3, which was the minimum of the Atkin–Lehner and twist bounds evaluated separately. Theorem 3.8 solved jointly for the pair (the folds of both forms at $e$ and at $e+k/5$, with $\sqrt5\,S_j(g,e)=\sum_k(k/5)\,S_j(h,e+k/5)$ both ways) gives 2; at all 8 points of the two pairs the joint bound equals the observed count. This is Example 3.11. The prediction recorded before T10, that a first failure of Conjecture 3.10 would come at $p^2\mid N$ with $p\ge5$, met a miss there, but the miss was the evaluation, not the conjecture. (g) *Characters of order 4 (T10, T12, T13).* At $25\mid N$ the twists by the characters of order 4 mod 5 carry a character and lie outside the twist class $\mathcal C$. They add no linear relation among the $\mathrm{SL}_2(\mathbb Z)$-translates of $g$: at level 25 the 30 translates $g|\gamma$, $\gamma\in\Gamma_0(25)\backslash\mathrm{SL}_2(\mathbb Z)$, of the weight-6 newform span a space of dimension 24, and at level 50 the 90 translates of each of two newforms span 48, exactly the dimensions that the trace relations $\mathrm{Tr}_{N\to M}\,g=0$ leave (`fold_weight_level:span5`, expansions at every cusp). At every point of T10, T12 and T13 the bound without them already equals the observed count. (h) *Weight 6 at primes 17 and 19 (T16).* The predictions come from the exact solver of Theorem 3.8 at weight 6; the floating-point solver used for T15 is a weight-4 tool (at level 14, weight 6, it returns 0 or 1 where the free count is 2 or 3). At the two points of level 38, $W_{19}$, $D=-76$, the observation at 400 digits returned negative counts: with about 48 independent entries over the four fields $\mathbb{Q}(\sqrt m)$ the reduced lattice holds vectors of height about $10^{7.5}$ below the height bound $10^{12}$, so spurious relations are counted; at 800 and 1000 digits both counts equal the predictions (4 and 6). At these levels the twisted values add nothing to the count. (i) *The entry $R$ (T17).* One coordinate is observed, the combination $R=I_0-NI_2$ of the row of a weight-4 form with $w_N=+1$ at its Fricke point, named or free (preprint free_numbers.md, Propositions 4.2, 4.5, 4.6); a named $R$ needs bound 0 for that coordinate and a free one bound at least 1, so the named forms test equality and the free ones only the inequality. The two forms of level 432 where the bound through one source was 2 reach 0 when Theorem 3.8 is solved as one system with the source's twist partner by $\chi_{-3}$ at level 27 or 54, a second case of Example 3.11. At the square level 400, the vanishing of the twist by $\chi_{-4}$ of a form of level 50 has bound 1 through the source class alone; the folds at level 400 itself are not in that system. With the class at level 400, the half shifts of Theorem 3.7 and the two classes joined it stays 1, and so does the vanishing at form 7 of level 256 over its class there; both forms are twists by characters of order 4 of forms with a character (levels 10 and 128), outside $\mathcal C$, as in Remark (g); the second vanishing at level 400, the twist by $\chi_{-4}$ of a form of level 200, has bound 0 (V180). The bound of the system with the trace folds $\mathrm{Tr}_{M\to M/q}$ alone ($q$ prime) is an upper bound for that of the full system, since it has fewer relations; at the 61 recorded bounds compared it is equal. So at form 4 of level 400 the bound of $\mathcal C$ on the systems read is 1 against the observed 0, the first gap between the evaluated bound and the free count in T17; whether a larger $\Sigma$ inside $\mathcal C$ closes it, or only the twist by the character of order 4, is Question 7.2. With characters of order 4 in the class (Remark 3.12) it closes: bound 0 at 400 #4 and 256 #7, and 1 at 256 #5; 600 #17 reaches 0 with its own-level folds (2 through its source alone), and above the observed 0 stays 243 #4 (1, the cubic case).

## 6 The Eisenstein case

Moved to the companion note [EP]: Theorem 6.1, Corollary 6.2, Proposition 6.3 and Remark 6.4 of earlier drafts are Theorem 2.1, Corollary 2.2, Proposition 2.3 and Remark 2.4 there. The count they rest on is Theorem 2.1 of this note, applied to $E_4$: at an odd Fricke point one coordinate is left free. For Eisenstein series the free coordinates are the entries of the row that are odd under complex conjugation, the even ones being single-valued and named by CM values ([EP], Proposition 2.14). For cusp forms this parity does not hold: at the Fricke point of a weight-4 newform the named coordinates are those of the functional equation, and at $w_N=+1$ the one free coordinate is even ([EP], Remark 2.15; eighteen forms).

## 7 What is open

**Question 7.1.** **[OPEN]** The all-folds column of §5.2 is complete at levels 10 to 26; at 30, 42, 66, 70, 78 the systems with Atkin–Lehner representatives have thousands of classes and were evaluated only at the points named in §5.2. *Expected*: the added folds change no count there (they can only lower a bound that already equals the observed count).

**Question 7.2.** **[OPEN]** (stated as Conjecture 3.10) *Conjecture*: the bound of Theorems 3.3, 3.6 and 3.7 equals the free count at every special point of every level and every even weight, once the named span contains the twisted critical values. The data at hand: weights 4, 6, 8, 10, forty-five levels (T16 adds weight 6 at levels 34, 38, 57); with Theorem 3.7 the bound is reached at every point where it was evaluated. *Question*: which twists need the twist fold; in §5.6 T2 one of ten does. A proof would need the converse of the trace folds: that no relation exists beyond those generated by the folds.

**Question 7.3.** Moved to [EP] as Question 3.1.

**Question 7.5.** **[OPEN]** At $9\mid N$ the translations by $k/3$ meet twists that are $p$-depleted forms, not newforms; a version of Theorem 3.7 with depleted members (data at $e$, $3e$, $9e$) is not built. No point of this note needs it: Theorem 3.6 covers each such point seen so far.

**Question 7.4.** **[OPEN]** The free count does not grow with the number of primes of the level in the data at hand: the mean full count is $1.33$ at two primes and $1.43$ at three, and the share of free entries $0.48$ and $0.45$. Whether it stays bounded at more primes is a question.

**Remark 7.6** (Calabi–Yau threefolds: the names come from the modular factors of the fibre). **[COMPUTED]** (`r5_epl:cy3`, `r5_epl:cy3gh`, `r5_epl:cy3p`, `r5_epl:cd`, `r5_epl:p75`, `r5_epl:p75g1`) The count of §2 is not special to modular forms; the naming is. At a fixed point of an involution of the base of a one-parameter family of threefolds the four Frobenius periods satisfy exactly two linear relations over $\mathbb{Q}(\pi,\log2,\zeta(3))$ (250 to 820 digits), so two numbers survive, the fixed eigenspace of the involution. The same holds at a Hodge point of [GGKP], where two Hodge divisors of a two-parameter extension meet. At the four fixed points computed and at the Hodge point of AESZ 36 the fibre is modular, possibly as a product, and the survivors are critical values of its factors:

| family, involution | point | fibre | survivors |
|:--|:--|:--|:--|
| ${}_4F_3(\tfrac12,\tfrac12,\tfrac12,\tfrac12;1,1,1;z)$ (Hadamard square of the Legendre family), $z\mapsto1/z$ | $z=1$ (conifold) | $f=8.4.\text{a.a}$ | $g_0=16L(f,2)/\pi^2$, $g_1=(128\log2\,L(f,2)-64L(f,3))/\pi^2$ |
| same | $z=-1$ | $g\otimes h$, $g=32.3.\text{c.a}$ ($a_3=4i$), $h=32\text{a}1$ | $g_0=-32\,\mathrm{Im}\,L(g,1)L(h,1)/\pi^2$, $g_1-8\log2\,g_0=-32\,\mathrm{Re}\,L(g,1)L(h,1)/\pi$ |
| arXiv:2401.07899, $z\mapsto2^{-20}/z$ | $z=2^{-10}$ (crossing) | $f$ of level 32 | $X_1=64L(f,3)/\pi^3$, $X_2=-64L(f\otimes\chi_{-4},3)/\pi^2$ |
| same | $z=-2^{-10}$ ($\gamma^2=2$) | $g\otimes h$, $g$ of weight 3, level 256, character $\chi_{-4}$, coefficients in $\mathbb{Q}(\sqrt{-2})$; $h=256\text{c}1$ | $g_0=-4\sqrt2\,\mathrm{Im}\,L(g,1)L(h,1)/\pi^2$, $g_1-10\log2\,g_0=8\,\mathrm{Re}\,L(g,1)L(h,1)/\pi$ |
| AESZ 36 [AESZ], Hodge divisors $L(1,-1,0)$, $L(1,0,1)$ of [GGKP, §3] | $t=-1/64$ | $f\oplus E$, $f$ the weight-4 newform of level 96 with $a_3=3$, $a_5=2$, $a_7=12$; $E$ the Legendre fibre at $\lambda=-1$ (CM by $\mathbb Q(i)$) [GGKP, §3.7] | $\varpi_0=4L(f,2)/\pi^2$, $\mathrm{Re}\,\varpi_1=-32L(f,3)/\pi^2=-\tfrac23L(f,1)$ |

Here $g_j$ is the coefficient of $\varepsilon^j$ in $\sum_nA_n(\varepsilon)z^n$, with $A_n(\varepsilon)=((\tfrac12+\varepsilon)_n/(1+\varepsilon)_n)^4$ for the first family and the Frobenius coefficients of its operator for the second; at the product points $\varphi_1=g_1+g_0\log z$ is the single complex number behind both survivors. For AESZ 36, $\varpi_k=[\varepsilon^k]\,t^\varepsilon\sum_nA_n(\varepsilon)t^n$ are the Frobenius periods of its operator $\theta^4-2^4t(2\theta+1)^2(3\theta^2+3\theta+1)+2^9t^2(2\theta+1)^2(2\theta+3)^2$, continued along the negative axis; the two relations are $19B_0-24B_1+48B_2=0$, $6B_0-B_1+48B_3-132B_4=0$ in $B=(\varpi_0,\varpi_1/2\pi i,\varpi_2/(2\pi i)^2,\varpi_3/(2\pi i)^3,\zeta(3)\varpi_0/(2\pi i)^3)$, so the point is rank two over $\mathbb Q$ in the coordinate $t$; $f$ is fixed by the truncations $\sum_{n<p}A_n(-1/64)^n\equiv a_p(f)\pmod p$ at the 32 primes $5\le p\le139$, unique among the rational newforms of levels dividing $2^8\cdot3^3$; both names hold to 420 digits (`r5_epl:hodge`). As at a rank-two point over $\mathbb Q$ [CdOEvS] the survivors are periods of $f$ alone and $E$ does not enter. All ten survivors are named by the factors; at the product points none is a value $L(f,j)/\pi^j$ of a weight-4 newform of level dividing 256 or a value of $L(g\otimes h,s)$ (preprint hilbert_1sf.md, Remark 4.3), and no fixed point with a non-modular fibre has been found. The fold points $w=\pm1$ of the first family are the instance $A\ast A$ of the involution rule of [GGKP, Appendix A, Table 2]. Two further points of that table are rank two in the same sense, with two relations over $\mathbb Q$ each: AESZ 100 ($a\ast a$) at $z=1/8$ and AESZ 105 ($a\ast d$) at $z=i/16$, the latter although the point lies over $\mathbb Q(i)$ (`r5_epl:hodge`). Their names are not computed: at $z=i/16$ neither survivor is in the $\mathbb Q(i)$-span of $L(g,1)L(h,1)/\pi^k$ and its conjugate ($k\le2$) for the weight-3 newforms $g$ with character $\chi_{-4}$ of levels dividing 64, 288, 576 and the curves $y^2=x^3-Dx$ of conductor up to 2304 (height $10^6$), and at $z=1/8$ the truncations match $\pm a_p$ of no rational weight-4 newform of level at most 1200 (VAULT V210). Which survivor carries a name is decided by the modular factors of the fibre, not by the sign of the fold, and not by the sign of the functional equation of the fibre: at $\gamma^2=2$ the root number of $L(g\otimes h,s)$ is $-1$ and no derivative enters (Remark 7.7).

**Remark 7.7** (the twist takes the place). At the crossing point of the second threefold $L(f,2)=0$ by the sign of the functional equation, and $L'(f,2)$ does not enter (no relation over the span of $L'(f,2)/\pi^k$, $\log2\,L'(f,2)/\pi^k$, $L(f,3)/\pi^k$, $\log2\,L(f,3)/\pi^k$, $k=2,3$; 820 digits): the critical value removed by the sign is replaced by a critical value of the twist $f\otimes\chi_{-4}$ (level 32, $a_3=+8$), which the Hasse–Witt invariant of the operator already carries. At $\gamma^2=2$ the fibre lies over $\mathbb{Q}(\sqrt2)$ but its motive is defined over $\mathbb{Q}$; $L(g\otimes h,s)$ has conductor 4096 and root number $-1$, so $L(g\otimes h,2)=0$; both survivors are nevertheless products of critical values of the factors (265 digits), and $L'(g\otimes h,2)$ names neither.

**Remark 7.8** (the published angles). **[COMPUTED]** (`r5_epl:anc`) Seven ancillary files of the published conservative angle (arXiv 2210.05541, 2112.10750, 2101.07254, 2106.08276, 2112.11296, 2403.04853, 2403.07781) contain no constant outside the expected span. At 4PM the angle lies in the span of $1$, $\pi^2$, the multiple polylogarithms of weight $\le2$ in $x$, $\gamma=(x+1/x)/2$, on the letters $0,\pm1,\pm i$, and the three products $K^2$, $EK$, $E^2$ of one Legendre curve of modulus $(\gamma-1)/(\gamma+1)$. These enter through a quadratic form of rank 2 in $(E,K)$. At 5PM-1SF the same letters appear up to weight 3 with the same curve. The letters are fourth roots of unity. None of the files contains a quantum ($\hbar^1$) piece.

## Appendix A. Reproduction

### A.1 Claims and checks

| claim | status | check | time |
|:--|:--|:--|:--|
| Thm. 2.1, 2.2 | proved | `fold_count`, `fold_count:weight`, `fold_count:classes` | seconds |
| Thm. 3.1, 3.3, Rem. 3.5 | proved | `fold_weight_level:joint` | 15 min |
| Thm. 3.2, Prop. 4.1 | proved | `fold_weight_level:exact`, `fold_weight_level:exact2` | 14 min, 15 min |
| §5.2 entries, levels 10, 15, 22 | computed | `lambda_incomplete:heldout` | 5 min |
| §5.2 entries, levels 21, 26, 30, 42, 66, 70, 78 | computed | `lambda_incomplete:heldout,L` | 5 to 40 min |
| §5.2 full counts, §5.3 | computed | `fold_weight_level` | 8 min |
| §5.4 | computed | `fold_weight_level:exact2` (exact), `fold_weight_level:w6` (observations) | 15 min, 5 min |
| Thm. 3.6, §5.5, §5.6 T1 | proved, computed | `fold_weight_level:exact3` | 10 min |
| §5.6 T2 | computed | `fold_weight_level:twist` | 10 min |
| §5.6 T3 | computed | `fold_weight_level:scan` | 10 min |
| Thm. 3.7, §5.6 T4, T5 | proved, computed | `fold_weight_level:shift` | 15 min |
| Thm. 3.8, Cor. 3.9 | proved | the proofs PR.A57.13 to PR.A57.21; the checks of the rows above | — |
| §5.6 T6, T7 | computed | `fold_weight_level:every` | 10 min |
| §5.6 T8 | computed | `fold_weight_level:every8` | 10 min |
| §5.6 T9 | computed | `fold_weight_level:every10` | 10 min |
| §5.6 T10 to T13, Ex. 3.11 | computed | `fold_weight_level:every6p` | 5 min |
| §5.6 T14 | computed | `r5_w12` (`:observe` recomputes) | 2 min |
| §5.6 T16 | computed | `r7:w6` | 60 min |
| §5.6 Remark (g) | computed | `fold_weight_level:span5` | 2 min |
| Rem. 7.6 | computed | `r5_epl:cy3`, `r5_epl:cy3gh`, `r5_epl:cy3p`, `r5_epl:p75`, `r5_epl:p75g1`, `r5_epl:hodge` | 3 min, 1 min, 1 min, 10 s, 20 s, 1.5 min |
| Rem. 7.7 | computed | `r5_epl:cy3p`, `r5_epl:cd`, `r5_epl:p75` | 1 min, 10 s, 10 s |
| Rem. 7.8 | computed | `r5_epl:anc` | 1 min (network) |
| Appendix B | data | the reader below | seconds |
| §6 (moved) | — | see [EP], Appendix A | — |

### A.2 Records

The predictions, observations and exact solutions of §5 are recorded verbatim in `VAULT.txt` entries V139 and V140 (parts 1 to 9); the proofs are blocks PR.A57.13 to PR.A57.19 of `PROOFS.txt`; the rows of §5.5 and of §5.6 T1 are in V140 part 10, T2 in part 11, T3 in part 12, T4 and T5 in part 13, T6 and T7 in part 14, T8 in part 15, T9 in part 16, T10 in part 17, T11 in part 18, T12 in part 19, T13 and Remark (g) in part 20, and T14 in V142 part 5.

## Appendix B. Data

Every special point of §5.2, §5.4 and §5.5, one row each. *wt*: weight; *a₂,a₃*: the first coefficients of the newform; *Q*: the involution $W_Q$ that fixes the point; *form*: the reduced form $[A,B,C]$ of the point, $e=(-B+\sqrt{B^2-4AC})/2A$; *entries*: the value and gradient pattern (p named, f free), observed and exact; *full*: the free count, observed and exact; *joint*: joint traces (Theorem 3.1); *all*: all folds (Theorem 3.2), where it was run; — where not computed. Weight 4: observations at 800 to 1400 digits with the twisted span (§5.1); weights 6, 8: at 800 digits. **[DATA]**

| wt | N | a₂,a₃ | Q | D | form | entries obs. | entries joint | entries all | full obs. | full joint | full all |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| 4 | 10 | 2,-8 | 5 | -20 | [10,110,303] | pf | pf | pf | — | 2 | 2 |
| 4 | 10 | 2,-8 | 5 | -20 | [30,110,101] | pf | pf | pf | — | 2 | 2 |
| 4 | 10 | 2,-8 | 10 | -40 | [10,240,1441] | fp | fp | fp | — | 1 | 1 |
| 4 | 10 | 2,-8 | 10 | -40 | [70,220,173] | fp | fp | fp | — | 1 | 1 |
| 4 | 15 | 1,3 | 5 | -20 | [15,110,202] | pf | pf | pf | — | 4 | 4 |
| 4 | 15 | 1,3 | 5 | -20 | [30,110,101] | pf | pf | pf | — | 4 | 4 |
| 4 | 15 | 1,3 | 15 | -60 | [120,330,227] | fp | fp | fp | — | 1 | 1 |
| 4 | 15 | 1,3 | 15 | -60 | [15,360,2161] | fp | fp | fp | — | 1 | 1 |
| 4 | 15 | 1,3 | 15 | -15 | [15,165,454] | fp | fp | fp | — | 1 | 1 |
| 4 | 15 | 1,3 | 15 | -15 | [30,165,227] | fp | fp | fp | — | 1 | 1 |
| 4 | 15 | 3,-3 | 5 | -20 | [15,110,202] | fp | fp | fp | — | 2 | 2 |
| 4 | 15 | 3,-3 | 5 | -20 | [30,110,101] | fp | fp | fp | — | 2 | 2 |
| 4 | 15 | 3,-3 | 15 | -60 | [120,330,227] | fp | fp | fp | — | 1 | 1 |
| 4 | 15 | 3,-3 | 15 | -60 | [15,360,2161] | fp | fp | fp | — | 1 | 1 |
| 4 | 15 | 3,-3 | 15 | -15 | [15,165,454] | fp | fp | fp | — | 1 | 1 |
| 4 | 15 | 3,-3 | 15 | -15 | [30,165,227] | fp | fp | fp | — | 1 | 1 |
| 4 | 21 | -3,-3 | 3 | -12 | [21,66,52] | pp | pp | pp | 1 | 1 | 1 |
| 4 | 21 | -3,-3 | 3 | -3 | [21,33,13] | pp | pp | pp | — | 1 | 1 |
| 4 | 21 | -3,-3 | 21 | -84 | [21,504,3025] | pf | pf | pf | 2 | 2 | 2 |
| 4 | 21 | -3,-3 | 21 | -84 | [42,462,1271] | pf | pf | pf | 2 | 2 | 2 |
| 4 | 21 | 4,-3 | 3 | -12 | [21,66,52] | fp | fp | fp | 1 | 1 | 1 |
| 4 | 21 | 4,-3 | 3 | -3 | [21,33,13] | fp | fp | fp | — | 1 | 1 |
| 4 | 21 | 4,-3 | 21 | -84 | [21,504,3025] | fp | fp | fp | 1 | 1 | 1 |
| 4 | 21 | 4,-3 | 21 | -84 | [42,462,1271] | fp | fp | fp | 1 | 1 | 1 |
| 4 | 22 | -2,-7 | 2 | -8 | [22,28,9] | pp | pp | pp | — | 1 | 1 |
| 4 | 22 | -2,-7 | 11 | -44 | [44,242,333] | pf | pf | pf | — | 4 | 4 |
| 4 | 22 | -2,-7 | 11 | -11 | [11,121,333] | pf | pf | pf | — | 2 | 2 |
| 4 | 22 | -2,-7 | 11 | -11 | [33,121,111] | pf | pf | pf | — | 4 | 4 |
| 4 | 22 | -2,-7 | 22 | -88 | [22,528,3169] | pf | pf | pf | — | 2 | 2 |
| 4 | 22 | -2,4 | 2 | -8 | [22,28,9] | fp | fp | fp | — | 1 | 1 |
| 4 | 22 | -2,4 | 11 | -44 | [44,242,333] | fp | fp | fp | — | 2 | 2 |
| 4 | 22 | -2,4 | 11 | -11 | [11,121,333] | fp | fp | fp | — | 1 | 1 |
| 4 | 22 | -2,4 | 11 | -11 | [33,121,111] | fp | fp | fp | — | 2 | 2 |
| 4 | 22 | -2,4 | 22 | -88 | [22,528,3169] | fp | fp | fp | — | 1 | 1 |
| 4 | 22 | 2,1 | 2 | -8 | [22,28,9] | pf | pf | pf | — | 2 | 2 |
| 4 | 22 | 2,1 | 11 | -44 | [44,242,333] | pf | pf | pf | — | 4 | 4 |
| 4 | 22 | 2,1 | 11 | -11 | [11,121,333] | pf | pf | pf | — | 2 | 2 |
| 4 | 22 | 2,1 | 11 | -11 | [33,121,111] | pf | pf | pf | — | 4 | 4 |
| 4 | 22 | 2,1 | 22 | -88 | [22,528,3169] | fp | fp | fp | — | 1 | 1 |
| 4 | 26 | -2,3 | 13 | -52 | [26,286,787] | fp | fp | fp | 1 | 1 | 1 |
| 4 | 26 | -2,3 | 26 | -104 | [26,624,3745] | fp | fp | fp | 1 | 1 | 1 |
| 4 | 26 | -2,3 | 26 | -104 | [78,572,1049] | fp | fp | fp | — | 2 | 2 |
| 4 | 26 | 2,-1 | 13 | -52 | [26,286,787] | pf | pf | pf | 2 | 2 | 2 |
| 4 | 26 | 2,-1 | 26 | -104 | [26,624,3745] | fp | fp | fp | 1 | 1 | 1 |
| 4 | 26 | 2,-1 | 26 | -104 | [78,572,1049] | fp | fp | fp | — | 2 | 2 |
| 4 | 26 | 2,4 | 13 | -52 | [26,286,787] | pf | pf | pf | 2 | 2 | 2 |
| 4 | 26 | 2,4 | 26 | -104 | [26,624,3745] | fp | fp | fp | 1 | 1 | 1 |
| 4 | 26 | 2,4 | 26 | -104 | [78,572,1049] | fp | fp | fp | — | 2 | 2 |
| 4 | 30 | -2,3 | 5 | -20 | [30,110,101] | pf | pf | — | — | 2 | — |
| 4 | 30 | -2,3 | 6 | -24 | [30,144,173] | pf | pf | — | 2 | 2 | — |
| 4 | 30 | -2,3 | 15 | -60 | [120,330,227] | pp | fp | — | — | 1 | — |
| 4 | 30 | -2,3 | 15 | -15 | [15,165,454] | pp | pp | — | 0 | 0 | — |
| 4 | 30 | -2,3 | 15 | -15 | [30,165,227] | pp | pp | — | — | 1 | — |
| 4 | 30 | -2,3 | 30 | -120 | [30,720,4321] | fp | fp | — | 1 | 1 | — |
| 4 | 30 | 2,3 | 5 | -20 | [30,110,101] | fp | fp | fp | — | 1 | 1 |
| 4 | 30 | 2,3 | 6 | -24 | [30,144,173] | pp | pp | pp | 1 | 1 | 1 |
| 4 | 30 | 2,3 | 15 | -60 | [120,330,227] | pf | pf | — | — | 2 | — |
| 4 | 30 | 2,3 | 15 | -15 | [15,165,454] | pf | pf | pf | 2 | 2 | 2 |
| 4 | 30 | 2,3 | 15 | -15 | [30,165,227] | pf | pf | pf | — | 2 | 2 |
| 4 | 30 | 2,3 | 30 | -120 | [30,720,4321] | fp | fp | — | 1 | 1 | — |
| 4 | 42 | 2,-3 | 3 | -3 | [21,33,13] | pp | pp | — | — | 0 | — |
| 4 | 42 | 2,-3 | 6 | -24 | [42,96,55] | pf | pf | — | — | 2 | — |
| 4 | 42 | 2,-3 | 14 | -56 | [42,308,565] | fp | fp | — | 2 | 2 | — |
| 4 | 42 | 2,-3 | 21 | -84 | [42,462,1271] | pf | pf | — | 2 | 2 | — |
| 4 | 42 | 2,-3 | 42 | -168 | [42,1008,6049] | fp | fp | — | 1 | 1 | — |
| 4 | 42 | 2,3 | 3 | -3 | [21,33,13] | pf | pf | pf | — | 2 | 2 |
| 4 | 42 | 2,3 | 6 | -24 | [42,96,55] | fp | fp | fp | — | 1 | 1 |
| 4 | 42 | 2,3 | 14 | -56 | [42,308,565] | pf | pf | — | 4 | 4 | — |
| 4 | 42 | 2,3 | 21 | -84 | [42,462,1271] | pf | pf | — | 2 | 2 | — |
| 4 | 42 | 2,3 | 42 | -168 | [42,1008,6049] | fp | fp | — | 1 | 1 | — |
| 4 | 66 | -2,3 | 6 | -24 | [66,96,35] | pf | pf | — | — | 2 | — |
| 4 | 66 | -2,3 | 11 | -11 | [33,121,111] | pf | pf | — | — | 4 | — |
| 4 | 66 | -2,3 | 33 | -132 | [66,726,1997] | fp | fp | — | 1 | 1 | — |
| 4 | 66 | -2,3 | 66 | -264 | [66,1584,9505] | fp | fp | — | 1 | 1 | — |
| 4 | 66 | 2,-3 | 6 | -24 | [66,96,35] | pf | pf | — | — | 2 | — |
| 4 | 66 | 2,-3 | 11 | -11 | [33,121,111] | pf | pf | — | — | 4 | — |
| 4 | 66 | 2,-3 | 33 | -132 | [66,726,1997] | pf | pf | — | 2 | 2 | — |
| 4 | 66 | 2,-3 | 66 | -264 | [66,1584,9505] | fp | fp | — | 1 | 1 | — |
| 4 | 70 | -2,-1 | 5 | -20 | [70,90,29] | pp | pp | — | — | 1 | — |
| 4 | 70 | -2,-1 | 10 | -40 | [70,220,173] | pp | pp | — | — | 1 | — |
| 4 | 70 | -2,4 | 5 | -20 | [70,90,29] | pf | pf | — | — | 2 | — |
| 4 | 70 | -2,4 | 10 | -40 | [70,220,173] | pf | pf | — | — | 2 | — |
| 4 | 70 | -2,4 | 14 | -56 | [70,308,339] | pf | pf | — | — | 4 | — |
| 4 | 70 | -2,4 | 35 | -140 | [140,770,1059] | fp | fp | — | — | 2 | — |
| 4 | 70 | -2,4 | 35 | -35 | [35,385,1059] | fp | fp | — | 1 | 1 | — |
| 4 | 70 | -2,4 | 70 | -280 | [70,1680,10081] | fp | fp | — | 1 | 1 | — |
| 4 | 70 | 2,5 | 5 | -20 | [70,90,29] | pf | pf | — | — | 2 | — |
| 4 | 70 | 2,5 | 10 | -40 | [70,220,173] | pp | pp | — | — | 1 | — |
| 4 | 70 | 2,5 | 14 | -56 | [70,308,339] | pf | pf | — | — | 4 | — |
| 4 | 70 | 2,5 | 35 | -140 | [140,770,1059] | pf | pf | — | — | 4 | — |
| 4 | 70 | 2,5 | 35 | -35 | [35,385,1059] | pf | pf | — | 2 | 2 | — |
| 4 | 70 | 2,5 | 70 | -280 | [70,1680,10081] | fp | fp | — | 1 | 1 | — |
| 4 | 70 | 2,7 | 5 | -20 | [70,90,29] | fp | fp | — | — | 1 | — |
| 4 | 70 | 2,7 | 10 | -40 | [70,220,173] | pf | pf | — | — | 2 | — |
| 4 | 70 | 2,7 | 14 | -56 | [70,308,339] | fp | fp | — | — | 2 | — |
| 4 | 70 | 2,7 | 35 | -140 | [140,770,1059] | pf | pf | — | — | 4 | — |
| 4 | 70 | 2,7 | 35 | -35 | [35,385,1059] | pf | pf | — | 2 | 2 | — |
| 4 | 70 | 2,7 | 70 | -280 | [70,1680,10081] | fp | fp | — | 1 | 1 | — |
| 4 | 78 | -2,-3 | 26 | -104 | [78,572,1049] | fp | fp | — | — | 2 | — |
| 4 | 78 | -2,-3 | 39 | -39 | [39,429,1180] | fp | fp | — | 1 | 1 | — |
| 4 | 78 | -2,-3 | 39 | -39 | [78,429,590] | fp | fp | — | — | 2 | — |
| 4 | 78 | -2,-3 | 78 | -312 | [78,1872,11233] | fp | fp | — | 1 | 1 | — |
| 4 | 78 | 2,-3 | 26 | -104 | [78,572,1049] | fp | fp | — | — | 2 | — |
| 4 | 78 | 2,-3 | 26 | -104 | [78,572,1049] | pf | pf | — | — | 4 | — |
| 4 | 78 | 2,-3 | 39 | -39 | [39,429,1180] | pf | pf | — | 2 | 2 | — |
| 4 | 78 | 2,-3 | 39 | -39 | [39,429,1180] | fp | fp | — | 1 | 1 | — |
| 4 | 78 | 2,-3 | 39 | -39 | [78,429,590] | pf | pf | — | — | 4 | — |
| 4 | 78 | 2,-3 | 39 | -39 | [78,429,590] | fp | fp | — | — | 2 | — |
| 4 | 78 | 2,-3 | 78 | -312 | [78,1872,11233] | fp | fp | — | 1 | 1 | — |
| 4 | 78 | 2,-3 | 78 | -312 | [78,1872,11233] | pf | pf | — | 2 | 2 | — |
| 4 | 78 | 2,3 | 26 | -104 | [78,572,1049] | pf | pf | — | — | 4 | — |
| 4 | 78 | 2,3 | 39 | -39 | [39,429,1180] | pf | pf | — | 2 | 2 | — |
| 4 | 78 | 2,3 | 39 | -39 | [78,429,590] | pf | pf | — | — | 4 | — |
| 4 | 78 | 2,3 | 78 | -312 | [78,1872,11233] | fp | fp | — | 1 | 1 | — |
| 6 | 6 | 4,-9 | 2 | -8 | [6,44,81] | — | — | — | 2 | 2 | 2 |
| 6 | 6 | 4,-9 | 3 | -12 | [12,66,91] | — | — | — | 2 | 3 | 2 |
| 6 | 6 | 4,-9 | 3 | -3 | [3,33,91] | — | — | — | 2 | 2 | 2 |
| 6 | 6 | 4,-9 | 6 | -24 | [30,144,173] | — | — | — | 2 | 2 | 2 |
| 6 | 6 | 4,-9 | 6 | -24 | [6,144,865] | — | — | — | 2 | 2 | 2 |
| 6 | 14 | -4,10 | 7 | -7 | [14,77,106] | — | — | — | 2 | 2 | 2 |
| 6 | 14 | -4,10 | 7 | -7 | [7,77,212] | — | — | — | 2 | 2 | 2 |
| 6 | 14 | -4,10 | 14 | -56 | [14,336,2017] | — | — | — | 2 | 2 | 2 |
| 6 | 14 | -4,10 | 14 | -56 | [42,308,565] | — | — | — | 2 | 2 | 2 |
| 6 | 14 | 4,8 | 7 | -7 | [14,77,106] | — | — | — | 3 | 3 | 3 |
| 6 | 14 | 4,8 | 7 | -7 | [7,77,212] | — | — | — | 2 | 2 | 2 |
| 6 | 14 | 4,8 | 14 | -56 | [14,336,2017] | — | — | — | 2 | 2 | 2 |
| 6 | 14 | 4,8 | 14 | -56 | [42,308,565] | — | — | — | 2 | 2 | 2 |
| 8 | 6 | 8,27 | 2 | -8 | [6,44,81] | — | — | — | 4 | 4 | 4 |
| 8 | 6 | 8,27 | 3 | -12 | [12,66,91] | — | — | — | 2 | 4 | 2 |
| 8 | 6 | 8,27 | 3 | -3 | [3,33,91] | — | — | — | 2 | 2 | 2 |
| 8 | 6 | 8,27 | 6 | -24 | [30,144,173] | — | — | — | 3 | 3 | 3 |
| 8 | 6 | 8,27 | 6 | -24 | [6,144,865] | — | — | — | 3 | 3 | 3 |
| 8 | 14 | -8,-82 | 7 | -7 | [14,77,106] | — | — | — | 3 | 3 | 3 |
| 8 | 14 | -8,-82 | 7 | -7 | [7,77,212] | — | — | — | 3 | 3 | 3 |
| 8 | 14 | -8,-82 | 14 | -56 | [14,336,2017] | — | — | — | 3 | 3 | 3 |
| 8 | 14 | -8,-82 | 14 | -56 | [42,308,565] | — | — | — | 3 | 3 | 3 |
| 8 | 14 | 8,-66 | 7 | -7 | [14,77,106] | — | — | — | 3 | 3 | 3 |
| 8 | 14 | 8,-66 | 7 | -7 | [7,77,212] | — | — | — | 2 | 2 | 2 |
| 8 | 14 | 8,-66 | 14 | -56 | [14,336,2017] | — | — | — | 4 | 4 | 4 |
| 8 | 14 | 8,-66 | 14 | -56 | [42,308,565] | — | — | — | 4 | 4 | 4 |

The scores of §5 follow from this table alone:

```python
# score Appendix B: save this note as fold_law.md, then run this
import re
rows = [l.split('|')[1:-1] for l in open('fold_law.md') if re.match(r'\| [468] \| \d+ \| -?\d+,-?\d+ \|', l)]
ent = [(r[6].strip(), r[7].strip()) for r in rows if r[6].strip() != '—']
full = [(r[9].strip(), r[10].strip(), r[11].strip()) for r in rows if r[9].strip() != '—']
print(len(rows), 'rows')
print('entries, joint traces:', sum(o == j for o, j in ent), 'of', len(ent))
print('full counts, joint traces:', sum(o == j for o, j, a in full), 'of', len(full))
print('full counts, all folds where run:', sum(o == a for o, j, a in full if a != '—'), 'of', sum(a != '—' for o, j, a in full))
```

## References

[GC] The second-self-force K3 sector of 5PM black-hole scattering over $X_0(6)$, companion preprint (`preprint/gravity_core.md`), Draft, 26 December 2026.

[EP] One free number per odd Fricke point: the period of $\tau E_4\,d\tau$ at CM points, companion note (`preprint/eisenstein_period.md`), Draft, 28 December 2026.

[AESZ] G. Almkvist, C. van Enckevort, D. van Straten, W. Zudilin, Tables of Calabi–Yau equations, arXiv:math/0507430.

[CdOEvS] P. Candelas, X. de la Ossa, M. Elmi, D. van Straten, A one parameter family of Calabi–Yau manifolds with attractor points of rank two, JHEP 10 (2020) 202, arXiv:1912.06146.

[GGKP] I. Gaiur, V. Golyshev, M. Kerr, E. Pichon-Pharabod, Hodge points from two-parameter Calabi–Yau motives, arXiv:2612.08930 (December 2026).

[MB] Rank-two attractor of the mirror bicubic at $\lambda=\sqrt{-2}$ (factors 54.4.a.c ⊗ 54.2.a.a), arXiv:2611.30234; not computed in this note.

[PARI] The PARI Group, PARI/GP (`mfinit`, `lfunmf`, `qflll`).

[FLINT] FLINT and python-flint (`nmod_mat`).
