# Forecasts decided by outside measurements and calculations: the flavour rows, the sixth post-Minkowskian angle, one lattice observable and the gravitational constant

[Author]

Draft, 2 January 2027

**Abstract.** This note lists the statements of the corpus whose outcome will be decided by data that others will measure or publish: flavour parameters at JUNO, DUNE, Hyper-Kamiokande, LHCb, Belle II and in cosmology; the transcendental content of the conservative angle of black-hole scattering at sixth post-Minkowskian order (6PM), which has not been computed; the integrated quantum metric of a tuned honeycomb lattice; and the value of the gravitational constant implied by a dressed reading of $2^{127}$. Each entry gives the value, its status, the current data where they exist, the measurement or calculation that decides it and the outcome that would refute it. Statements decided by the corpus's own computations and proofs are not forecasts and live in the companion notes; §6 says where each earlier entry of this note went.

## 1 Conventions

Status words: PROVED, COMPUTED, CITED, OPEN, DEAD; READING marks a value read from the theory's objects without a derivation. "Named" means: in the span, over the field of the data, of rational numbers, critical $L$-values $L(g,j)/\pi^j$ of the forms of the sector, CM data and $\zeta(2k-1)/\pi^{2k-1}$; $J(y)=\int_i^{iy}\tau E_4(\tau)\,d\tau$ (suitably normalized) is the one unnamed number per CM point in weight 4 ([EP]). Pulls are against the data as read on 1 January 2027 (SKELETON F1–F9). Shelf pointers (SK, PR, VA, CHECKS) refer to the corpus files; `r5_register` recomputes every value of §2 from its closed form.

## 2 Flavour

| row | value | data on 1 January 2027 | decided by | refuted by |
|---|---|---|---|---|
| $\sin^2\theta_{12}$ | $25/81=0.308642$ | JUNO 207.2 d: $0.3036\pm0.0064$ ($-0.79\sigma$) | JUNO, data since 26 August 2025, six-year precision | a value outside $0.3006$–$0.3166$ |
| $\sin^2\theta_{13}$ | $25/1134=0.022046$ (ratio 14 to $\sin^2\theta_{12}$) | NuFIT 6.1: $+0.76\sigma$ | JUNO with the reactor $\theta_{13}$ | more than $3\sigma$ from 14 in the ratio |
| $\Delta m^2_{31}/\Delta m^2_{21}$ | $(1+\sqrt2)^4=33.97056$ | JUNO 207.2 d, normal ordering: $33.96\pm0.50$ ($-0.02\sigma$) | JUNO | more than $3\sigma$ from $33.97$ once $\sigma\le0.2$ |
| $\sin^2\theta_{23}$ | $7/15=0.466667$, lower octant | NuFIT 6.1: $+0.24\sigma$ | Hyper-Kamiokande (data from 2028), DUNE (beam in the early 2030s) | the upper octant at $3\sigma$, or more than $3\sigma$ from $7/15$ once $\sigma\le0.01$ |
| $\delta_{\rm PMNS}$ | $242.42^\circ$ ($\tan^2\delta=11/3$); alternative $232.24^\circ$ ($\tan^2\delta=5/3$) | NuFIT 6.1: $-1.17\sigma$ | DUNE, Hyper-Kamiokande; separating the two values at $3\sigma$ needs $\sigma(\delta)\le3.4^\circ$ | a value outside both branches |
| $\gamma_{\rm CKM}$ | $61.874^\circ$ ($\cos2\gamma=-\sin\theta_{12}$); alternative $\arctan\sqrt5=65.905^\circ$ | LHCb $63.2^{+2.3}_{-2.2}$ ($-0.6\sigma$), HFLAV $66.4^{+2.8}_{-3.0}$, UTfit $65.7\pm2.5$ ($-1.5\sigma$) | LHCb Upgrade II ($\sigma\approx0.3^\circ$ at 300 fb$^{-1}$, collisions from 2036); Belle II ($1.0^\circ$ at 50 ab$^{-1}$, by 2042) | outside $61.87^\circ\pm1^\circ$ |
| $\sin2\beta$ | $1/\sqrt2$ | $0.708\pm0.011$ ($+0.08\sigma$) | Belle II, LHCb Upgrade II | more than $3\sigma$ from $0.7071$ |
| direct $\alpha$ | $95.63^\circ$ ($180^\circ-\beta-\gamma$) | HFLAV $84.1^{+4.5}_{-3.8}$ ($+2.6\sigma$), UTfit $95.0\pm8.0$ ($+0.1\sigma$) | Belle II isospin analyses ($0.6^\circ$ at 50 ab$^{-1}$) | outside $95.6^\circ\pm3^\circ$ |
| the CKM row as a whole | apex $(\bar\rho,\bar\eta)=(0.18127,0.33913)$ | $\Delta\chi^2=6.3$ for 2 dof ($2.0\sigma$) against the Standard-Model unitarity fit with UTfit Summer 2025 inputs | the same, with lattice $\xi$ and $|V_{cb}|$ | more than $3\sigma$ |
| Koide phase | $2/9$ at pole masses | $0.4\sigma$ (PDG pole masses) | the $\tau$ mass (BESIII, Belle II) | more than $3\sigma$ from $2/9$ |
| $m_1$, $\Sigma m_\nu$ | $0$, $58.69\pm0.31$ meV | DESI DR2 with ΛCDM: $\Sigma m_\nu<64.2$ meV (95%) | cosmology, the mass ordering | the inverted ordering at $3\sigma$, or $\Sigma m_\nu>70$ meV at $3\sigma$ |

Sources of the data: JUNO arXiv:2609.37895; NuFIT 6.1 (November 2025) arXiv:2601.09791; LHCb arXiv:2611.26449; the $\sin2\beta$ average with LHCb Run 2 arXiv:2310.17515; DESI DR2 arXiv:2503.14744. Sources of the schedules: the JUNO start of data taking (JINR, 26 August 2025); Hyper-Kamiokande, aiming at data in 2028 (PoS 516 (2025) 010); DUNE, beam in the early 2030s (arXiv:2512.20470); LHCb Upgrade II, Long Shutdown 4 from late 2033 to spring 2036 (LHCb Upgrade II Scoping Document, CERN EP newsletter); Belle II, 50 ab$^{-1}$ by 2042 with the interaction-region upgrade and $\sigma(\beta)=0.3^\circ$, $\sigma(\alpha)=0.6^\circ$, $\sigma(\gamma)=1.0^\circ$, against $0.08^\circ$ and $0.3^\circ$ for LHCb Upgrade II (arXiv:2503.24346, Table 3).

**The CKM row** **[COMPUTED]** (`ckm_row_fit`; SKELETON F7). The row fixes the apex at $R_u(\cos\gamma,\sin\gamma)$ with $R_u=\sin\beta/\sin\alpha=0.384535$, $R_t=\sin\gamma/\sin\alpha=0.886185$. With the UTfit Summer 2025 inputs, $\Delta m_d/\Delta m_s$ with $\xi=1.216(16)$ and $\varepsilon_K$ (4.6% theory error), the Standard-Model fit has $\chi^2=3.3$ for 4 dof at $(0.160,0.348)$ and the row $\chi^2=9.6$ with $\lambda$, $A$ free: $\Delta\chi^2=6.3$, $p=0.043$. The largest pulls are $R_t$ ($-1.5$), $\varepsilon_K$ ($-1.3$), $|V_{cb}|$ ($+1.7$) and $\gamma$ ($-1.5$); tree-level constraints alone give $1.0\sigma$, loop-level alone $2.2\sigma$, and HFLAV's $\gamma$ and $\alpha$ give $2.9\sigma$.

**The two forks.** The alternatives are independent: both junction packages $(462;14,33)$ and $(210;14,15)$ carry the quark room 14 and read $\gamma=61.874^\circ$; the alternative $65.905^\circ$ is the room $(1,5)$ of FR.F4. Joint $\chi^2$ against HFLAV $\gamma$ and NuFIT 6.1 $\delta$: $3.99$ $(61.87^\circ,242.42^\circ)$, $3.23$ $(61.87^\circ,232.24^\circ)$, $1.40$ $(65.91^\circ,242.42^\circ)$, $0.64$ $(65.91^\circ,232.24^\circ)$; with LHCb $\gamma$ the $\gamma$ terms are $0.36$ and $1.39$.

**The atmospheric angle** **[PROVED]** from the reading $\tan\theta_{23}=\tanh a$: $\theta_{23}=\tfrac12\,{\rm gd}(2a)$, so $45^\circ-\theta_{23}=\tfrac12\,{\rm gd}((2a)^*)$ with $\sinh(2a)^*\sinh2a=1$, the Kramers–Wannier dual of $2a$. With $\sinh2a=4\sqrt{14}$ the deviation is $\tfrac12\arctan(1/(4\sqrt{14}))=1.9113^\circ$ and $\sin^2\theta_{23}=7/15$.

**The mass scheme of the Koide row** **[COMPUTED]**. With the pole masses $m_e=0.51099895$, $m_\mu=105.6583755$, $m_\tau=1776.93$ MeV the phase is $0.22223939$, $0.4\sigma$ from $2/9$; with the running masses at $M_Z$ (arXiv:2009.04851) it is $0.21327666$, $67\sigma$ away, and $Q=0.667824$. The row therefore holds in the pole scheme, which the theory does not derive. On the fixed function family of the flavour reading (`r5_epl:bij`), the six rows Koide, $\theta_{12}$, $\theta_{13}$, $\gamma$, R4 and the splitting ratio admit one assignment, at $t=7/2$ among the 3975 points $t=|z(k)|$ of height at most 60, and the Koide row sets the window $[3.49886,3.50047]$ at $1\sigma$; without it six points survive in $[3.4074,3.5123]$.

**What the rows cover.** Of the 26 measured parameters of the Standard Model with massive neutrinos the rows read 10: the four PMNS parameters, $m_1=0$ and the splitting ratio, the two Koide numbers, and $\gamma$, $\beta$. They do not read the quark masses, the Wolfenstein $\lambda$ and $A$, the gauge couplings, $\theta_{\rm QCD}$, the Higgs mass and vacuum value, the absolute mass scales or the Majorana phases (SKELETON F11).

**G8** (the generation count). **[READING, no mechanism]** The nontrivial special points of the hub $X_0(6)^+$ that carry unnamed constants are three: the static point ($D=-8$), the crossing ($D=-12$) and the conifold ($D=-24$, two classes), with fold counts $1,1,2$ (SKELETON A57, A62). Read as the number of fermion generations, the reading is refuted by a fourth sequential generation.

## 3 The sixth post-Minkowskian angle

These statements concern a calculation that has not been published. Each part rests on results proved or computed at 5PM, with the pointers given; the forecast is that the same structure holds at 6PM.

**G12** (the 6PM conservative angle; merges the earlier G1, G2, G5, G10, G11). **[OPEN forecast; the bounds PROVED]**
(a) Geometry: the non-polylogarithmic functions of the 6PM conservative angle have period geometries whose singular sets on the $\gamma$-line lie in $\{\infty,0,3\}$ and avoid $\gamma=\pm1$; families singular at $\gamma=\pm1$ occur only in dissipative and radiated observables. At 5PM this holds on the complete impulse of [B] (Observation I.3.1 of [X6]).
(b) Count: at each special point of the geometry (a CM point fixed by an Atkin–Lehner involution of its base curve) the number of unnamed real constants is the fold-law bound: for $\mathrm{Sym}^2$ (K3) data, 0 on the sign with two equations and 1 on the other; for $\mathrm{Sym}^3$ or $\mathrm{Sp}(4)$ data, two equations on either sign; for Eisenstein data of weight $2k$ at a real Fricke point, $k-2$ on the sign that is closed at weight 4 and $k-1$ on the other, with the CM datum named. The bounds are Theorem 3.8 of [FL] and Proposition 2.14 of [EP]; equality is Conjecture 3.10 of [FL]. At weight 4 the count is $0$, the rigidity of the 5PM conservative angle ([GC] §4); if the 6PM Eisenstein data have weight 6 (the weight rising by two with each order, a reading), one unnamed number appears on the closed sign.
(c) Rational against named: at a real Fricke point the even-sign constant is a rational number, plus $c$ times the CM datum, plus the unnamed numbers of (b); $c$ vanishes exactly when the hub prime splits in the CM field ([GC] §5.2; at weight 4 the static point gives $\lambda=5$, the crossing point the named value $-5(1+3iL'(\chi_{-3},-1)/\pi)$). At weight 6: a split point gives a rational number and one unnamed number, an inert point a rational number, a named CM datum and one unnamed number.
(d) Type: every unnamed constant is, over the named data, a combination of the odd entries of the rows of $E_{2k}$ at CM points fixed by the geometry (the values of $J$ at $k=2$) and of periods of the fibre motives at non-CM fixed points of its involutions (the type of $g_1$, [FL] Remark 7.7). At weight 6 these entries are not values of $J$: at $i\sqrt2$ the two odd entries of the row of $E_6$ satisfy no relation with $J(\sqrt2)$, the weight-4 and the weight-6 named data (least heights $10^{48}$ at 1550 digits, $10^{53}$ at 1700; `r8:e14`, VAULT V208).
(e) Letters: the polylogarithmic letters in $x=\gamma-\sqrt{\gamma^2-1}$ are among $0,\pm1,\pm i$ and the roots of $x^2\pm x+1$, the alphabet of the 5PM-2SF basis ([GC] Proposition 4.2), with no conifold letter $x^2-6x+1$.
(f) If a 6PM conservative sector carries the operator AESZ34 at its attractor point $\varphi=-1/7$, its constants are named values of $14.4.a.a$ and $14a1$ (the modulus $v^*=7L(14.4.a.a,2)/(\pi L(14.4.a.a,1))$ is a ratio of two Deligne periods; SKELETON A61).
*Refuted by:* (a) a conservative 6PM function whose geometry is singular at $\gamma=\pm1$; (b) a special point whose published constants need another number of equations, or, at weight 6, a fixed point whose constants on the closed sign are all named (this refutes equality, not the bound); (c) a count that changes with the splitting, or a CM-datum term at a split point, or none at an inert one; (d), (e), (f) a constant or letter outside the stated spans.

**G6** (the Ramanujan–Nagell rung). **[READING, no mechanism]** The thresholds $8/7,16/7,32/7$ of AESZ34 are the first three solutions of $x^2+7=2^n$ (SKELETON A61). The next threshold of the form $2^n/7$ in a 6PM geometry, if one appears, is $128/7$; a ladder of this form that skips $128/7$ refutes the reading.

**G13** (the singular set). **[COMPUTED on [B]; forecast for 6PM]** Let $S=\{\infty,0,\pm1,\pm3,\pm\tfrac54\}$ on the $\sigma$-line: the cusp and the three elliptic points of $X_0(6)^+$ under the conservative map, on which $\gamma^2=\sigma^2$ is a Hauptmodul ($\gamma^2=\infty$, and $1,0,9$ at the fixed points of $W_2,W_3,W_6$), together with the cusps of $X_0(6)$ under the radiative maps $k=\pm2/(\sigma\mp1)$ ($\sigma=\infty,\pm1,\pm\tfrac54$). On the complete 5PM impulse of [B] the singular points of all period families (E, E±, K3±, K3′, the 1SF threefold) and the branch points of $r_\pm$ make up exactly $S$ ([X6] Proposition I.2.11). Forecast: every period family of the complete 6PM impulse has its singular points in $S$. Decided by the 6PM computation; refuted by one family singular at a point outside $S$. The kernel letters are outside the statement: they add $\sigma=\pm\tfrac12$, the fixed point $k=-4$ of $W_3$ on the radiative base, where E∓ has $j=0$ ([X6] Remark I.2.12). The first form of G13, the orbit of $\{\infty,1,0,9\}$ under the anharmonic group of the $\gamma^2$-line, fails at $\gamma^2=\tfrac{25}{16}$, and none of the anharmonic images $-8,\tfrac19,\tfrac89,\tfrac98,-\tfrac18$ of 9 occurs.

## 4 The honeycomb lattice

**L2** (the integrated quantum metric). **[PROVED reduction, COMPUTED value]** For the massive two-band honeycomb model with unit bonds, the Brillouin-zone mean of the trace of the quantum metric is a period of the pencil's fibre ([X6] Proposition II.4.2); at $\mu^2=1/7$ it is $0.471232060464664448942\ldots$, not $\pi^2$ times a rational. Decided by a measurement of the integrated quantum metric in a tuned honeycomb simulator; refuted by a value that departs from the formula beyond its error.

## 5 The gravitational constant

**P1** (the dressed Mersenne tower). **[READING, no mechanism]** With $\alpha_G=Gm_p^2/(\hbar c)$, the relation $\ln(\alpha_G\cdot2^{127})=2\alpha/3$ fixes $G=6.6742834\times10^{-11}\,\mathrm{m^3\,kg^{-1}\,s^{-2}}$ (the uncertainty from $m_p$ and $\alpha$ is below $10^{-9}$). Data on 2 January 2027: CODATA 2022 $6.67430(15)$, pull $+0.11$; NIST 2026 [N] $6.67387(38)$, pull $-1.09$; the determinations of the last decade spread by 250 ppm. Chance weight: over the fixed menu $k\alpha$ or $k\alpha/\pi$ with $k=p/q$ of height $\le10$, in the forms $e^x$ and $1+x$, a menu value lies as close as $2\alpha/3$ does to the CODATA value with probability 0.08 (0.29 if the neutron, the atomic mass unit, the hydrogen atom or the mean nucleon mass may replace $m_p$), and within the spread of the determinations with probability 0.87. The power $2^{127}$ is the prior reading $\hbar c/(Gm_p^2)\approx2^{127}+136$ of the combinatorial hierarchy [CH]. The same dressing does not reach $1/\alpha\approx137$ ($\ln(137.036/137)=0.036\alpha$). The electromagnetic self-energy $(\alpha/3)m_p=2.28$ MeV that the relation requires is not a measured quantity: published values are differences, $\delta m^{\rm QED}_{p-n}=0.58\pm0.16$ to $1.30\pm0.47$ MeV [GLR, WCM]. Decided by a determination of $G$ at 5 ppm or better whose value is confirmed by a second method; refuted by a value that departs from $6.6742834\times10^{-11}$ by more than three of its standard uncertainties. The forms $e^x$ and $1+x$ differ by 12 ppm and are separated at that precision. CHECKS `dressed_tower`, VAULT V209, SHADOW sh.TOWER1.

## 6 Where the earlier entries went

| entry of 28 December 2026 | now |
|---|---|
| G1, G2, G5, G10, G11 | merged into G12 |
| G3 (the dissipative coefficient) | settled by [B]: every observable is smooth at $\gamma=3$, so the dissipative $O$ coefficient of the $\gamma$-3 split is 0 and the source $F_-$ is excluded ([GC] Proposition 4.12, Open question 7.4) |
| G4 (the 1SF threefold) | a computation on the published data of [B]: [H1] Question 5.4 |
| G7 (the crossing of CY3′) | values in [FL] Remark 7.7; CY3′ does not enter the complete 5PM impulse ([GC] Open question 7.4) |
| G9 (six terms, one constant) | the relations are [GC] Proposition 4.5; the forecast rested on the source $F_-$, excluded by G3 |
| G13 | restated with the set $S$ of [X6] Proposition I.2.11, §3 |
| L1, L4, L5 (free energies) | [X6] Proposition II.4.1 |
| L3 (the cubic lattice) | [GC] §7.1 |
| F1–F6 | §2 |

## References

[B] Z. Bern, R. Roiban, M. S. Ruf, M. Sergola, S. Smith, M. Wilhelm, M. Zeng, *Binary black hole dynamics at fifth order in Newton's constant*, arXiv:2612.21281.

[EP] *One free number per odd Fricke point: the period of $\tau E_4\,d\tau$ at CM points*, companion note (`preprint/eisenstein_period.md`).

[FL] *The fold law*, companion note (`preprint/fold_law.md`).

[GC] *The second-self-force K3 sector of 5PM black-hole scattering over $X_0(6)$*, companion note (`preprint/gravity_core.md`).

[H1] *The first-self-force Calabi–Yau fibre at rapidity $\cosh^{-1}\!\sqrt2$ is a Hilbert modular form*, companion note (`preprint/hilbert_1sf.md`).

[X6] *One elliptic pencil over $X_0(6)$*, companion note (`preprint/x06_pencil.md`).

Checks: `r5_register` (the values of §2 from their closed forms, and the set $S$ of G13), `pm5_full:singset`, `ckm_row_fit`, `r5_epl:bij`, `r5_facts:qm`, `pm5_full:e12` in `skeleton/CHECKS.py`.

[N] S. Schlamminger, L. Chao, V. Lee, C. Shakarji, A. Possolo, D. Newell, J. Stirling, R. Cochrane, C. Speake, *Redetermination of the gravitational constant with the BIPM torsion balance at NIST*, Metrologia 63 (2026) 025012.

[CH] H. P. Noyes, *A short introduction to bit-string physics*, SLAC-PUB-7205, arXiv:hep-th/9707020.

[GLR] J. Gasser, H. Leutwyler, A. Rusetsky, *On the mass difference between proton and neutron*, arXiv:2003.13612.

[WCM] A. Walker-Loud, C. E. Carlson, G. A. Miller, *Cottingham formula for the electromagnetic self-energy contribution to $M_p-M_n$*, arXiv:1210.7777.
