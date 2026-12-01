# Euler systems when the level primes ramify in K (webresearcher, 2026-12-01)

Question: does any published theorem deduce Sel_p(E/K)^χ = 0 from the p-indivisibility of the Gross sum (definite case) when every prime dividing N ramifies in K (here N = 14, K = Q(√−14))?

Answer: no published Selmer bound covers it.

| paper | arXiv | condition on (d_K, N) | N⁻ | ramified level primes |
|---|---|---|---|---|
| Howard, Bipartite Euler systems | 1202.6353 | d_K prime to N | inert | excluded |
| Longo–Vigni | 0806.4267 | D prime to N | inert | excluded |
| Pollack–Weston | math/0610694 | d_K prime to pN | inert | excluded |
| Chida–Hsieh, special values | 1204.2427 | none for Thm A | inert or ramified | theta element only (Thm A); Selmer bound via BD05/PW11 |
| Chida–Hsieh, AIMC | 1304.3311 | p ∤ N D_K | inert (ST) | excluded |
| Bertolini–Longo–Venerucci | 2306.17784 | d_K prime to N | inert | excluded |
| Lei–Neamti | 2611.03195 | (D_K, N) = 1 | inert | excluded |
| Wan, Heegner Kolyvagin system | 1408.4043 | ramified allowed with nonsplit reduction | indefinite (sign −1) only | not our case (definite; 7 split) |
| Kings–Loeffler–Zerbes | 1503.02888 | levels coprime to N | — | excluded |
| Bertolini–Darmon–Rotger, diagonal cycles | 2106.05322 | split primes | — | excluded |

Comparison with our computation (BOD.52): the Gross sums of 14a1/K are −2, 6 (B_{7,∞}) and 6(1 ± i) (B_{2,∞}); they are p-units for every p ≥ 5, which is the input such a theorem would need. The agent's note that 14a1 has a₂ = +1 is wrong: PARI gives a₂ = −1, a₇ = +1 (nonsplit at 2, split at 7), which is what BOD.52 uses.
Raw downloads: literature/raw/ramified_euler/ (not versioned).
