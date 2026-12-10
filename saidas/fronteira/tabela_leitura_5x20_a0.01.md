## Testes robustos (n₁ = 5, n₂ = 20, α = 1,0%)

Critério de Bradley sobre a taxa prevista; "—" indica ponto fora da região viável.

| γ₁ \ γ₂ | 0 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|
| 0,0 | manly, t_clas, perm, wmw | t_clas, manly, perm, t_satt, yuen_boot, wmw | manly, perm, yuen_boot, t_clas, t_satt, wmw | perm, manly, t_clas, yuen_boot, t_satt, wmw | manly, perm, t_clas, yuen, yuen_boot, wmw |
| 0,5 | t_clas, perm, manly, wmw | perm, manly, t_clas, yuen_boot, t_satt, wmw | yuen_boot, perm, manly, t_satt, t_clas, wmw | perm, manly, t_clas, yuen_boot, t_satt, wmw | perm, manly, t_clas, yuen, wmw, yuen_boot |
| 1,0 | — | perm, manly, t_clas, yuen_boot, wmw | perm, manly, yuen_boot, t_clas, t_satt, wmw | perm, manly, t_clas, yuen_boot, t_satt, wmw | perm, manly, t_clas, yuen, yuen_boot, wmw |
| 1,5 | — | — | perm, manly, t_clas, yuen_boot, wmw | perm, t_satt, manly, t_clas, yuen_boot, wmw | perm, manly, t_clas, yuen, yuen_boot, t_satt, wmw |
| 2,0 | — | — | — | perm, yuen_boot, manly, t_clas, t_satt, wmw | perm, manly, t_clas, t_satt, yuen, wmw, yuen_boot |
| 2,5 | — | — | — | perm, yuen_boot, manly, t_clas, wmw | perm, manly, t_satt, t_clas, yuen, yuen_boot, wmw |
| 3,0 | — | — | — | — | manly, perm, t_clas, yuen_boot, t_satt, wmw |

## Poder observado em k = 2 (n₁ = 5, n₂ = 20, α = 1,0%)

Taxa de rejeição observada no ponto simulado mais próximo, só dos testes robustos.

| γ₁ \ γ₂ | 0 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|
| 0,0 | manly 22,9%; t_clas 23,0%; perm 23,0%; wmw 14,8% | t_clas 25,5%; manly 25,0%; perm 25,2%; t_satt 21,4%; yuen_boot 15,0%; wmw 19,8% | manly 26,9%; perm 27,3%; yuen_boot 20,8%; t_clas 27,8%; t_satt 25,2%; wmw 25,5% | perm 30,8%; manly 30,3%; t_clas 31,7%; yuen_boot 26,6%; t_satt 30,4%; wmw 34,3% | manly 35,1%; perm 35,8%; t_clas 36,9%; yuen 46,1%; yuen_boot 38,1%; wmw 46,8% |
| 0,5 | t_clas 24,7%; perm 24,3%; manly 24,8%; wmw 18,2% | perm 26,2%; manly 26,0%; t_clas 26,7%; yuen_boot 16,2%; t_satt 24,1%; wmw 21,6% | yuen_boot 21,3%; perm 28,0%; manly 27,5%; t_satt 27,4%; t_clas 28,3%; wmw 26,5% | perm 30,5%; manly 30,1%; t_clas 31,3%; yuen_boot 26,1%; t_satt 32,6%; wmw 34,8% | perm 35,9%; manly 35,1%; t_clas 37,1%; yuen 46,6%; wmw 46,8%; yuen_boot 38,6% |
| 1,0 | — | perm 25,6%; manly 25,7%; t_clas 26,4%; yuen_boot 18,2%; wmw 23,5% | perm 27,2%; manly 27,0%; yuen_boot 21,0%; t_clas 27,8%; t_satt 29,0%; wmw 26,9% | perm 30,2%; manly 29,8%; t_clas 31,0%; yuen_boot 27,2%; t_satt 33,6%; wmw 34,8% | perm 36,6%; manly 35,6%; t_clas 37,5%; yuen 46,1%; yuen_boot 38,6%; wmw 47,8% |
| 1,5 | — | — | perm 27,5%; manly 27,0%; t_clas 28,2%; yuen_boot 22,0%; wmw 28,5% | perm 30,4%; t_satt 35,2%; manly 30,0%; t_clas 31,4%; yuen_boot 27,5%; wmw 35,9% | perm 35,5%; manly 35,0%; t_clas 36,8%; yuen 46,8%; yuen_boot 38,6%; t_satt 42,0%; wmw 46,3% |
| 2,0 | — | — | — | perm 30,6%; yuen_boot 28,3%; manly 30,3%; t_clas 31,8%; t_satt 37,1%; wmw 35,8% | perm 36,7%; manly 36,0%; t_clas 38,2%; t_satt 43,2%; yuen 46,6%; wmw 47,4%; yuen_boot 39,0% |
| 2,5 | — | — | — | perm 32,2%; yuen_boot 30,1%; manly 31,0%; t_clas 34,3%; wmw 38,9% | perm 35,6%; manly 34,6%; t_satt 44,3%; t_clas 36,8%; yuen 46,6%; yuen_boot 39,0%; wmw 46,6% |
| 3,0 | — | — | — | — | manly 35,0%; perm 36,0%; t_clas 37,8%; yuen_boot 37,7%; t_satt 45,5%; wmw 45,7% |
