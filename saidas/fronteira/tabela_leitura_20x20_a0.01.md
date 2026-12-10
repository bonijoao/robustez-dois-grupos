## Testes robustos (n₁ = 20, n₂ = 20, α = 1,0%)

Critério de Bradley sobre a taxa prevista; "—" indica ponto fora da região viável.

| γ₁ \ γ₂ | 0 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|
| 0,0 | yuen, perm, manly, t_satt, t_clas, yuen_boot, wmw, t_min, bm | manly, perm, t_clas, yuen, t_satt, yuen_boot, wmw, bm, t_min | perm, manly, yuen_boot, wmw, yuen, t_clas, t_satt, bm, t_min | perm, wmw, manly, yuen_boot, yuen, t_clas, t_satt, bm | perm, wmw, manly, yuen_boot, bm, t_clas, t_satt, yuen |
| 0,5 | perm, manly, t_clas, yuen_boot, t_satt, wmw, yuen, bm, t_min | perm, yuen, manly, yuen_boot, t_clas, t_satt, wmw, bm, t_min | perm, manly, yuen_boot, yuen, wmw, t_clas, t_satt, bm, t_min | perm, wmw, manly, yuen_boot, yuen, t_clas, t_satt, bm | perm, wmw, manly, bm, yuen_boot, t_clas, t_satt, yuen |
| 1,0 | — | yuen, perm, manly, yuen_boot, t_clas, wmw, t_satt, bm, t_min | perm, manly, yuen_boot, yuen, wmw, t_clas, t_satt, bm, t_min | perm, manly, wmw, yuen_boot, yuen, t_clas, t_satt, bm | perm, wmw, manly, bm, yuen_boot, t_clas, t_satt, yuen |
| 1,5 | — | — | perm, manly, wmw, yuen, t_clas, yuen_boot, t_satt, bm, t_min | perm, manly, wmw, yuen_boot, yuen, t_clas, bm, t_satt | perm, wmw, manly, bm, yuen_boot, t_clas, yuen |
| 2,0 | — | — | — | perm, wmw, manly, yuen_boot, yuen, t_clas, bm, t_satt | perm, wmw, manly, bm, yuen_boot, yuen, t_clas |
| 2,5 | — | — | — | perm, wmw, manly, bm, t_clas, yuen, t_satt, yuen_boot | perm, wmw, manly, bm, t_clas, yuen_boot |
| 3,0 | — | — | — | — | perm, wmw, manly, bm, t_clas |

## Poder observado em k = 2 (n₁ = 20, n₂ = 20, α = 1,0%)

Taxa de rejeição observada no ponto simulado mais próximo, só dos testes robustos.

| γ₁ \ γ₂ | 0 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|
| 0,0 | yuen 20,2%; perm 25,3%; manly 25,1%; t_satt 25,3%; t_clas 25,4%; yuen_boot 17,5%; wmw 22,6%; t_min 21,4%; bm 27,7% | manly 27,2%; perm 27,4%; t_clas 27,0%; yuen 27,2%; t_satt 26,8%; yuen_boot 25,4%; wmw 28,5%; bm 33,2%; t_min 23,1% | perm 30,9%; manly 30,6%; yuen_boot 36,4%; wmw 36,8%; yuen 37,7%; t_clas 29,2%; t_satt 28,9%; bm 41,1%; t_min 25,1% | perm 35,4%; wmw 49,2%; manly 35,2%; yuen_boot 53,2%; yuen 54,4%; t_clas 32,6%; t_satt 32,0%; bm 52,7% | perm 40,6%; wmw 68,5%; manly 39,9%; yuen_boot 79,0%; bm 69,2%; t_clas 36,0%; t_satt 35,1%; yuen 79,7% |
| 0,5 | perm 25,2%; manly 25,2%; t_clas 25,5%; yuen_boot 16,1%; t_satt 25,3%; wmw 22,7%; yuen 18,4%; bm 28,2%; t_min 21,4% | perm 27,5%; yuen 26,5%; manly 27,2%; yuen_boot 24,4%; t_clas 26,9%; t_satt 26,5%; wmw 28,1%; bm 33,7%; t_min 22,6% | perm 30,5%; manly 30,1%; yuen_boot 34,8%; yuen 36,5%; wmw 35,8%; t_clas 28,9%; t_satt 28,5%; bm 40,6%; t_min 24,6% | perm 34,6%; wmw 48,5%; manly 34,3%; yuen_boot 52,6%; yuen 52,9%; t_clas 31,9%; t_satt 31,3%; bm 52,4% | perm 41,4%; wmw 68,8%; manly 40,4%; bm 69,8%; yuen_boot 78,5%; t_clas 36,9%; t_satt 36,1%; yuen 79,2% |
| 1,0 | — | yuen 24,4%; perm 27,1%; manly 27,0%; yuen_boot 22,0%; t_clas 26,7%; wmw 28,8%; t_satt 26,4%; bm 34,2%; t_min 22,7% | perm 31,0%; manly 30,7%; yuen_boot 33,8%; yuen 36,0%; wmw 37,1%; t_clas 29,3%; t_satt 28,9%; bm 41,9%; t_min 25,1% | perm 34,4%; manly 33,6%; wmw 47,6%; yuen_boot 50,1%; yuen 50,9%; t_clas 31,5%; t_satt 31,0%; bm 51,4% | perm 40,6%; wmw 68,5%; manly 39,7%; bm 69,4%; yuen_boot 77,9%; t_clas 36,0%; t_satt 35,0%; yuen 78,7% |
| 1,5 | — | — | perm 30,6%; manly 30,4%; wmw 37,0%; yuen 31,7%; t_clas 29,3%; yuen_boot 29,8%; t_satt 28,9%; bm 42,0%; t_min 25,0% | perm 33,9%; manly 33,1%; wmw 47,2%; yuen_boot 47,9%; yuen 49,1%; t_clas 30,8%; bm 51,1%; t_satt 30,1% | perm 40,0%; wmw 67,6%; manly 39,3%; bm 68,8%; yuen_boot 76,0%; t_clas 35,5%; yuen 76,5% |
| 2,0 | — | — | — | perm 34,2%; wmw 48,8%; manly 33,6%; yuen_boot 43,7%; yuen 45,5%; t_clas 31,4%; bm 52,3%; t_satt 30,8% | perm 41,3%; wmw 68,3%; manly 40,2%; bm 69,1%; yuen_boot 74,2%; yuen 74,9%; t_clas 36,4% |
| 2,5 | — | — | — | perm 35,7%; wmw 59,9%; manly 35,1%; bm 60,6%; t_clas 32,4%; yuen 40,5%; t_satt 31,8%; yuen_boot 37,7% | perm 40,3%; wmw 68,8%; manly 39,6%; bm 69,3%; t_clas 36,1%; yuen_boot 70,3% |
| 3,0 | — | — | — | — | perm 40,1%; wmw 69,8%; manly 39,7%; bm 69,8%; t_clas 35,8% |
