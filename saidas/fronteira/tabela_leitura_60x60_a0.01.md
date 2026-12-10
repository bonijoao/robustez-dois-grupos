## Testes robustos (n₁ = 60, n₂ = 60, α = 1,0%)

Critério de Bradley sobre a taxa prevista; "—" indica ponto fora da região viável.

| γ₁ \ γ₂ | 0 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|
| 0,0 | t_clas, t_satt, perm, yuen, manly, yuen_boot, wmw, bm, t_min | perm, manly, yuen, t_clas, t_satt, yuen_boot, wmw, bm, t_min | perm, yuen_boot, manly, wmw, yuen, t_clas, t_satt, bm, t_min | perm, yuen_boot, manly, wmw, yuen, bm, t_clas, t_satt, t_min | perm, manly, wmw, bm, yuen_boot, t_clas, t_satt, yuen, t_min |
| 0,5 | t_clas, yuen_boot, t_satt, perm, manly, yuen, wmw, bm, t_min | perm, yuen_boot, yuen, manly, t_clas, t_satt, wmw, bm, t_min | perm, yuen_boot, yuen, manly, wmw, t_clas, t_satt, bm, t_min | perm, yuen_boot, manly, wmw, yuen, bm, t_clas, t_satt, t_min | perm, wmw, manly, bm, yuen_boot, t_clas, yuen, t_satt, t_min |
| 1,0 | — | perm, manly, yuen, yuen_boot, t_clas, t_satt, wmw, bm, t_min | perm, yuen_boot, yuen, manly, wmw, bm, t_clas, t_satt, t_min | perm, yuen_boot, manly, wmw, yuen, bm, t_clas, t_satt, t_min | wmw, perm, manly, yuen_boot, bm, yuen, t_clas, t_satt, t_min |
| 1,5 | — | — | perm, manly, yuen_boot, yuen, wmw, bm, t_clas, t_satt, t_min | perm, yuen_boot, manly, wmw, bm, yuen, t_clas, t_satt, t_min | wmw, perm, manly, bm, yuen_boot, t_clas, yuen, t_satt, t_min |
| 2,0 | — | — | — | perm, wmw, manly, yuen_boot, bm, yuen, t_clas, t_satt, t_min | perm, wmw, manly, bm, yuen_boot, t_clas, t_satt, yuen, t_min |
| 2,5 | — | — | — | perm, wmw, manly, bm, yuen_boot, t_clas, yuen, t_satt, t_min | perm, bm, manly, wmw, t_clas, t_satt, yuen_boot, t_min, yuen |
| 3,0 | — | — | — | — | perm, bm, manly, wmw, t_clas, t_satt, t_min, yuen_boot, yuen |

## Poder observado em k = 2 (n₁ = 60, n₂ = 60, α = 1,0%)

Taxa de rejeição observada no ponto simulado mais próximo, só dos testes robustos.

| γ₁ \ γ₂ | 0 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|
| 0,0 | t_clas 27,7%; t_satt 27,7%; perm 27,4%; yuen 22,8%; manly 27,4%; yuen_boot 22,1%; wmw 25,2%; bm 26,9%; t_min 26,1% | perm 28,8%; manly 29,0%; yuen 32,1%; t_clas 28,8%; t_satt 28,8%; yuen_boot 31,8%; wmw 32,8%; bm 34,6%; t_min 27,4% | perm 29,1%; yuen_boot 43,1%; manly 29,1%; wmw 40,9%; yuen 43,1%; t_clas 28,7%; t_satt 28,6%; bm 42,5%; t_min 27,1% | perm 31,5%; yuen_boot 62,0%; manly 31,2%; wmw 56,9%; yuen 61,7%; bm 57,9%; t_clas 30,1%; t_satt 30,0%; t_min 28,7% | perm 33,9%; manly 33,5%; wmw 83,2%; bm 83,2%; yuen_boot 89,8%; t_clas 31,5%; t_satt 31,4%; yuen 89,3%; t_min 30,2% |
| 0,5 | t_clas 27,5%; yuen_boot 20,6%; t_satt 27,5%; perm 27,4%; manly 27,4%; yuen 21,1%; wmw 26,0%; bm 27,8%; t_min 26,2% | perm 27,7%; yuen_boot 30,6%; yuen 31,1%; manly 27,8%; t_clas 27,5%; t_satt 27,5%; wmw 32,3%; bm 34,2%; t_min 26,0% | perm 29,6%; yuen_boot 42,2%; yuen 42,4%; manly 29,3%; wmw 41,1%; t_clas 28,9%; t_satt 28,8%; bm 42,8%; t_min 27,5% | perm 30,9%; yuen_boot 61,7%; manly 30,5%; wmw 56,0%; yuen 61,0%; bm 57,4%; t_clas 29,7%; t_satt 29,6%; t_min 28,1% | perm 33,5%; wmw 82,5%; manly 33,2%; bm 82,5%; yuen_boot 89,2%; t_clas 31,2%; yuen 88,7%; t_satt 31,1%; t_min 29,9% |
| 1,0 | — | perm 27,7%; manly 27,8%; yuen 27,1%; yuen_boot 26,6%; t_clas 27,9%; t_satt 27,8%; wmw 32,4%; bm 34,4%; t_min 26,3% | perm 28,9%; yuen_boot 40,3%; yuen 40,4%; manly 29,0%; wmw 41,0%; bm 42,8%; t_clas 28,4%; t_satt 28,4%; t_min 27,0% | perm 30,9%; yuen_boot 60,0%; manly 30,5%; wmw 56,2%; yuen 59,6%; bm 57,5%; t_clas 29,5%; t_satt 29,4%; t_min 28,1% | wmw 83,5%; perm 34,7%; manly 34,4%; yuen_boot 88,8%; bm 83,3%; yuen 88,5%; t_clas 32,3%; t_satt 32,2%; t_min 30,9% |
| 1,5 | — | — | perm 28,5%; manly 28,3%; yuen_boot 35,0%; yuen 35,0%; wmw 41,2%; bm 42,8%; t_clas 27,9%; t_satt 27,9%; t_min 26,5% | perm 30,8%; yuen_boot 55,8%; manly 30,5%; wmw 55,6%; bm 56,6%; yuen 55,4%; t_clas 29,6%; t_satt 29,5%; t_min 28,0% | wmw 83,1%; perm 35,3%; manly 34,8%; bm 82,9%; yuen_boot 87,4%; t_clas 32,8%; yuen 86,8%; t_satt 32,7%; t_min 31,4% |
| 2,0 | — | — | — | perm 31,3%; wmw 56,7%; manly 31,1%; yuen_boot 51,3%; bm 58,0%; yuen 50,9%; t_clas 30,1%; t_satt 30,0%; t_min 28,6% | perm 34,1%; wmw 83,3%; manly 33,8%; bm 83,1%; yuen_boot 85,2%; t_clas 31,9%; t_satt 31,8%; yuen 84,8%; t_min 30,6% |
| 2,5 | — | — | — | perm 31,6%; wmw 77,5%; manly 31,3%; bm 76,9%; yuen_boot 44,7%; t_clas 30,0%; yuen 44,1%; t_satt 29,9%; t_min 28,6% | perm 33,4%; bm 83,5%; manly 32,9%; wmw 83,7%; t_clas 30,7%; t_satt 30,6%; yuen_boot 82,4%; t_min 29,4%; yuen 81,6% |
| 3,0 | — | — | — | — | perm 34,4%; bm 84,9%; manly 34,5%; wmw 85,3%; t_clas 32,3%; t_satt 32,2%; t_min 30,9%; yuen_boot 76,9%; yuen 76,0% |
