## Testes robustos (n₁ = 60, n₂ = 60, α = 5,0%)

Critério de Bradley sobre a taxa prevista; "—" indica ponto fora da região viável.

| γ₁ \ γ₂ | 0 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|
| 0,0 | t_clas, t_satt, bm, perm, manly, yuen, yuen_boot, wmw, t_min | perm, t_clas, manly, t_satt, bm, yuen, yuen_boot, wmw, t_min | manly, perm, yuen_boot, t_clas, t_satt, wmw, bm, yuen, t_min | manly, wmw, yuen_boot, perm, bm, t_clas, t_satt, yuen, t_min | wmw, perm, bm, manly, yuen_boot, t_clas, t_satt, yuen, t_min |
| 0,5 | yuen, perm, manly, t_clas, t_satt, yuen_boot, wmw, bm, t_min | perm, manly, yuen, yuen_boot, wmw, t_clas, t_satt, bm, t_min | perm, yuen_boot, manly, wmw, bm, t_clas, yuen, t_satt, t_min | perm, yuen_boot, manly, wmw, bm, t_clas, t_satt, yuen, t_min | wmw, manly, perm, yuen_boot, bm, t_clas, t_satt, yuen, t_min |
| 1,0 | — | yuen_boot, wmw, yuen, perm, manly, t_clas, bm, t_satt, t_min | yuen_boot, perm, wmw, manly, bm, yuen, t_clas, t_satt, t_min | perm, yuen_boot, bm, wmw, manly, t_clas, t_satt, yuen, t_min | manly, wmw, yuen_boot, perm, bm, t_clas, t_satt, yuen, t_min |
| 1,5 | — | — | bm, wmw, yuen_boot, perm, manly, yuen, t_clas, t_satt, t_min | perm, wmw, bm, manly, yuen_boot, t_clas, t_satt, yuen, t_min | wmw, manly, yuen_boot, perm, bm, t_clas, t_satt, yuen, t_min |
| 2,0 | — | — | — | perm, wmw, manly, bm, yuen_boot, t_clas, t_satt, yuen, t_min | wmw, perm, manly, bm, yuen_boot, t_clas, t_satt, yuen, t_min |
| 2,5 | — | — | — | perm, manly, wmw, t_clas, bm, yuen_boot, t_satt, yuen, t_min | bm, wmw, perm, manly, yuen_boot, t_clas, t_satt, yuen, t_min |
| 3,0 | — | — | — | — | bm, wmw, perm, manly, yuen_boot, t_clas, t_satt, t_min, yuen |

## Poder observado em k = 2 (n₁ = 60, n₂ = 60, α = 5,0%)

Taxa de rejeição observada no ponto simulado mais próximo, só dos testes robustos.

| γ₁ \ γ₂ | 0 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|
| 0,0 | t_clas 50,9%; t_satt 50,9%; bm 49,5%; perm 51,0%; manly 50,8%; yuen 45,4%; yuen_boot 44,9%; wmw 49,1%; t_min 50,1% | perm 52,2%; t_clas 52,3%; manly 52,3%; t_satt 52,3%; bm 57,6%; yuen 56,5%; yuen_boot 56,3%; wmw 57,3%; t_min 51,5% | manly 52,0%; perm 52,2%; yuen_boot 67,8%; t_clas 51,7%; t_satt 51,7%; wmw 66,4%; bm 66,6%; yuen 67,8%; t_min 51,0% | manly 54,0%; wmw 79,1%; yuen_boot 82,5%; perm 53,9%; bm 78,9%; t_clas 53,8%; t_satt 53,7%; yuen 82,2%; t_min 53,1% | wmw 94,2%; perm 55,5%; bm 93,9%; manly 55,3%; yuen_boot 96,5%; t_clas 54,7%; t_satt 54,6%; yuen 96,4%; t_min 53,9% |
| 0,5 | yuen 43,1%; perm 51,0%; manly 51,1%; t_clas 51,1%; t_satt 51,1%; yuen_boot 42,8%; wmw 49,5%; bm 50,0%; t_min 50,4% | perm 51,2%; manly 51,1%; yuen 55,4%; yuen_boot 55,2%; wmw 57,1%; t_clas 51,3%; t_satt 51,3%; bm 57,6%; t_min 50,4% | perm 51,9%; yuen_boot 67,0%; manly 51,8%; wmw 66,0%; bm 66,0%; t_clas 51,8%; yuen 66,8%; t_satt 51,7%; t_min 51,0% | perm 53,2%; yuen_boot 82,5%; manly 53,1%; wmw 79,1%; bm 79,0%; t_clas 52,8%; t_satt 52,8%; yuen 82,4%; t_min 52,0% | wmw 94,1%; manly 54,7%; perm 54,9%; yuen_boot 96,4%; bm 93,8%; t_clas 54,2%; t_satt 54,2%; yuen 96,4%; t_min 53,5% |
| 1,0 | — | yuen_boot 51,2%; wmw 57,0%; yuen 51,3%; perm 50,6%; manly 50,5%; t_clas 50,7%; bm 57,2%; t_satt 50,7%; t_min 49,8% | yuen_boot 65,3%; perm 51,9%; wmw 66,2%; manly 51,7%; bm 66,4%; yuen 65,1%; t_clas 51,7%; t_satt 51,6%; t_min 51,0% | perm 53,2%; yuen_boot 80,8%; bm 78,5%; wmw 78,7%; manly 53,0%; t_clas 52,9%; t_satt 52,9%; yuen 80,6%; t_min 52,0% | manly 55,4%; wmw 94,6%; yuen_boot 96,4%; perm 55,6%; bm 94,3%; t_clas 54,9%; t_satt 54,8%; yuen 96,4%; t_min 54,1% |
| 1,5 | — | — | bm 66,9%; wmw 66,7%; yuen_boot 60,3%; perm 51,5%; manly 51,7%; yuen 60,5%; t_clas 51,5%; t_satt 51,5%; t_min 50,6% | perm 53,0%; wmw 78,0%; bm 77,8%; manly 52,9%; yuen_boot 78,0%; t_clas 52,6%; t_satt 52,6%; yuen 77,7%; t_min 52,1% | wmw 94,4%; manly 56,1%; yuen_boot 95,8%; perm 56,5%; bm 93,9%; t_clas 55,8%; t_satt 55,7%; yuen 95,7%; t_min 55,0% |
| 2,0 | — | — | — | perm 52,7%; wmw 79,3%; manly 52,5%; bm 79,1%; yuen_boot 74,7%; t_clas 52,1%; t_satt 52,1%; yuen 74,5%; t_min 51,5% | wmw 94,3%; perm 55,0%; manly 55,0%; bm 94,0%; yuen_boot 94,9%; t_clas 54,5%; t_satt 54,4%; yuen 94,7%; t_min 53,8% |
| 2,5 | — | — | — | perm 53,1%; manly 53,0%; wmw 91,3%; t_clas 52,8%; bm 90,7%; yuen_boot 68,6%; t_satt 52,7%; yuen 68,2%; t_min 51,9% | bm 94,4%; wmw 94,8%; perm 55,6%; manly 55,5%; yuen_boot 93,1%; t_clas 55,0%; t_satt 55,0%; yuen 93,0%; t_min 54,4% |
| 3,0 | — | — | — | — | bm 95,0%; wmw 95,3%; perm 55,4%; manly 55,5%; yuen_boot 90,6%; t_clas 54,8%; t_satt 54,8%; t_min 54,1%; yuen 90,4% |
