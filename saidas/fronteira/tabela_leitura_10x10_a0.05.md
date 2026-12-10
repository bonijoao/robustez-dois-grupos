## Testes robustos (n₁ = 10, n₂ = 10, α = 5,0%)

Critério de Bradley sobre a taxa prevista; "—" indica ponto fora da região viável.

| γ₁ \ γ₂ | 0 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|
| 0,0 | yuen, manly, perm, t_clas, t_satt, bm, yuen_boot, wmw, t_min | perm, manly, t_clas, yuen, t_satt, bm, yuen_boot, wmw, t_min | perm, manly, t_clas, bm, yuen_boot, yuen, wmw, t_satt, t_min | perm, bm, manly, wmw, yuen_boot, t_clas, yuen, t_satt, t_min | perm, bm, wmw, manly, t_clas, yuen_boot, t_satt, yuen |
| 0,5 | perm, yuen, manly, t_clas, t_satt, bm, yuen_boot, wmw, t_min | perm, manly, t_clas, yuen, t_satt, bm, yuen_boot, wmw, t_min | perm, manly, t_clas, yuen_boot, bm, yuen, t_satt, wmw, t_min | perm, bm, manly, wmw, t_clas, yuen_boot, yuen, t_satt, t_min | perm, bm, wmw, manly, t_clas, yuen_boot, t_satt, yuen |
| 1,0 | — | perm, manly, t_clas, yuen, bm, t_satt, wmw, yuen_boot, t_min | perm, manly, t_clas, bm, t_satt, wmw, yuen_boot, yuen, t_min | perm, bm, manly, wmw, t_clas, yuen_boot, yuen, t_satt, t_min | perm, bm, wmw, manly, t_clas, yuen_boot, t_satt, yuen |
| 1,5 | — | — | perm, manly, t_clas, bm, wmw, yuen_boot, yuen, t_satt, t_min | perm, bm, manly, wmw, t_clas, yuen_boot, yuen, t_satt, t_min | perm, bm, wmw, manly, t_clas, yuen_boot, t_satt, yuen |
| 2,0 | — | — | — | perm, manly, bm, wmw, t_clas, yuen_boot, t_satt, yuen, t_min | perm, bm, wmw, manly, t_clas, yuen_boot, t_satt, yuen |
| 2,5 | — | — | — | perm, manly, bm, wmw, t_clas, t_satt, yuen, yuen_boot, t_min | perm, bm, wmw, manly, t_clas, t_satt, yuen_boot, yuen |
| 3,0 | — | — | — | — | perm, bm, wmw, manly, t_clas, t_satt, yuen_boot, yuen |

## Poder observado em k = 2 (n₁ = 10, n₂ = 10, α = 5,0%)

Taxa de rejeição observada no ponto simulado mais próximo, só dos testes robustos.

| γ₁ \ γ₂ | 0 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|
| 0,0 | yuen 39,6%; manly 48,5%; perm 48,5%; t_clas 48,7%; t_satt 48,1%; bm 48,7%; yuen_boot 35,6%; wmw 43,9%; t_min 42,5% | perm 50,8%; manly 50,3%; t_clas 50,0%; yuen 47,3%; t_satt 49,1%; bm 52,6%; yuen_boot 43,8%; wmw 49,0%; t_min 44,2% | perm 53,3%; manly 53,1%; t_clas 52,3%; bm 58,3%; yuen_boot 54,0%; yuen 56,8%; wmw 55,6%; t_satt 51,3%; t_min 46,9% | perm 57,5%; bm 66,0%; manly 57,2%; wmw 64,6%; yuen_boot 66,8%; t_clas 55,9%; yuen 69,1%; t_satt 54,6%; t_min 50,7% | perm 62,9%; bm 75,1%; wmw 75,8%; manly 62,5%; t_clas 60,8%; yuen_boot 82,2%; t_satt 59,4%; yuen 84,3% |
| 0,5 | perm 46,9%; yuen 36,8%; manly 46,9%; t_clas 46,9%; t_satt 46,4%; bm 47,8%; yuen_boot 32,8%; wmw 42,9%; t_min 41,2% | perm 50,8%; manly 50,3%; t_clas 50,3%; yuen 46,2%; t_satt 49,5%; bm 53,2%; yuen_boot 42,5%; wmw 49,0%; t_min 44,5% | perm 53,7%; manly 53,4%; t_clas 52,8%; yuen_boot 52,9%; bm 58,4%; yuen 55,9%; t_satt 52,0%; wmw 55,9%; t_min 47,3% | perm 57,0%; bm 66,2%; manly 57,0%; wmw 64,6%; t_clas 55,6%; yuen_boot 66,4%; yuen 68,7%; t_satt 54,4%; t_min 50,6% | perm 62,3%; bm 74,7%; wmw 75,8%; manly 61,9%; t_clas 59,8%; yuen_boot 81,9%; t_satt 58,6%; yuen 84,2% |
| 1,0 | — | perm 50,1%; manly 49,9%; t_clas 49,8%; yuen 43,2%; bm 53,1%; t_satt 49,1%; wmw 49,3%; yuen_boot 39,0%; t_min 43,8% | perm 53,4%; manly 53,3%; t_clas 52,5%; bm 59,1%; t_satt 51,7%; wmw 56,3%; yuen_boot 51,9%; yuen 55,1%; t_min 47,0% | perm 57,6%; bm 66,0%; manly 57,1%; wmw 64,4%; t_clas 56,0%; yuen_boot 65,7%; yuen 68,2%; t_satt 55,0%; t_min 50,9% | perm 62,5%; bm 74,7%; wmw 75,7%; manly 62,0%; t_clas 60,1%; yuen_boot 81,1%; t_satt 58,6%; yuen 83,1% |
| 1,5 | — | — | perm 52,9%; manly 52,6%; t_clas 52,1%; bm 59,3%; wmw 56,3%; yuen_boot 46,6%; yuen 50,8%; t_satt 51,3%; t_min 46,8% | perm 57,2%; bm 66,0%; manly 57,0%; wmw 64,8%; t_clas 55,9%; yuen_boot 63,5%; yuen 66,4%; t_satt 54,8%; t_min 50,7% | perm 62,8%; bm 74,5%; wmw 75,3%; manly 62,5%; t_clas 60,5%; yuen_boot 79,7%; t_satt 59,2%; yuen 82,4% |
| 2,0 | — | — | — | perm 57,8%; manly 57,3%; bm 67,0%; wmw 65,6%; t_clas 56,1%; yuen_boot 60,1%; t_satt 55,0%; yuen 63,6%; t_min 51,0% | perm 63,1%; bm 75,8%; wmw 76,8%; manly 63,1%; t_clas 60,9%; yuen_boot 79,2%; t_satt 59,4%; yuen 82,3% |
| 2,5 | — | — | — | perm 58,5%; manly 58,5%; bm 69,3%; wmw 70,5%; t_clas 56,9%; t_satt 56,2%; yuen 60,1%; yuen_boot 54,2%; t_min 52,3% | perm 62,0%; bm 75,0%; wmw 76,0%; manly 61,8%; t_clas 59,9%; t_satt 58,9%; yuen_boot 76,3%; yuen 79,7% |
| 3,0 | — | — | — | — | perm 62,6%; bm 75,4%; wmw 76,8%; manly 62,3%; t_clas 60,4%; t_satt 59,0%; yuen_boot 72,7%; yuen 76,9% |
