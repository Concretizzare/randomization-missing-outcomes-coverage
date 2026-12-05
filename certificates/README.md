# Certificates

Run these commands from `certificates/` with Python assertions enabled. NumPy is needed for `certifica_testimoni.py` and `certifica_classi.py`. The [main README](../README.md#reproduce-the-checks) supplies the timed commands.

| Command | Expected result |
|---|---|
| `python3 -B verifica_esatta.py --test` | `OK` for the self-test, including the audit's `891/1140` count at `α = 109/500`. The audit example is rejected as a counterexample at `α = 1/20`. |
| `python3 -B verifica_esatta.py Controesempio.json --minimo` | `accepted verdetto-confutazione.json`. The verdict has `verdict: "accepted"`, `minimo_certificato: true`, `n: 53`, `m: 12`, `assegnazioni: 266783135710`, and `coperti: [253355571079, 253355571079]`. The reduced coverage fraction is `1146405299/1207163510`. |
| `python3 -B verifica_regola.py Controesempio.json` | Both counting methods give `253355571079/266783135710`. Exclusions occur at `S = 0` and `S ≥ 6`, where `S` counts treated units of type `(1,1)`. The largest upper-side tail numerator at `(0,40)` is `12699369111`. |
| `python3 -B certifica_testimoni.py verifica certificato-testimoni.jsonl` | `Verificati 650 disegni, 306355 code su 7360795`. Each witness tail and each design's exclusion bound is checked. |
| `python3 -B certifica_classi.py 53 53 --uscita ricontrollo-53.json` | The JSON field `53.bracci` has 26 rows. The only `53.candidati` records have `m = 12` and tables `[13,0,40,0]` and `[0,40,0,13]`, each with `fonti: 13427564631` exclusions. |
| `python3 -B verifica_soglia.py` | Tail numerators `68418609207` and `189707551410`, fixed-mask exclusions `7840711151`, `10387567671`, and `11751508587`, and sharp weight `42109/798312` (`5.27475473%`). |

`Controesempio.json` stores the outcomes as `[y(1),y(0)]` and the mask rule by treated counts in homogeneous blocks. `mancanti` lists zero-based block indices. Unlisted treatment-count vectors have an empty mask. Its SHA-256 reference identifies `certificato-testimoni.jsonl`. Each line of that file is `[n,m,witnesses]`, and each witness is `[v11,v10,v01,v00,r]` with integer tail radius `r`. The verified witnesses give inner endpoint bounds, which give upper bounds on exclusions under arbitrary masks.

For the count of designs that reach the exclusion budget, run the exact endpoint scan below. Each row of `bracci` lists the treated-arm size, maximum exclusions over tables, and integer budget. The scan lists only the smaller treated arms, so the counts are doubled for the two arm orientations. Expect `182 38`, for positive and zero budgets, respectively. For `N ≤ 20` every possible table passes because its inclusive tail is at least `1/N`. The complete-data bounds are then `(s-m-t)/n` and `(s+n-m-t)/n`. Both are increasing in treated successes and decreasing in control successes, so neither extremal imputation can add an exclusion.

```sh
python3 -B certifica_classi.py 3 52 --uscita ricontrollo-3-52.json
python3 -B - <<'PY'
import json
from pathlib import Path

results = json.loads(Path('ricontrollo-3-52.json').read_text())
budgets = [budget for design in results.values()
           for _, exclusions, budget in design['bracci'] if exclusions == budget]
print(2 * sum(budget > 0 for budget in budgets), 2 * budgets.count(0))
PY
```
