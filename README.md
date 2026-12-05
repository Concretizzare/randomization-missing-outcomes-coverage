# The smallest 95% coverage failure for a randomization interval with missing binary outcomes

Preprint and reproducibility companion for the missing-outcome interval in equation (6.2) and Proposition 6.2 of Aronow, Chang and Lopatto. [arXiv v2, Section 6](https://arxiv.org/html/2305.09906v2#S6) · [Journal of Econometrics article](https://doi.org/10.1016/j.jeconom.2025.106056)

**Author** Davide Colleluori, Independent researcher. [ORCID](https://orcid.org/0009-0009-5145-5279)

**Preprint v1.0** December 6, 2026. [PDF](paper.pdf) · [LaTeX source](paper.tex) · [Release v1.0](https://github.com/Concretizzare/randomization-missing-outcomes-coverage/releases/tag/v1.0) · [Zenodo, DOI 10.5281/zenodo.24877863](https://doi.org/10.5281/zenodo.24877863)

At `α = 1/20`, the smallest unbalanced experiment in which the interval can fall below 95% coverage has `n = 53` and `m = 12`, up to arm exchange. A rule that hides at most one outcome gives exact coverage `253355571079/266783135710`. A witness certificate proves the lower-size bound, and exact enumeration identifies the two potential-outcome tables at size 53 that permit a failure, up to relabeling and arm exchange. For `n ≤ 53`, the sharp weight for a common assignment-independent component supported on empty and singleton masks is `42109/798312`.

P. M. Aronow's October 25, 2026 audit already gave a failure at `α = 109/500`, with `n = 20` and `m = 3`. The result here settles failure, minimality, and the classification at the minimum for `α = 1/20`. These results and the mixture threshold are to our knowledge new, based on the literature and code search dated December 5, 2026. [Audit P003-E004](https://pmaronow.github.io/llm-audit/works/P003/#P003-E004)

## Reproduce the checks

From the repository root, run the following in Bash with Python 3 and NumPy available. Keep Python assertions enabled. Each `run600` call has a 600-second limit.

```bash
set -e
cd certificates
run600() {
  python3 -c 'import subprocess, sys; subprocess.run(sys.argv[1:], timeout=600, check=True)' "$@"
}
run600 python3 -B verifica_esatta.py --test
run600 python3 -B verifica_esatta.py Controesempio.json --minimo
run600 python3 -B verifica_regola.py Controesempio.json
run600 python3 -B certifica_testimoni.py verifica certificato-testimoni.jsonl
run600 python3 -B certifica_classi.py 53 53 --uscita ricontrollo-53.json
run600 python3 -B verifica_soglia.py
```

| Check | Wall time |
|---|---:|
| Verifier self-test | 0.99 s |
| Counterexample and minimality with the extended verifier | 129.67 s |
| Direct check of the masking rule | 4.54 s |
| Witness certificate | 62.11 s |
| Classification at size 53 | 20.33 s |
| Mixture threshold | 4.24 s |

Times were measured on macOS (arm64) with Python 3.9.6 and NumPy 2.0.2. The expected outputs and certificate formats are in the [certificate guide](certificates/README.md). From the repository root, run `shasum -a 256 -c SHA256SUMS` to verify the distributed files.

## Lean

The file contains the statement `VitaCopertura.copertura95` and its `sorry` placeholder. It specifies the universal unbalanced-design claim at `α = 1/20`. [Lean statement](lean/Statement.lean)

## Contributions and use of AI

Davide Colleluori directed the project and submitted the result. OpenAI Codex agents running GPT-6.2 Sol and GPT-6.2 Astra found the counterexample, the minimality certificate and the mixture threshold, wrote the verification code and drafted the manuscript. Claude Opus 5.5 (Anthropic) independently reviewed the mathematical argument and the extended verifier, recomputing the results with its own code.

## Licensing and citation

The manuscript and its LaTeX source are licensed under CC BY 4.0. The Python and Lean sources are licensed under Apache 2.0. Please cite the preprint and the companion version you used. [Paper license](LICENSE-PAPER) · [Code license](LICENSE) · [NOTICE](NOTICE) · [CITATION.cff](CITATION.cff)
