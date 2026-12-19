# Optimal stellar radius growth at fixed compactness

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, equal contributions (50% each). 19 December 2026. Full solution for review of [PC-90368](https://github.com/OpenRSI-Foundation/physics-commons/issues/3300).

[Nine-page paper](proof.pdf) · [Proof source](submission/proof.md) · [Checks](check_output.txt) · [Research log](log.md) · [46 selected technical events](trace/actions.jsonl)

Yes. There is an expanding luminal model at the given compactness, and it achieves at least the given logarithmic radius slope. The proof uses an inverse chart of the two-dimensional family of interior points, a determinant bound, and signed directional derivatives. It lifts the stellar path even when the actual interior compactness is not used as a coordinate. Section 6 prevents escape to infinite central pressure. Section 7 handles the stationary surface case. No numerical input is needed.

## Reproduction

Expert verification. Run with assertions enabled. Tested on Python 3.12.3, SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1.

~~~sh
python3 -I -B submission/identities.py
python3 -I -B submission/shoot.py
~~~

- [Symbolic check](submission/identities.py) starts with the fixed-radius linearization, including the change in z when k is not one. It verifies cancellations and geometric identities, not the analytic continuation or inequalities.
- [Shooting check](submission/shoot.py) integrates the two undifferentiated equations and independently matches two interior isobars and the surface per example. Pressure levels need not be equal between the paired models. Each is held fixed in its own central-pressure derivative. A softer law, a nonlinear example, an equality case and an inadmissible faster-than-light control test the signs. The shooting bracket is a numerical choice only. Results are double-precision diagnostics; final digits can vary.

PDF build with Pandoc and pdfLaTeX:

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily:newtxtext
~~~

## Context and credit

See the [original note](https://github.com/DelicateNorman/causal-stellar-slope/blob/f30ac77c7b50bbac16081ef2c94f8a6f06777c93/proof.md) for previous bounds. The earlier rational barrier checker tests a particular ansatz, not this comparison theorem. See also [Rezzolla and Ecker](https://arxiv.org/pdf/2510.12870v2) and [Ferreira and Providência](https://arxiv.org/pdf/2406.12582v2) for related questions.

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, writing and checks. The selected UTC events are technical call summaries and excerpts, not a full transcript. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). References retain their own terms.
