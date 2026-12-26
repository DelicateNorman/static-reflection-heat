# Heat transfer per unit static reflection

Two identical planar bodies share one passive response. Does the best electrostatic heat conductance per unit static reflection strictly decrease as that reflection increases? Read [the question and partial results](proof.pdf) or [the TeX source](proof.tex). The analytic and computer-assisted results are offered for review.

![The absorption band, its heat-transfer spectrum and the bounds as static reflection changes](transfer.png)

The normalized optimum P(s) has a dilute limit A in (0.8352425527, 0.835246653). The proof gives A − P(s) of order s² near zero and a lower bound of 0.002s² on the loss throughout 0 < s < 1. This leaves the ordering of arbitrary pairs of positive static values unsettled.

## Run the verification

Use a fresh environment with Python 3.12 and run

```sh
python3 -m pip install python-flint==0.9.0
sh run.sh
python3 -B gradient.py
python3 -B compare.py band.json atoms.json 40 140
```

The main suite covers the response plane, checks the thermal estimates, integrates one band and runs negative controls. Compare with [saved output](check_output.txt). The gradient program is a separate, slower check for the archived atoms only. The last command compares the two full optimization classes at static reflections 40/1000 and 140/1000. It checks the supplied majorant and integrates the supplied trial. It uses the analytic results in Sections 2–5 and 11–14, independently of the obstacle argument.

## Try a pair

The last two arguments to [compare.py](compare.py) are distinct integers from 1 to 999. The program puts a **lower** bound at the first value and an **upper** bound at the second. Passing a larger number first and obtaining a certified strict increase would disprove strict decrease. A single decreasing pair verifies only that comparison. An inconclusive result implies no order. A failure to validate a file raises an exception. Some valid certificates may exceed the available precision or subdivision depth.

* [band.json](band.json) gives the integer coefficients of the odd polynomial, starting with the linear term. Divide by 10⁹. The checker requires the two sufficient conditions in Section 11. It chooses the thermal peak as the band center and solves the static constraint by bisection.
* [atoms.json](atoms.json) contains pairs of integers specifying a node in thousandths and a positive weight in trillionths. The checker uses the symmetric kernels of Section 3, including for the zero node. It requires nodes in [0,1), a total below 0.83525 and a quadratic budget below 0.0093. It regenerates the partition of the plane and requires the additional 3.5-radius estimate. These restrictions and the thousandths grid for comparisons apply only to these programs. The physical question allows every real pair.

Run `python3 -B band.py band.json 500` to integrate just the trial at 0.5. For the optional graphic and floating-point comparison run `MPLBACKEND=Agg python3 figure.py` with NumPy, SciPy and Matplotlib. Build the PDF with `latexmk -pdf proof.tex` using TeX Live with newtx. The figure and its dependencies are unnecessary for the validated estimates.

## Record and reuse

[Verification notes](audit.md) · [Development record](log.md) · [Selected technical excerpts](actions.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, programs, checks, graphics and writing.

Original text, figures and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
