# qcbench

A small, dependency-free Python package with two tools for the **quality-control figures of an analytical batch**:

1. **`lod`** computes limits of detection and quantification from replicate results and from a calibration line.
2. **`recovery`** summarises spike recovery and reference-material recovery against an acceptance window.

It was written for the determination of toxic elements (lead, cadmium, arsenic) in processed fruit products by atomic absorption and ICP-MS. Nothing in the code is specific to those analytes or instruments.

> **Status: software only.** qcbench does arithmetic on results that you supply. It is not a validated analytical method, it has not been reviewed or endorsed by the U.S. Food and Drug Administration, AOAC INTERNATIONAL, ISO or any other body, and the example data in this repository are synthetic.

## Install

Python 3.9 or later. No other packages are required.

```
pip install .
```

Or run it without installing, from the repository folder:

```
set PYTHONPATH=src        (Windows)
export PYTHONPATH=src     (macOS, Linux)
python -m qcbench --help
```

## Tool 1: lod

```
python -m qcbench lod --replicates blanks.csv --calibration calibration.csv --out limits.md
```

Give either file or both.

**Replicates** of a blank or a low-level sample, in concentration units:

```
analyte,value
Pb,0.21
Pb,0.35
```

For each analyte: the mean, the standard deviation s, **LOD = 3 s**, **LOQ = 10 s**, and **MDL = t s**, where t is the one-sided 99% Student's t value for n − 1 degrees of freedom (3.143 for seven replicates).

**Calibration** points:

```
analyte,concentration,signal
Pb,0,0.002
Pb,5,0.064
```

For each analyte: slope, intercept, r squared, the residual standard deviation s of the regression, **LOD = 3.3 s / slope** and **LOQ = 10 s / slope**.

The conventions differ. State in your protocol which one you use, and do not mix them.

## Tool 2: recovery

```
python -m qcbench recovery recovery.csv --low 80 --high 120 --out recovery.md
```

```
analyte,kind,sample_id,measured,expected,background
Pb,spike,SPK-01,14.6,10,4.9
Pb,crm,CRM-01,24.1,25,
```

- `kind` is `spike` or `crm`.
- For a spike, `expected` is the amount added and `background` is the result for the unspiked sample: recovery = (measured − background) / expected.
- For a reference material, `expected` is the certified value: recovery = measured / expected.

For each analyte and kind: the number of results, mean recovery, standard deviation, range, the 95% confidence interval of the mean, the bias (mean − 100), whether the bias is significant (the interval does not include 100), and the results outside the acceptance window. The default window is 80% to 120%; set the window your protocol requires.

## Example

The files in `examples/` are **synthetic**, made with `python -m qcbench synth`. `example_lod.md` and `example_recovery.md` are the reports produced from them. They show the output format only.

## In Python

```python
from qcbench import limits_from_replicates, limits_from_calibration, summarise_recovery

r = limits_from_replicates([0.21, 0.35, 0.18, 0.40, 0.27, 0.31, 0.22], "Pb")
print(r.lod_3s, r.loq_10s, r.mdl_t99)
```

## Formulas

See [docs/method.md](docs/method.md).

## Limits you should know about

- A detection limit from seven or ten replicates is itself uncertain. Report how it was obtained.
- The replicate limits are in the unit of the values you enter. Enter concentrations, not instrument signals.
- The calibration limits assume a straight line with constant scatter. The tool notes a low r squared but does not test the assumption.
- A recovery within the window says nothing about a matrix that was not tested.

## Tests

```
python -m unittest discover -s tests
```

## Citing

See [CITATION.cff](CITATION.cff).

## Licence

MIT. See [LICENSE](LICENSE).

## Acknowledgement

The code was written with the help of an AI coding assistant. The author reviewed it and is responsible for its content.
