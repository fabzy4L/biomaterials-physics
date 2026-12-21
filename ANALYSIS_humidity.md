# Calibration of my humidity sensor against saturated salts

Fabian Alvarez-Primo, 2026-12-21. Data: the printed output of my R notebook
(`data/raw/humidity_sensor_lm.nb.html`), recovered by `src/biophys/humidity.py`. Every number below
comes from `scripts/humidity_analysis.py` ([results](docs/humidity_results.json)).

## Introduction

The sensor is an Arduino/ESP32 readout that I built. The notebook does not name the sensor chip,
so I do not know its model or its stated accuracy. A collaborator put it over saturated NaCl and
saturated MgCl2 solutions at room temperature (taken as 25 °C) and logged the reading every
10 min for 150 min. The notebook compared the mean of the last seven readings with the reference
RH of each salt. This pass asks three things: how fast the sensor approaches its final reading,
how large its error is at each salt, and what a two-point calibration would correct.

## Methods

Data. The notebook prints the readings as paged tables embedded in the HTML as one line of JSON
each. The 16-row table (columns `dT.10.m.`, `NaCl`, `MgCl`, 0 to 150 min) is the first line that
starts with `{"columns":[` and is the one the notebook builds its 0 to 150 min analyses on. The
7-row table (rows 10 to 16, 90 to 150 min, n = 7) is the second such line and equals rows 10 to 16
of the first. The two other tables of that kind in the file are multiple-comparison outputs. The
notebook's own non-parametric data frames (`Nonparametric.study...`) are never printed, only used,
so I work from the printed wide-format table. The readings are whole percent RH (integers), so
I assume a rounding uncertainty of 1/√12 = 0.29 % RH per reading.

Reference. I use 75.29 % (NaCl) and 32.78 % (MgCl2) at 25 °C from Greenspan 1977 (J Res NBS
81A:89, doi:10.6028/jres.081A.011), the standard tabulation my notebook also used. I did not re-read the
table in this pass, and I do not use its temperature dependence. The notebook uses
32.79 for MgCl2. I treat the references as exact.

Approach to equilibrium. I fit RH(t) = RH_eq + (RH_0 − RH_eq) exp(−t/τ) to the 16 readings of
each salt by least squares. The model form is my assumption (one time constant). Standard errors
come from the residual variance. The fit with fixed σ = 0.29 % RH is in the results file and gives
smaller errors because the residuals are larger than the rounding.

Two-point calibration. Sensor reading y = a + s·x, with x the true RH. From the two mean readings
(90 to 150 min), s = (y₂ − y₁)/(x₂ − x₁) and a = y₁ − s·x₁. The uncertainty of each mean is the
standard error of the seven readings combined with the 0.29 rounding term (not reduced by
averaging). The uncertainty is propagated with the analytic partial derivatives and checked by
Monte Carlo (200,000 draws).

## Results

Notebook check, n = 7 (90 to 150 min).

| Salt | Mean observed (% RH) | SD | Reference | Error, reference minus mean | RMSE |
|---|---|---|---|---|---|
| NaCl | 60.14 | 0.38 | 75.29 | 15.15 | 15.15 |
| MgCl2 | 17.14 | 0.38 | 32.79 (notebook) | 15.65 | 15.65 |

The means and errors reproduce the notebook's printed values (60.14286, 17.14286, 15.14714,
15.64714). The notebook's RMSE line takes the square after the mean; because the seven readings
barely scatter, the root-mean-square error comes out the same, 15.15 (NaCl) and 15.65 (MgCl2
against 32.79). The notebook's 18.04 and 15.165 are the absolute mean errors against all
16 readings (means 57.25 and 17.625), so they include the warm-up.

Approach to equilibrium (0 to 150 min).

| Salt | RH_0 (fit) | RH_eq (fit) | τ (min) | Remaining at 90 min | Largest residual |
|---|---|---|---|---|---|
| NaCl | 45.3 ± 1.2 | 60.4 ± 0.6 | 28.5 ± 5.2 | 4.2 % | 3.8 % RH |
| MgCl2 | none | none | none | none | 1.2 % RH |

NaCl: the readings go 47, 46, 53, 57, 58 and reach 60 by 90 min and 61 at 150 min. The fit leaves
4.2 % of the fitted step (15.2 % RH) at 90 min, about 0.6 % RH, and 0.5 % at 150 min. The fit is
not good at the start: the largest residual is 3.8 % RH, and the dip to 46 at 10 min is not
described by a single exponential. Dropping
the t = 0 reading changes the answer to τ = 15.1 ± 1.6 min and RH_eq = 59.8 ± 0.2, so τ depends on
the first reading and I would call it 15 to 30 min.

MgCl2: there is no step to fit. The sensor read 17 at t = 0, rose to 19 at 20 min, and came back
to 17 by 100 min. The fit returns a time constant of order 10⁶ min, which I report as not
identifiable. This sensor reading started at the final level, so a time constant cannot be taken
from it.

Two-point calibration. Reading = −16.01 + 1.0115 × true RH. The offset is −16.0 ± 0.62 % RH and
the gain 1.0115 ± 0.0107 (Monte Carlo: 0.62 and 0.0107). The gain is within one standard
uncertainty of 1, so the data are consistent with a pure offset of about −16 % RH. Using 32.79
instead of 32.78 changes the gain to 1.0118 and the offset to −16.03.

| Salt | Mean reading | Error before | Error after | Corrected RH, 1σ |
|---|---|---|---|---|
| NaCl | 60.14 | −15.15 | 0 | 75.29 ± 0.43 |
| MgCl2 | 17.14 | −15.64 | 0 | 32.78 ± 0.43 |

The error after calibration is zero at both salts by construction. Between them, the corrected RH
for readings of 20, 30, 40, 50 and 60 is 35.6, 45.5, 55.4, 65.3 and 75.1, each with
a 1σ uncertainty of 0.36 to 0.43 % RH.

The notebook's own literature table (its source is a PDF link, not checked) lists 75.8 (NaCl) and
33.2 (MgCl2) at 25 °C, which are 0.51 and 0.42 above the values I use. I did not use that table.

## Discussion

The error is 15 to 16 % RH low at both salts, and 90 min is far longer than needed for NaCl (τ of
15 to 30 min). So the gap to the reference is not an unfinished approach. It is an offset in the
sensor or the readout, and a two-point correction removes it at the two points. I would check the readout chain in my build (ADC reference, scaling)
before blaming the sensor chip, but I have not tested that.

A salt chamber that is slow to equilibrate also drifts, so a reading that is still creeping (NaCl
60 to 61 over the last hour, MgCl2 18 to 17) reflects both the chamber and the sensor. I cannot
separate the two from one run.

## Limitations

- Two points, both at one temperature. Linearity between them and above 75 % RH is untested.
- The room temperature was not recorded; 25 °C is assumed, and both reference values change with
  temperature. I did not verify the temperature dependence.
- The Greenspan values were not re-read from the paper's table in this pass. Greenspan's own
  uncertainty on each fixed point is not included.
- Readings are integers, the rounding SD of 0.29 is an assumption, and the true sensor resolution
  is unknown.
- One run, one sensor, one collaborator's chamber. The uncertainties describe the scatter of these
  readings, not unit-to-unit or run-to-run variation.
- The first-order model is assumed. NaCl residuals reach 3.8 % RH, so τ is a rough number.

## Next

- Repeat the run with the sensor already at room humidity for both salts, logging chamber
  temperature, and add a third salt (a mid-range fixed point) to test linearity.
- Open Greenspan 1977 and enter the table values and uncertainties for 20 to 30 °C.
- Check the readout chain (ADC reference, scaling) for a fixed offset near −16 % RH.

## Declarations

Prepared with Claude Code (Anthropic) as an assistant. The readings were taken by a collaborator;
the analysis, interpretation and any errors are mine. No experiment was run for this write-up; the
numbers are computed from the notebook's printed readings.
