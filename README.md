# shelf-life-estimator

[![ci](https://github.com/andrew-myers-collab/shelf-life-estimator/actions/workflows/ci.yml/badge.svg)](https://github.com/andrew-myers-collab/shelf-life-estimator/actions/workflows/ci.yml)

A stability study gives a few test results per batch over time. The shelf life must come from a
statistical bound, not from the last time point that met the specification. This tool fits a
linear regression in time for each attribute, tests whether the batches can be pooled (analysis of
covariance at significance 0.25), and reports the time at which the one-sided 95% confidence bound
of the mean line meets the specification limit. It is written in Python 3 with the standard library
only, including its own Student t and F distributions.

The result is a statistical estimate for review by a qualified person. All data is synthetic.

## Quick start

```
python tools/gen_samples.py
python -m shelflife estimate samples/study.csv --spec samples/spec.json --max-months 36
python -m shelflife poolability samples/study.csv --attribute IMP-A
python -m shelflife fit samples/study.csv --attribute ASSAY --batch DEMO-B1
python -m unittest discover -s tests -t .
```

Commands:

- `estimate STUDY.csv --spec SPEC.json [--attribute A] [--confidence 0.95] [--alpha-pool 0.25] [--max-months M | --no-cap] [--format text|json|csv] [--svg DIR]`.
  Exit 0: an estimate for every attribute. Exit 1: at least one attribute has no estimate (SLE020 or SLE021). Exit 2: input error (SLE090).
- `poolability STUDY.csv --attribute A [--alpha-pool 0.25] [--format text|json]`: ANCOVA table and the chosen model.
- `fit STUDY.csv --attribute A --batch B`: slope, intercept, their standard errors, residual SD, n, df.

## Input formats

`STUDY.csv`, one row per test result (repeat results at one time point are separate rows):

```
batch,attribute,time_months,value
DEMO-B1,ASSAY,0,100.5
DEMO-B1,ASSAY,3,100.1
```

`SPEC.json`:

```json
{"attributes": {
  "ASSAY": {"unit": "% label claim", "lower": 95.0, "upper": 105.0, "trend": "decrease"},
  "IMP-A": {"unit": "%", "upper": 0.50, "trend": "increase"},
  "PH":    {"unit": "pH units", "lower": 6.0, "upper": 7.5, "trend": "either"}}}
```

`trend` is `decrease` (lower bound against the lower limit), `increase` (upper bound against the
upper limit) or `either` (both bounds against both limits; the earlier crossing wins).

## Method

For k batches with n results in total, x = time in months and y = value:

1. Separate model: fit each batch alone. SSE_full = sum of batch SSE, df_full = n - 2k.
2. Common slope: b = sum_i Sxy_i / sum_i Sxx_i (within-batch sums), a_i = ybar_i - b xbar_i, df_cs = n - k - 1.
3. Pooled: one line through all points, df_p = n - 2.
4. Slope test: F_s = ((SSE_cs - SSE_full)/(k - 1)) / (SSE_full/df_full).
   Intercept test (only when p_slope >= alpha_pool): F_i = ((SSE_p - SSE_cs)/(k - 1)) / (SSE_cs/df_cs).
   p-values come from the F upper tail P(F > f; d1, d2) = I_{d2/(d2 + d1 f)}(d2/2, d1/2).
5. Confidence bound of the mean at time x, one-sided, t = t_{0.95, df} of the chosen model, s = sqrt(SSE/df):
   - pooled or single batch: yhat = a + b x, se = s sqrt(1/n + (x - xbar)^2 / Sxx);
   - common slope, batch i: yhat = a_i + b x, se = s sqrt(1/n_i + (x - xbar_i)^2 / sum_j Sxx_j);
   - separate, batch i: the batch's own fit, s and df.
   Lower bound = yhat - t se; upper bound = yhat + t se.
6. Crossing: the smallest x >= 0 where the bound meets the limit. The search runs from 0 to
   5 x max(time) in steps of 0.01 month, then bisection to 1e-4. Shelf life = floor(crossing).
   For common-slope and separate models, the result is the minimum over batches (`limiting_batch`).
7. Cap: `--max-months M`, else 2 x max(time). Shelf life = min(estimate, cap) and SLE010 reports the cap.
   No crossing inside the search range gives the cap (SLE010), or SLE021 with `--no-cap`.

### Model choice flow

```
one batch? ── yes ──> single (no test)
   │ no
p_slope < 0.25? ── yes ──> separate (minimum over batches)
   │ no
p_intercept < 0.25? ── yes ──> common-slope (minimum over batches)
   │ no
pooled
```

A batch with fewer than 3 distinct time points (SLE001) is not used in the ANCOVA. It is used only
in a pooled fit; with other models it is skipped and the finding names it.

### Worked example (sample ASSAY, pooled)

The ANCOVA gives p_slope = 0.4929 and p_intercept = 0.8691, so the model is pooled. The pooled fit
on n = 21 results gives a = 100.5204, b = -0.16587 %/month, s = 0.2536, df = 19, xbar = 10.2857,
Sxx = 1288.29, t_{0.95,19} = 1.7291. At x = 31.6084 months:

- yhat = 100.5204 - 0.16587 x 31.6084 = 95.2775
- se = 0.2536 x sqrt(1/21 + (31.6084 - 10.2857)^2 / 1288.29) = 0.16050
- lower bound = 95.2775 - 1.7291 x 0.16050 = 95.0000, the lower limit.

The crossing is 31.6 months and the shelf life estimated by this method is 31 months.

### Findings

| Code | Level | Meaning |
|---|---|---|
| SLE001 | warning | batch has fewer than 3 distinct time points (used only in pooled fits) |
| SLE002 | warning | slope sign is against `trend`; the estimate still runs |
| SLE003 | info | a value at time 0 is already outside the limit |
| SLE010 | info | shelf life capped |
| SLE011 | info | model chosen and both p-values |
| SLE020 | error | bound outside the limit at time 0: no shelf life |
| SLE021 | error | no crossing within the search range with `--no-cap` |
| SLE090 | input error (exit 2) | bad column, non-number, negative time, attribute not in spec, df <= 0, confidence outside (0.5, 0.999) |

## Sample output

`python -m shelflife estimate samples/study.csv --spec samples/spec.json --max-months 36`:

```
ASSAY  model=pooled  slope=-0.166 %/month  bound=lower  limit 95.0  crossing 31.6 months  shelf life 31 months
IMP-A  model=common-slope  slope=0.012 %/month  bound=upper  limit 0.5  crossing 29.3 months  shelf life 29 months
PH  model=separate  slope=0.003 pH/month  bound=both  limit 6.0/7.5  no crossing within 120 months  shelf life 36 months (capped)

ASSAY: model pooled  p_slope=0.4929  p_intercept=0.8691  n=21  df=19  s=0.2536  t=1.729
  batches: DEMO-B1, DEMO-B2, DEMO-B3
  SLE011 info: model pooled (p_slope=0.4929, p_intercept=0.8691, alpha_pool=0.25)

IMP-A: model common-slope  p_slope=0.8137  p_intercept=0.0000  n=21  df=17  s=0.01011  t=1.740, limiting batch DEMO-B3
  batches: DEMO-B1, DEMO-B2, DEMO-B3
  SLE011 info: model common-slope (p_slope=0.8137, p_intercept=0.0000, alpha_pool=0.25)

PH: model separate  p_slope=0.0611  p_intercept=not tested  n=21  df=5  s=0.02177  t=2.015, limiting batch DEMO-B3
  batches: DEMO-B1, DEMO-B2, DEMO-B3
  SLE011 info: model separate (p_slope=0.0611, p_intercept=not tested, alpha_pool=0.25)
  SLE010 info: no crossing within 120 months; shelf life capped at 36 months

shelf life (shortest): 29 months, limited by IMP-A
Estimated by this method; the result is a statistical estimate for review by a qualified person.
```

`python -m shelflife poolability samples/study.csv --attribute IMP-A`:

```
IMP-A: poolability by ANCOVA, alpha_pool=0.25, batches=3
source                              SS   df          MS         F        p
slopes                      4.7077e-05    2  2.3539e-05     0.209   0.8137
intercepts                    0.029295    2    0.014648   143.414   0.0000
residual (separate)          0.0016892   15  0.00011261
residual (common slope)      0.0017363   17  0.00010214
residual (pooled)             0.031032   19   0.0016332
model: common-slope
```

The sample `study_separate.csv` has one batch with twice the slope; it gives model `separate` for
ASSAY. The PH attribute with `--no-cap` gives SLE021 and exit 1. `bad.csv` has a negative time and
gives exit 2.

Plot (`--svg docs`): points per batch, mean line (solid), confidence bound (dashed), limit, crossing.

![IMP-A plot](docs/IMP-A.svg)

## Design notes

- Own t and F functions: the regularized incomplete beta comes from the Lentz continued fraction with
  `math.lgamma` (tolerance 1e-12, 300 steps). The t quantile is a bisection on [0, 1000]. This keeps
  the tool free of numpy and scipy; the tests check reference t quantiles and an F tail against direct
  numerical integration.
- Why 0.25 for poolability: the test is there to protect against pooling batches that differ. A large
  significance level gives the test more power to find a difference, so batches are pooled only when
  the data give little sign of a difference. ICH Q1E sets this level.
- Why floor: the shelf life is a whole number of months, and rounding up would put the label time past
  the point where the bound meets the limit.
- The default cap (2 x the longest time point) is a simple guard against long extrapolation. Use
  `--max-months` to set the value that your evaluation supports.

## Limits

- Linear model in time only; no log or other transforms, no Arrhenius or kinetic models.
- One storage condition per run; no accelerated or intermediate condition rules.
- Fixed-effects ANCOVA only; no random-effects (mixed) model, no bracketing or matrixing.
- Confidence bound of the mean only; no prediction or tolerance intervals.
- The default cap does not apply the "not more than 12 months beyond the long-term data" part of the
  extrapolation guidance. Extrapolation is a judgment for the reviewer, not a tool output.
- The tool does not say that a shelf life is approved, valid or compliant.

## References

- ICH Q1E, Evaluation for Stability Data, Step 4, 6 February 2003.
  - One-sided 95% confidence limit of the mean curve: Appendix B, B.1 (single batch) and Section 2.4.1.2.2.
  - Poolability by ANCOVA at significance 0.25: Appendix B, B.2.1 and B.2.1.1.
  - Extrapolation context (cap): Section 2.3 and Section 2.4.1 with Appendix A (decision tree).
- Consolidated ICH Q1 (stability testing of drug substances and drug products; supersedes Q1A to Q1F
  and Q5C): reported as adopted at Step 4 on 19 November 2026 with publication pending. This build did
  not re-check ich.org. Until the consolidated text is published, the section numbers above refer to
  ICH Q1E; map them to the consolidated Q1 when it is available.
- Least-squares and ANCOVA formulas are standard textbook material; no text is copied.

## License

MIT. See `LICENSE`.
