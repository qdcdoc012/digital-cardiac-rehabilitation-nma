# Digital cardiac rehabilitation after acute coronary syndrome or coronary revascularisation

Analysis code and study-level data for the systematic review and network meta-analysis registered as **PROSPERO CRD420261605155**. Seventy-one randomised trials contributed 113 contrasts across six outcome networks. Each trial has a common identifier across the data files. Some extraction notes and risk-of-bias judgements are in Chinese.

## Run the analyses

Use a working copy. Running a model writes its results to CSV in the corresponding directory and replaces the bundled reference tables. The analyses were checked on Linux with Python 3.12.16. Install the packages in a virtual environment using the following commands at the repository root.

```sh
python -m pip install -r requirements.txt
python reproduce.py primary
```

Open `primary/rankings.csv` and select rows where `model` is `all` and `treatment` differs from `UC`. These are the 39 comparisons with usual care reported across the six outcomes. The columns `effect`, `se`, `lower`, `upper` and `Pscore` give the effect, its standard error, the 95% confidence limits and the P-score.

Run `python reproduce.py all` for the six statistical modules listed below. Run `python reproduce.py mcmc` for the additional independent meta-regression sampling check, which requires Linux with the g++ compiler. The MCMC script compiles `regression/sampler.cpp` locally. Figure rendering commands are given separately.

| Command after `python reproduce.py` | Inputs and outputs | Manuscript location |
| --- | --- | --- |
| `primary` | `primary/input.csv` contains study contrasts and their sources. Outputs include effects, between-study heterogeneity, pairwise estimates and rankings. | Figure 4 and Appendices 8–13 and 16 |
| `network` | Uses the primary outputs to calculate direct and indirect evidence, study contributions, inconsistency and prediction intervals. | Appendices 4 and 8–13 |
| `regression` | `regression/moderators.csv` links outcome-specific study characteristics to the estimates. Each adjusted model is compared with an unadjusted fit on the same trials. | Appendices 8–13 |
| `component` | `comp/arms.csv` and `comp/contrasts.csv` supply intervention components, contrast estimates and sampling covariance. Includes checks of channel and exercise supervision coding. | Appendices 5 and 15 |
| `sensitivity` | Repeats treatment comparisons under alternative outcome and intervention coding, restrictions based on risk of bias, and single-trial omissions. | Appendix 14 |
| `certainty` | Combines network contributions with trial judgements and assesses missing evidence. Pairwise domain judgements and certainty ratings are in `cert/certainty.csv`. | Appendix 6 and Appendices 8–13 |

## Study characteristics and analysis conventions

- `studies/Trial_demographics.csv` is the descriptive source for Table 1 and Appendix 7. Of 71 trials, 66 reported age and 67 reported the proportion of women. Age was reported as a mean in 64 trials and a median in two. The age meta-regression uses reported means. Each outcome has its own set of available trials.
- The six panels A–F represent quality of life, physical activity, exercise capacity in metabolic equivalents, six-minute walk distance, peak oxygen uptake and maximal oxygen uptake. Positive effects favour the first treatment in the corresponding contrast. Quality of life and physical activity are standardised. Other outcomes retain their reported units. `UC` denotes usual or central care, and `+UC` indicates a digital intervention added to that care.
- In Figure 2, the Saarikoski trial (N29) contributes **24 and 26 randomised participants** in the application and interactive-support arms, respectively. Outcome-specific effect estimates use the reported analysis denominators. `figures/counts.csv` records the diagram counts.
- `figures/risk_of_bias/assessments.csv` records the five RoB 2 domain judgements and the overall judgement for each trial–outcome combination. The review team completed the final verification of the RoB 2 assessments. The source notes and change log document an earlier stage of the assessment process.
- For network comparisons, the team finalised the certainty decision rules after examining network estimates, as described in Appendix 6. In `cert/certainty.csv`, overall grades 0, 1, 2 and 3 indicate high, moderate, low and very low certainty. The domain scores 0, 1 and 2 indicate no, some and major concerns. Manual judgements and clinical thresholds are inputs to the grading process.
- Extracted data, effect orientation, original units, assumed standard deviations and multiarm covariance are documented in the input tables. Re-running the scripts reproduces estimates conditional on those decisions.

## Figures

Run each command from the directory in the first column. PDF or PNG output is created locally. The plotting scripts use Liberation Sans and, for the rank heatmap, Liberation Serif. Their default path is `/usr/share/fonts/truetype/liberation`. Set `LIBERATION_SANS` or, for the rank heatmap, `LIBERATION_FONTS` if the fonts are installed elsewhere.

| Directory | Command | Output |
| --- | --- | --- |
| `figures` | `python draw.py` | Figure 2 from the corrected network data, written to `art/` at the repository root |
| `figures/risk_of_bias` | `python plot.py` | Figure 3 using the domain counts |
| `primary` | `python plot.py` | Figure 4 forest plots and sensitivity panels. The final page layout is included separately as `figures/Figure4_Aligned.pdf`. |
| `figures/rank_heatmap` | `python draw.py` | Figure 5 using the 45 unrounded P-scores, including usual care |
| `figures` | `python transitivity.py` and `python channels.py` | Supplementary distributions of effect modifiers and communication-channel diagrams |
| `sens` | `python plots.py` | Supplementary sensitivity plots |

Figure 1 is the study-selection diagram. Its counts are documented in the review and Appendix 1. This repository starts from the extracted study-level data.
## Code license

The MIT License in [LICENSE](LICENSE) applies to the Python and C++ source code in this repository.
