# Component network meta-analysis

Run these commands in this directory with Python 3, NumPy and SciPy installed. Each script overwrites its derived CSV files.

```
python cnma.py
python profile_fit.py
python extended.py
```

The two input tables are arms.csv (arm coding, alternatives and extraction notes) and contrasts.csv (trial-level effects and sampling covariance). Original extraction notes include Chinese text. A–F follow the six panels of the forest plot. The same trial can contribute to more than one outcome.

The first script reproduces the original additive analysis, selected model comparisons, sensitivity analyses and trial omissions. The second gives combination-specific estimates in each connected network. The third expands the interaction search to all estimable single terms and pairs among the seven candidate terms. The Word tables use extended_model_tests.csv for these comparisons. The script also calculates isolated trial counts and checks alternative coding of social messaging, telephone support and on-site supervision. The channel definitions and trial identifiers are in extended.py.

These scripts start from the supplied extractions. Reproduction confirms numerical consistency given those inputs. The original reports, unit interpretations, coding decisions and author communications still require investigator oversight.
