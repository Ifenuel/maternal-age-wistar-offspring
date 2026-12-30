# Maternal age and cardiometabolic markers in Wistar rat offspring

This repository contains the processed dataset and analysis code for my pilot study comparing 3-month-old male and female Wistar rat offspring of 14-week and 30-week dams.

## Study

Five male and five female offspring from each maternal-age group were studied (n = 20). I measured birth weight, 3-month body weight, systolic and diastolic blood pressure, heart rate, cardiac protein, malondialdehyde (MDA), catalase, superoxide dismutase (SOD), and serum triglycerides and total cholesterol.

The analysis uses a two-way ANOVA with maternal age and sex as fixed factors, Tukey-Kramer pairwise comparisons, Benjamini-Hochberg q values across the 11 outcomes, and leave-one-out sensitivity checks.

## Files

- `data/master_final_endpoint.csv`: processed data, one row per offspring.
- `data/results_table.csv`: group means, standard errors, P values, effect sizes and q values.
- `data/tukey.csv`: Tukey-Kramer pairwise comparisons.
- `data/sensitivity.csv`: leave-one-out P value ranges.
- `analysis.py`: recreates the tables from the processed data.
- `make_figures.py`: recreates the five figures in the manuscript.

## Run

```bash
python analysis.py
python make_figures.py
```

Both scripts read from `data/`. The analysis script writes its tables into `data/`, and the figure script writes PNG files into `figures/`.

## Citation

Awoyo, E. I., & Jeje, S. O. (2026). *Maternal age and cardiometabolic and cardiac oxidative stress markers in adult Wistar rat offspring: A pilot study* [Manuscript]. GitHub. https://github.com/Ifenuel/maternal-age-wistar-offspring
