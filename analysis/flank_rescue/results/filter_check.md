# Recombination filter variants (check_filter.py)

| Pair set | Pairs | Method | Filter | Equal to truth | Mean abs error | Max over | Max under |
| --- | ---: | --- | --- | ---: | ---: | ---: | ---: |
| R: recombinant, truth <= 50 | 77 | exact | F0 | 93.5% | 0.06 | 1 | 1 |
| R: recombinant, truth <= 50 | 77 | exact | F1 | 93.5% | 0.06 | 1 | 1 |
| R: recombinant, truth <= 50 | 77 | exact | F2 | 87.0% | 0.13 | 0 | 1 |
| R: recombinant, truth <= 50 | 77 | R2 | F0 | 85.7% | 0.29 | 12 | 1 |
| R: recombinant, truth <= 50 | 77 | R2 | F1 | 85.7% | 0.29 | 12 | 1 |
| R: recombinant, truth <= 50 | 77 | R2 | F2 | 87.0% | 0.13 | 0 | 1 |
| X: OB05 lab B copy, truth <= 50 | 39 | exact | F0 | 2.6% | 3.15 | 16 | 0 |
| X: OB05 lab B copy, truth <= 50 | 39 | exact | F1 | 5.1% | 1.31 | 2 | 0 |
| X: OB05 lab B copy, truth <= 50 | 39 | exact | F2 | 10.3% | 1.13 | 2 | 0 |
| X: OB05 lab B copy, truth <= 50 | 39 | R2 | F0 | 10.3% | 1.44 | 13 | 0 |
| X: OB05 lab B copy, truth <= 50 | 39 | R2 | F1 | 10.3% | 1.44 | 13 | 0 |
| X: OB05 lab B copy, truth <= 50 | 39 | R2 | F2 | 10.3% | 1.13 | 2 | 0 |
| C: clonal sample, truth <= 50 | 60 | exact | F0 | 98.3% | 0.02 | 0 | 1 |
| C: clonal sample, truth <= 50 | 60 | exact | F1 | 98.3% | 0.02 | 0 | 1 |
| C: clonal sample, truth <= 50 | 60 | exact | F2 | 98.3% | 0.02 | 0 | 1 |
| C: clonal sample, truth <= 50 | 60 | R2 | F0 | 98.3% | 0.02 | 0 | 1 |
| C: clonal sample, truth <= 50 | 60 | R2 | F1 | 98.3% | 0.02 | 0 | 1 |
| C: clonal sample, truth <= 50 | 60 | R2 | F2 | 98.3% | 0.02 | 0 | 1 |
| M: sample, truth 51 to 2,000 | 60 | exact | F0 | 20.0% | 3.60 | 0 | 18 |
| M: sample, truth 51 to 2,000 | 60 | exact | F1 | 20.0% | 3.60 | 0 | 18 |
| M: sample, truth 51 to 2,000 | 60 | exact | F2 | 20.0% | 3.60 | 0 | 18 |
| M: sample, truth 51 to 2,000 | 60 | R2 | F0 | 68.3% | 0.48 | 0 | 4 |
| M: sample, truth 51 to 2,000 | 60 | R2 | F1 | 68.3% | 0.48 | 0 | 4 |
| M: sample, truth 51 to 2,000 | 60 | R2 | F2 | 68.3% | 0.48 | 0 | 4 |

Change in filtered d when OB05 is the lab B copy instead of the lab A copy:

| Method | Filter | Pairs | Min change | Max change | Pairs changed by more than 2 |
| --- | --- | ---: | ---: | ---: | ---: |
| exact | F0 | 39 | 1 | 16 | 7 |
| exact | F1 | 39 | 1 | 2 | 0 |
| exact | F2 | 39 | 1 | 2 | 0 |
| R2 | F0 | 39 | 1 | 2 | 0 |
| R2 | F1 | 39 | 1 | 2 | 0 |
| R2 | F2 | 39 | 1 | 2 | 0 |
