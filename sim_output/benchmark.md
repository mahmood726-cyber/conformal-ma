# conformal-ma coverage benchmark

Nominal coverage 0.95; 1500 reps/cell; seed 20260619; band = +/- 3 Monte Carlo SE.

| law | k | n | standard | HKSJ | conformal | verdict (std/hksj/conf) |
|---|---|---|---|---|---|---|
| normal | 6 | 1500 | 0.973+/-0.013 | 0.963+/-0.015 | 0.869+/-0.026 | OVER/PASS/UNDER |
| normal | 10 | 1500 | 0.957+/-0.016 | 0.953+/-0.017 | 0.932+/-0.019 | PASS/PASS/PASS |
| normal | 20 | 1500 | 0.955+/-0.016 | 0.955+/-0.016 | 0.965+/-0.014 | PASS/PASS/OVER |
| t3 | 6 | 1500 | 0.978+/-0.011 | 0.971+/-0.013 | 0.865+/-0.026 | OVER/OVER/UNDER |
| t3 | 10 | 1500 | 0.971+/-0.013 | 0.969+/-0.013 | 0.939+/-0.019 | OVER/OVER/PASS |
| t3 | 20 | 1500 | 0.949+/-0.017 | 0.948+/-0.017 | 0.958+/-0.016 | PASS/PASS/PASS |
| skew | 6 | 1500 | 0.975+/-0.012 | 0.967+/-0.014 | 0.875+/-0.026 | OVER/OVER/UNDER |
| skew | 10 | 1500 | 0.969+/-0.013 | 0.965+/-0.014 | 0.931+/-0.019 | OVER/OVER/PASS |
| skew | 20 | 1500 | 0.954+/-0.016 | 0.954+/-0.016 | 0.969+/-0.013 | PASS/PASS/OVER |
| mixture | 6 | 1500 | 0.985+/-0.010 | 0.976+/-0.012 | 0.886+/-0.025 | OVER/OVER/UNDER |
| mixture | 10 | 1500 | 0.973+/-0.013 | 0.966+/-0.014 | 0.940+/-0.018 | OVER/OVER/PASS |
| mixture | 20 | 1500 | 0.959+/-0.015 | 0.959+/-0.015 | 0.967+/-0.014 | PASS/PASS/OVER |

## Verdict counts

- **standard**: PASS=5 UNDER=0 OVER=7
- **hksj**: PASS=6 UNDER=0 OVER=6
- **conformal**: PASS=5 UNDER=4 OVER=3
