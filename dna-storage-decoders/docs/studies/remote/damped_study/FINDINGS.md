> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# Damped Adaptive Geometric Pruning

## Main comparison

On 72 fresh codewords with matched observations, D-AGP used 39.7% less online decoding time than damped full APP. The ratio of summed paired times was 1.66× (95% stratified bootstrap interval 1.45–1.87×). Against undamped full APP it saved 45.5% (1.84×, interval 1.59–2.10×). Half time was observed on 20/72 and 24/72 blocks respectively. Average runtime did not halve.

| Decoder | Final failures | BLER | Mean seconds per block | Correct payload bits per second |
|---|---:|---:|---:|---:|
| Full APP | 16/72 | 22.2% | 11.78 | 676 |
| Damped full APP | 8/72 | 11.1% | 10.65 | 855 |
| GD-64 | 32/72 | 44.4% | 10.46 | 544 |
| Damped GD-64 | 23/72 | 31.9% | 9.38 | 743 |
| AGP | 14/72 | 19.4% | 7.92 | 1,041 |
| D-AGP | 4/72 | 5.6% | 6.42 | 1,507 |

D-AGP alone recovered five blocks missed by damped full APP. Damped full APP alone recovered one. The exact two-sided paired test gives p = 0.219, so the difference in BLER remains uncertain. Damping improved AGP by ten blocks without any paired losses (p = 0.002, exploratory). Differences are specific to the tested settings and four-round cap.

![Comparison](../../../../results/figures/remote/damped_study/results/matched.png)

## Mechanism

All 37 matched AGP retries began with identical first-round outputs. Damping grew the average second-round list from 13.9 to 41.7 candidates, reduced true-symbol exclusions from 118.4 to 23.0 per block and reduced mean second-round LDPC iterations from 16.2 to 8.9. D-AGP eventually rescued 33/37 compared with 23/37 for AGP. Damping changes both candidate selection and the prior used for drift. These results do not isolate those two effects.

![First retry](../../../../results/figures/remote/damped_study/results/retry.png)

## Additional validation

Across 180 fresh D-AGP blocks including the 72 above, 175 were decoded correctly. Of 89 that needed retries, 84 were recovered. There were no undetected parity-passing errors. The six alpha values were equally weighted. Per-scale failures were 0, 0, 1, 0, 1 and 3 out of 30. Even a zero count has a 95% upper confidence limit of 11.6%. The controls cover 12 of those 30 per setting.

The separate damping sweep reproduced all previous AGP and D-AGP round outcomes. Of four weights, 0.5 had the best measured time and fewest failures on that historical sample. This is insufficient to assert a globally optimal weight.

![Validation](../../../../results/figures/remote/damped_study/results/validation.png)
