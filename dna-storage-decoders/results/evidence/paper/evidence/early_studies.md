# Earlier four-round studies

These tables are excerpts of the original thread. These runs used extrinsic feedback and the earlier implementation. Times are per block and include all rounds that ran. None of these rows is added to the 20-round study.

## Study design

| Experiment | Size | Purpose |
|---|---:|---|
| Six-method comparison | 72 fresh blocks × 6 methods | Compare reliability and runtime |
| Damping parameter sweep | 36 previous blocks × 4 weights | Investigate damping strength |
| Additional D-AGP validation | 108 fresh blocks | Independently assess reliability |

## Six methods on the same 72 blocks

| Decoder | Failed blocks | BLER | Mean time per block | Speedup |
|---|---:|---:|---:|---:|
| Full APP | 16/72 | 22.22% | 11.78 s | 1.00× |
| Damped full APP | 8/72 | 11.11% | 10.65 s | 1.11× |
| GD-64 | 32/72 | 44.44% | 10.46 s | 1.13× |
| Damped GD-64 | 23/72 | 31.94% | 9.38 s | 1.26× |
| AGP | 14/72 | 19.44% | 7.92 s | 1.49× |
| **D-AGP** | **4/72** | **5.56%** | **6.42 s** | **1.84×** |

## D-AGP on 180 blocks including those 72

| α | Successful blocks | BLER | Average runtime |
|---:|---:|---:|---:|
| 0.80 | 30/30 | 0% | 3.62 s |
| 1.00 | 30/30 | 0% | 4.56 s |
| 1.05 | 29/30 | 3.33% | 5.74 s |
| 1.10 | 30/30 | 0% | 5.67 s |
| 1.15 | 29/30 | 3.33% | 8.56 s |
| 1.20 | 27/30 | 10.00% | 11.73 s |
| **Overall** | **175/180** | **2.78%** | **6.65 s** |

## Damping sweep using the same 36 blocks for each weight

| λ | Failed blocks | BLER | Average runtime |
|---:|---:|---:|---:|
| 0.25 | 1/36 | 2.78% | 6.44 s |
| **0.50** | **0/36** | **0%** | **6.05 s** |
| 0.75 | 3/36 | 8.33% | 6.92 s |
| 1.00 | 8/36 | 22.22% | 7.38 s |

## First retry on the 37 paired blocks requiring a second AGP round

| Second-round metric | AGP | D-AGP |
|---|---:|---:|
| Average candidates per position | 13.88 | 41.66 |
| Correct symbols excluded per block | 118.38 | **23.00** |
| Average LDPC iterations | 16.22 | **8.92** |
| Eventually recovered blocks | 23/37 | **33/37** |
