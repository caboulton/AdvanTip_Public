# Normal Form Time Series Generator

R functions for generating stochastic time series from bifurcation normal forms, for use in early warning signal (EWS) analysis and deep learning model training.

Two functions are provided:

- **`generate_ts()`** — generates time series moving towards, away from, or remaining constant relative to a bifurcation
- **`generate_ttt_ts()`** — generates time series approaching a bifurcation with a known distance to tipping, for training regression models

---

## Requirements

R (no additional packages required beyond base R).

---

## Functions

### `generate_ts()`

Generates labelled time series from three normal form bifurcations. Each series is categorised by normal form and by its directional relationship to the bifurcation: moving towards, moving away, or remaining at a constant distance.

**Source file:** `3category_norm_form_generation.R`

#### Usage

```r
source("3category_norm_form_generation.R")

generate_ts(x, ts_length=1500, from='all', direction='all',
            r_min=-10, r_max=-1, r_diffs=8,
            f_range=c(0.01, 0.2), h=1/12,
            detrend=TRUE, mix=FALSE)
```

#### Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `x` | — | Number of time series per normal form per direction |
| `ts_length` | `1500` | Length of each time series |
| `from` | `'all'` | Normal form: `'all'`, `'saddle'`, `'pitchfork'`, or `'transcritical'`. `'all'` generates `x` series from each of the 3 normal forms |
| `direction` | `'all'` | Direction: `'all'`, `'towards'`, `'away'`, or `'constant'`. `'all'` generates `x` series for each of the 3 directions |
| `r_min` | `-10` | Minimum value of the starting bifurcation parameter |
| `r_max` | `-1` | Maximum value of the starting bifurcation parameter |
| `r_diffs` | `8` | Maximum change in bifurcation parameter across the series |
| `f_range` | `c(0.01, 0.2)` | Range of noise standard deviation |
| `h` | `1/12` | Euler-Maruyama timestep (default simulates monthly observations) |
| `detrend` | `TRUE` | If `TRUE`, removes the moving equilibrium from saddle-node series. Not needed for pitchfork or transcritical as their equilibrium is 0 |
| `mix` | `FALSE` | If `TRUE`, randomises the order of output series for blind testing |

#### Total series generated

With default settings (`from='all'`, `direction='all'`): `x * 3 * 3 = 9x` series total.

#### Output

Two timestamped CSV files:

- `3category_norm_form_[x]_[ts_length]_[from]_[direction]_[timestamp].csv` — time series matrix, one row per series
- `3category_norm_form_info_[x]_[ts_length]_[from]_[direction]_[timestamp].csv` — metadata with columns `norm_form`, `direct`, `r_start`, `r_end`

#### Examples

```r
# Generate 1000 series of each type from all normal forms and all directions
generate_ts(1000)

# Generate 500 saddle-node series moving towards tipping only
generate_ts(500, from='saddle', direction='towards')

# Generate 200 pitchfork series of length 1000, mixed order
generate_ts(200, ts_length=1000, from='pitchfork', mix=TRUE)

# Generate with higher noise range
generate_ts(1000, f_range=c(0.05, 0.3))
```

---

### `generate_ttt_ts()`

Generates time series approaching a bifurcation with a known, stratified distance to tipping. Designed for training regression models that predict how far away tipping is. The distance to tipping is sampled evenly across 100-step bins between `close` and `far` to ensure balanced coverage across the full range.

**Source file:** `time_to_tip_norm_form_generation.R`

#### Usage

```r
source("time_to_tip_norm_form_generation.R")

generate_ttt_ts(x, ts_length=1500, from='all',
                far=1600, close=100,
                r_min=-10, r_max=-1,
                f_range=c(0.01, 0.2), h=1/12,
                detrend=TRUE, mix=FALSE)
```

#### Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `x` | — | Number of time series per normal form. Ideally a multiple of `(far - close) / 100` for even bin coverage |
| `ts_length` | `1500` | Length of each time series |
| `from` | `'all'` | Normal form: `'all'`, `'saddle'`, `'pitchfork'`, or `'transcritical'`. `'all'` generates `x` series from each of the 3 normal forms (`3x` total) |
| `far` | `1600` | Maximum distance to tipping to generate. Must be a multiple of 100 |
| `close` | `100` | Minimum distance to tipping to generate. Must be a multiple of 100 |
| `r_min` | `-10` | Minimum value of the ending bifurcation parameter |
| `r_max` | `-1` | Maximum value of the ending bifurcation parameter |
| `f_range` | `c(0.01, 0.2)` | Range of noise standard deviation |
| `h` | `1/12` | Euler-Maruyama timestep (default simulates monthly observations) |
| `detrend` | `TRUE` | If `TRUE`, removes the moving equilibrium from saddle-node series |
| `mix` | `FALSE` | If `TRUE`, randomises the order of output series for blind testing |

#### Notes on `x` and binning

Distances to tipping are sampled evenly in 100-step bins between `close` and `far`. The number of bins is `(far - close) / 100`. For perfectly even coverage, `x` should be a multiple of this value. A warning is printed if it is not, in which case the final bin (`far - 100` to `far`) will contain fewer series.

Series where the bifurcation parameter starting value falls below -15 are automatically resampled. Series that tip during simulation (due to stochastic noise) are also detected and resampled within the same distance-to-tipping bin.

#### Total series generated

With default settings (`from='all'`): `x * 3` series total.

#### Output

Two timestamped CSV files:

- `time_to_tip_norm_form_[x]_[ts_length]_[from]_[timestamp].csv` — time series matrix, one row per series
- `time_to_tip_norm_form_info_[x]_[ts_length]_[from]_[timestamp].csv` — metadata with columns `norm_form`, `time_to_tip`, `r_start`, `r_end`. `time_to_tip` is the number of timesteps from the end of the series to the bifurcation point

#### Examples

```r
# Generate 1500 series from all normal forms (must be multiple of 15 bins)
generate_ttt_ts(1500)

# Generate 1000 saddle-node series with tipping between 200 and 1000 timesteps away
generate_ttt_ts(1000, from='saddle', far=1000, close=200)

# Generate 3000 series of length 1000, mixed order
generate_ttt_ts(3000, ts_length=1000, mix=TRUE)
```

---

## Normal forms

All series are simulated using the Euler-Maruyama method. The three normal forms implemented are:

**Saddle-node (fold):** `dx = (r + x²) dt + σ dW`
The stable equilibrium is at `x* = -√(-r)`. The system tips when `r` crosses 0. When `detrend=TRUE` the equilibrium trajectory is subtracted so the output has mean zero.

**Pitchfork:** `dx = (rx - x³) dt + σ dW`
The stable equilibrium is at `x* = 0` for `r < 0`. No detrending required.

**Transcritical:** `dx = (rx - x²) dt + σ dW`
The stable equilibrium is at `x* = 0` for `r < 0`. No detrending required.

In all cases the bifurcation parameter `r` is linearly forced from a starting value (sampled from `[r_min - r_diffs, r_max]`) towards zero, and the series ends before the bifurcation is reached.

---

## Author

Chris A. Boulton, University of Exeter, UK. April 2026.

---

## License

MIT License

Copyright (c) 2026 Chris A. Boulton

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
