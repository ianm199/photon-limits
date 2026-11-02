# Bench report

## certifier-dense-synth

component certifier (dense-ldos); unit: certificate; tiers fast, pod

sources: 3549954ab600 (HEAD, tree 08ffcef3); b3e7c22c033f (HEAD, tree 08ffcef3)

hosts: c8a.4xlarge: AMD EPYC 9R45, 16 thread(s); desktop: AMD Ryzen 9 9950X 16-Core Processor, 8 thread(s)

| instance | host | n | n_real | total | proof_F_nu | proof_F(y) | proof_F(y') | exit | read | alloc | GFLOP/s (top phase) | peak RSS | load1 | status | certified | gap to ref |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| dense-synth-500 | desktop | 501 | – | 113 ms | 50 ms (44%) | 30 ms (27%) | 30 ms (27%) | 3.14 ms (3%) | 0 µs (0%) | 0 µs (0%) | – | 100 MB | 18 | certified | 85.16841985 | +3.55e-04 |
| dense-synth-707 | desktop | 708 | – | 232 ms | 80 ms (34%) | 60 ms (26%) | 70 ms (30%) | 2.17 ms (1%) | 20 ms (9%) | 0 µs (0%) | – | 100 MB | 18 | certified | 120.6991651 | +4.96e-04 |
| dense-synth-1000 | desktop | 1001 | – | 611 ms | 230 ms (38%) | 180 ms (29%) | 180 ms (29%) | 513 µs (0%) | 20 ms (3%) | 0 µs (0%) | – | 100 MB | 18 | certified | 170.8823588 | +1.39e-03 |
| dense-synth-1414 | desktop | 1415 | – | 1.66 s | 620 ms (37%) | 550 ms (33%) | 460 ms (28%) | 3.28 ms (0%) | 30 ms (2%) | 0 µs (0%) | – | 134 MB | 20 | certified | 241.0418713 | +1.95e-03 |
| dense-synth-2000 | desktop | 2001 | – | 7.99 s | 2.96 s (37%) | 2.56 s (32%) | 2.23 s (28%) | 14.9 ms (0%) | 210 ms (3%) | 20 ms (0%) | – | 247 MB | 20 | certified | 339.361549 | +5.47e-03 |
| dense-synth-2828 | desktop | 2829 | – | 2.86 s | 0 µs (0%) | 0 µs (0%) | 570 ms (20%) | 23 ms (1%) | 120 ms (4%) | 20 ms (1%) | 80.50 (residual) | 300 MB | 22 | certified | 472.6167033 | +7.53e-03 |
| dense-synth-4000 | desktop | 4001 | – | 7.74 s | 0 µs (0%) | 0 µs (0%) | 1.33 s (17%) | 30 ms (0%) | 550 ms (7%) | 60 ms (1%) | 84.55 (residual) | 570 MB | 22 | certified | 661.6535306 | +2.10e-02 |
| dense-synth-500 | c8a.4xlarge | 501 | – | 124 ms | 40 ms (32%) | 30 ms (24%) | 40 ms (32%) | 4.16 ms (3%) | 0 µs (0%) | 10 ms (8%) | – | 101 MB | 1 | certified | 85.16841985 | +3.55e-04 |
| dense-synth-707 | c8a.4xlarge | 708 | – | 263 ms | 90 ms (34%) | 80 ms (30%) | 80 ms (30%) | 3.07 ms (1%) | 10 ms (4%) | 0 µs (0%) | – | 101 MB | 1 | certified | 120.6991651 | +4.96e-04 |
| dense-synth-1000 | c8a.4xlarge | 1001 | – | 594 ms | 190 ms (32%) | 200 ms (34%) | 180 ms (30%) | 3.7 ms (1%) | 20 ms (3%) | 0 µs (0%) | – | 101 MB | 1 | certified | 170.8823588 | +1.39e-03 |
| dense-synth-1414 | c8a.4xlarge | 1415 | – | 1.38 s | 440 ms (32%) | 460 ms (33%) | 440 ms (32%) | 1.31 ms (0%) | 30 ms (2%) | 10 ms (1%) | – | 142 MB | 1 | certified | 241.0418713 | +1.95e-03 |
| dense-synth-2000 | c8a.4xlarge | 2001 | – | 3.87 s | 1.26 s (33%) | 1.25 s (32%) | 1.29 s (33%) | 3.24 ms (0%) | 60 ms (2%) | 10 ms (0%) | – | 251 MB | 1 | certified | 339.361549 | +5.47e-03 |
| dense-synth-2828 | c8a.4xlarge | 2829 | – | 1.83 s | 0 µs (0%) | 0 µs (0%) | 240 ms (13%) | 6.97 ms (0%) | 110 ms (6%) | 20 ms (1%) | 294.52 (factor) | 307 MB | 1 | certified | 472.6167033 | +7.53e-03 |
| dense-synth-4000 | c8a.4xlarge | 4001 | – | 3.81 s | 0 µs (0%) | 0 µs (0%) | 570 ms (15%) | 12.9 ms (0%) | 210 ms (6%) | 40 ms (1%) | 216.20 (residual) | 578 MB | 2 | certified | 661.6535306 | +2.10e-02 |
| dense-synth-5657 | c8a.4xlarge | 5658 | – | 7.56 s | 0 µs (0%) | 0 µs (0%) | 1.39 s (18%) | 28.8 ms (0%) | 410 ms (5%) | 80 ms (1%) | 224.66 (residual) | 1.11 GB | 4 | certified | 933.9708444 | +2.96e-02 |
| dense-synth-8000 | c8a.4xlarge | 8001 | – | 17 s | 0 µs (0%) | 0 µs (0%) | 3.66 s (22%) | 43.2 ms (0%) | 820 ms (5%) | 150 ms (1%) | 229.94 (residual) | 2.17 GB | 6 | certified | 1321.803227 | +8.38e-02 |
| dense-synth-11314 | c8a.4xlarge | 11315 | – | 50 s | 8.42 s (17%) | 0 µs (0%) | 10.1 s (20%) | 94.8 ms (0%) | 1.58 s (3%) | 300 ms (1%) | 1096.08 (factor) | 4.27 GB | 8 | certified | 1879.806469 | +1.19e-01 |

**Fit: dense-ldos dense-synth on desktop 8 thr src 08ffcef3 path=dense-ldos-eigh** (5 rungs, n 501–2001)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 5 | 3.03 [2.22, 3.84] | 4.63 d [3.17 h, 23.1 wk] | 5.73 wk [15.5 h, 356 wk] |
| proof_F(y) | 5 | 3.21 [2.43, 3.99] | 2.97 d [2.32 h, 13 wk] | 4.18 wk [13.2 h, 223 wk] |
| proof_F(y') | 5 | 3.03 [2.30, 3.76] | 1.33 d [1.31 h, 4.65 wk] | 1.66 wk [6.81 h, 67.9 wk] |
| proof_F_nu | 5 | 2.95 [1.96, 3.93] | 1.24 d [23.8 min, 13.3 wk] | 1.45 wk [1.62 h, 220 wk] |
| read | 4 | 2.15 [-1.80, 6.10] | 5.5 min [20.2 µs, 8.92e+03 wk] | 25.6 min [5.66 µs, 6.87e+05 wk] |
| peak_rss_bytes | 5 | 0.61 [-0.10, 1.31] | 1.78 GB [82.2 MB, 38.7 GB] | 2.75 GB [77 MB, 98.1 GB] |

![certifier-dense-synth dense-ldos dense-synth on desktop 8 thr src 08ffcef3 path=dense-ldos-eigh](certifier-dense-synth--dense-ldos_dense-synth_on_desktop_8_thr_src_08ffcef3_path-dense-ldos-eigh.svg)

**Fit: dense-ldos dense-synth on c8a.4xlarge 16 thr src 08ffcef3 path=dense-ldos-eigh** (5 rungs, n 501–2001)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 5 | 2.47 [2.19, 2.74] | 8.28 h [2.48 h, 1.15 d] | 2 d [11.9 h, 1.16 wk] |
| proof_F(y) | 5 | 2.66 [2.52, 2.80] | 5.88 h [3.24 h, 10.7 h] | 1.63 d [19.6 h, 3.26 d] |
| proof_F(y') | 5 | 2.50 [2.12, 2.88] | 3.02 h [33.9 min, 16.1 h] | 17.9 h [2.57 h, 5.22 d] |
| proof_F_nu | 5 | 2.45 [2.16, 2.75] | 2.52 h [41.4 min, 9.24 h] | 14.5 h [3.22 h, 2.73 d] |
| read | 3 | 1.59 [-1.45, 4.63] | 19.2 s [93.4 µs, 6.56 wk] | 59.7 s [33.2 µs, 177 wk] |
| peak_rss_bytes | 5 | 0.63 [-0.06, 1.31] | 1.98 GB [99.8 MB, 39.4 GB] | 3.1 GB [96.2 MB, 99.9 GB] |

![certifier-dense-synth dense-ldos dense-synth on c8a.4xlarge 16 thr src 08ffcef3 path=dense-ldos-eigh](certifier-dense-synth--dense-ldos_dense-synth_on_c8a.4xlarge_16_thr_src_08ffcef3_path-dense-ldos-eigh.svg)

**Fit: dense-ldos dense-synth on c8a.4xlarge 16 thr src 08ffcef3 path=dense-ldos-iterative** (5 rungs, n 2829–11315)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 5 | 2.34 [1.94, 2.74] | 1.12 h [22.9 min, 3.27 h] | 5.94 h [1.53 h, 23 h] |
| proof_F(y') | 5 | 2.70 [2.52, 2.87] | 29.5 min [18.6 min, 46.7 min] | 3.36 h [1.88 h, 6.01 h] |
| residual | 5 | 2.54 [1.82, 3.26] | 24.9 min [3.59 min, 2.87 h] | 2.54 h [13.2 min, 1.22 d] |
| factor | 5 | 2.54 [1.41, 3.66] | 23.7 min [1.17 min, 7.99 h] | 2.42 h [3.25 min, 4.49 d] |
| estimate | 5 | 1.36 [1.09, 1.63] | 1.26 min [37.2 s, 2.58 min] | 3.34 min [1.36 min, 8.21 min] |
| read | 5 | 1.93 [1.89, 1.97] | 1.11 min [59.8 s, 1.23 min] | 4.39 min [3.84 min, 5.01 min] |
| alloc | 5 | 1.94 [1.89, 2.00] | 12.9 s [11 s, 15.1 s] | 51.8 s [42.4 s, 1.05 min] |
| exit | 3 | 1.72 [-2.31, 5.75] | 2.48 s [236 µs, 7.27 h] | 8.48 s [46.2 µs, 2.57 wk] |
| peak_rss_bytes | 5 | 1.90 [1.85, 1.95] | 167 GB [147 GB, 190 GB] | 648 GB [549 GB, 765 GB] |

![certifier-dense-synth dense-ldos dense-synth on c8a.4xlarge 16 thr src 08ffcef3 path=dense-ldos-iterative](certifier-dense-synth--dense-ldos_dense-synth_on_c8a.4xlarge_16_thr_src_08ffcef3_path-dense-ldos-iterative.svg)

## certifier-fixtures

component certifier (sdpa); unit: certificate; tiers fast

sources: b3e7c22c033f (HEAD, tree 08ffcef3)

hosts: desktop: AMD Ryzen 9 9950X 16-Core Processor, 1 thread(s)

| instance | host | n | n_real | total | process | residual | parse | estimate | hash | assemble | GFLOP/s (top phase) | peak RSS | load1 | status | certified | gap to ref |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| g0-maxeig-real | desktop | 8 | 8 | 72.6 ms | 72.6 ms (100%) | – | – | – | – | – | – | 99.2 MB | 26 | certified | 3.206806139 | +0.00e+00 |
| g0-qcqp-shor | desktop | 9 | 9 | 42.9 ms | 42.9 ms (100%) | – | – | – | – | – | – | 99.4 MB | 26 | certified | 29.8360532 | +0.00e+00 |
| g0-maxeig-herm | desktop | 12 | 12 | 33.5 ms | 33.5 ms (100%) | – | – | – | – | – | – | 99.2 MB | 26 | certified | 4.311033084 | +0.00e+00 |
| g0-lp-minimax | desktop | 14 | 14 | 44.1 ms | 44.1 ms (100%) | – | – | – | – | – | – | 99.4 MB | 26 | certified | 2.375000004 | +0.00e+00 |
| g1-modeconv-60x96 | desktop | 401 | 801 | 798 ms | – | 445 ms (56%) | 210 ms (26%) | 86.2 ms (11%) | 20 ms (3%) | 18 ms (2%) | 0.77 (residual) | 146 MB | 26 | certified | 0.9786449699 | +0.00e+00 |
| g4-ldos-L0p5-imchi4 | desktop | 401 | 801 | 868 ms | – | 435 ms (50%) | 261 ms (30%) | 96.2 ms (11%) | 20 ms (2%) | 26.1 ms (3%) | 0.79 (residual) | 171 MB | 26 | certified | 1.653806021 | +0.00e+00 |

## certifier-synth-herm

component certifier (sdpa); unit: certificate; tiers fast, pod

sources: 3549954ab600 (HEAD, tree 08ffcef3); d8122ab3951a (HEAD, tree 276e268b)

hosts: c8a.4xlarge: AMD EPYC 9R45, 1 thread(s); desktop: AMD Ryzen 9 9950X 16-Core Processor, 1 thread(s)

| instance | host | n | n_real | total | residual | estimate | parse | assemble | factor | hash | GFLOP/s (top phase) | peak RSS | load1 | status | certified | gap to ref |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| synth-herm-n250-s20261101-v1 | desktop | 250 | 500 | 140 ms | 96.2 ms (69%) | 22 ms (16%) | 14 ms (10%) | 2 ms (1%) | 2 ms (1%) | 2 ms (1%) | 0.87 (residual) | 99.7 MB | 18 | certified | 1.955165533 | +2.20e-09 |
| synth-herm-n354-s20261101-v1 | desktop | 354 | 708 | 371 ms | 265 ms (71%) | 52.1 ms (14%) | 34.1 ms (9%) | 6.01 ms (2%) | 8.02 ms (2%) | 4.01 ms (1%) | 0.89 (residual) | 99.7 MB | 18 | certified | 1.969022907 | +2.35e-09 |
| synth-herm-n500-s20261101-v1 | desktop | 500 | 1000 | 958 ms | 717 ms (75%) | 124 ms (13%) | 68.1 ms (7%) | 14 ms (1%) | 8.02 ms (1%) | 6.01 ms (1%) | 0.93 (residual) | 113 MB | 18 | certified | 1.962656926 | +2.60e-09 |
| synth-herm-n595-s20261101-v1 | desktop | 595 | 1190 | 2.07 s | 1.23 s (59%) | 4.01 ms (0%) | 106 ms (5%) | 22 ms (1%) | 671 ms (32%) | 8.02 ms (0%) | 0.91 (residual) | 153 MB | 17 | certified | 1.98157342 | +3.24e-09 |
| synth-herm-n707-s20261101-v1 | desktop | 707 | 1414 | 3.34 s | 2.03 s (61%) | 6.01 ms (0%) | 142 ms (4%) | 30.1 ms (1%) | 1.07 s (32%) | 12 ms (0%) | 0.93 (residual) | 212 MB | 16 | certified | 1.968393731 | +3.65e-09 |
| synth-herm-n841-s20261101-v1 | desktop | 841 | 1682 | 5.5 s | 3.42 s (62%) | 8.02 ms (0%) | 200 ms (4%) | 46.1 ms (1%) | 1.75 s (32%) | 16 ms (0%) | 0.93 (residual) | 296 MB | 15 | certified | 1.974655335 | +3.84e-09 |
| synth-herm-n1000-s20261101-v1 | desktop | 1000 | 2000 | 9.23 s | 5.9 s (64%) | 12 ms (0%) | 295 ms (3%) | 62.1 ms (1%) | 2.83 s (31%) | 26.1 ms (0%) | 0.90 (residual) | 405 MB | 13 | certified | 1.981181939 | +4.43e-09 |
| synth-herm-n1189-s20261101-v1 | desktop | 1189 | 2378 | 18.8 s | 13.3 s (71%) | 20 ms (0%) | 439 ms (2%) | 72.1 ms (0%) | 4.78 s (25%) | 34.1 ms (0%) | 0.67 (residual) | 572 MB | 10 | certified | 1.984441106 | +5.34e-09 |
| synth-herm-n250-s20261101-v1 | c8a.4xlarge | 250 | 500 | 176 ms | 114 ms (65%) | 26.1 ms (15%) | 24 ms (14%) | 6.01 ms (3%) | 2 ms (1%) | 2 ms (1%) | 0.73 (residual) | 129 MB | 2 | certified | 1.955165533 | +2.20e-09 |
| synth-herm-n354-s20261101-v1 | c8a.4xlarge | 354 | 708 | 467 ms | 343 ms (73%) | 60.1 ms (13%) | 42.1 ms (9%) | 6.01 ms (1%) | 2 ms (0%) | 4.01 ms (1%) | 0.69 (residual) | 159 MB | 2 | certified | 1.969022907 | +2.35e-09 |
| synth-herm-n500-s20261101-v1 | c8a.4xlarge | 500 | 1000 | 1.17 s | 870 ms (75%) | 150 ms (13%) | 88.2 ms (8%) | 18 ms (2%) | 12 ms (1%) | 6.01 ms (1%) | 0.77 (residual) | 219 MB | 2 | certified | 1.962656926 | +2.60e-09 |
| synth-herm-n595-s20261101-v1 | c8a.4xlarge | 595 | 1190 | 2.35 s | 1.45 s (62%) | 6.01 ms (0%) | 126 ms (5%) | 28.1 ms (1%) | 673 ms (29%) | 12 ms (1%) | 0.77 (residual) | 270 MB | 2 | certified | 1.98157342 | +3.24e-09 |
| synth-herm-n707-s20261101-v1 | c8a.4xlarge | 707 | 1414 | 3.75 s | 2.38 s (64%) | 6.01 ms (0%) | 178 ms (5%) | 22 ms (1%) | 1.06 s (28%) | 16 ms (0%) | 0.79 (residual) | 341 MB | 2 | certified | 1.968393731 | +3.65e-09 |
| synth-herm-n841-s20261101-v1 | c8a.4xlarge | 841 | 1682 | 6.29 s | 4.04 s (64%) | 12 ms (0%) | 259 ms (4%) | 44.1 ms (1%) | 1.8 s (29%) | 22 ms (0%) | 0.79 (residual) | 381 MB | 2 | certified | 1.974655335 | +3.84e-09 |
| synth-herm-n1000-s20261101-v1 | c8a.4xlarge | 1000 | 2000 | 10.8 s | 6.71 s (62%) | 12 ms (0%) | 373 ms (3%) | 42.1 ms (0%) | 3.37 s (31%) | 32.1 ms (0%) | 0.79 (residual) | 499 MB | 2 | certified | 1.981181939 | +4.43e-09 |
| synth-herm-n1189-s20261101-v1 | c8a.4xlarge | 1189 | 2378 | 19.1 s | 11.5 s (60%) | 24 ms (0%) | 517 ms (3%) | 114 ms (1%) | 6.47 s (34%) | 44.1 ms (0%) | 0.78 (residual) | 579 MB | 2 | certified | 1.984441106 | +5.34e-09 |
| synth-herm-n1414-s20261101-v1 | c8a.4xlarge | 1414 | 2828 | 32.4 s | 20.3 s (63%) | 32.1 ms (0%) | 745 ms (2%) | 154 ms (0%) | 10.5 s (32%) | 64.1 ms (0%) | 0.74 (residual) | 760 MB | 2 | certified | 1.989385292 | +6.49e-09 |
| synth-herm-n2000-s20261101-v1 | c8a.4xlarge | 2000 | 4000 | 1.61 min | 1.1 min (68%) | 66.1 ms (0%) | 1.52 s (2%) | 353 ms (0%) | 27.2 s (28%) | 126 ms (0%) | 0.65 (residual) | 1.49 GB | 1 | certified | 1.988267355 | +1.05e-08 |
| synth-herm-n2828-s20261101-v1 | c8a.4xlarge | 2828 | 5656 | 4.53 min | 3.3 min (73%) | 130 ms (0%) | 3.05 s (1%) | 699 ms (0%) | 1.12 min (25%) | 257 ms (0%) | 0.61 (residual) | 2.95 GB | 1 | certified | 1.994996338 | +1.83e-08 |
| synth-herm-n4000-s20261101-v1 | c8a.4xlarge | 4000 | 8000 | 12.3 min | 9.11 min (74%) | 257 ms (0%) | 6.16 s (1%) | 1.21 s (0%) | 3.03 min (25%) | 513 ms (0%) | 0.62 (residual) | 6.16 GB | 0 | certified | 1.99517814 | +3.34e-08 |

**Fit: sdpa herm on desktop 1 thr src 276e268b path=dense** (3 rungs, n 250–500)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 3 | 2.77 [2.61, 2.94] | 1.93 wk [5.53 d, 4.72 wk] | 13.9 wk [5.07 wk, 38.3 wk] |
| residual | 3 | 2.90 [2.83, 2.97] | 2.75 wk [1.89 wk, 4 wk] | 21.7 wk [14.2 wk, 33.2 wk] |
| estimate | 2 | 2.52 (2 points, no CI) | 11.6 h | 2.9 d |
| peak_rss_bytes | 3 | 0.18 [-1.16, 1.52] | 278 MB [196 kB, 394 GB] | 316 MB [85.8 kB, 1.17 TB] |

![certifier-synth-herm sdpa herm on desktop 1 thr src 276e268b path=dense](certifier-synth-herm--sdpa_herm_on_desktop_1_thr_src_276e268b_path-dense.svg)

**Fit: sdpa herm on desktop 1 thr src 276e268b path=sparse** (5 rungs, n 595–1189)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 5 | 3.14 [2.65, 3.62] | 14.5 wk [1.62 wk, 129 wk] | 136 wk [10.8 wk, 1.71e+03 wk] |
| residual | 5 | 3.37 [2.72, 4.02] | 26.7 wk [1.39 wk, 513 wk] | 296 wk [9.72 wk, 9.04e+03 wk] |
| factor | 5 | 2.83 [2.73, 2.93] | 1.09 wk [4.81 d, 1.73 wk] | 8.2 wk [4.81 wk, 14 wk] |
| parse | 5 | 2.06 [1.83, 2.29] | 39.5 min [13.9 min, 1.87 h] | 2.86 h [51.1 min, 9.6 h] |
| symbolic | 2 | 2.21 (2 points, no CI) | 15.6 min | 1.26 h |
| assemble | 3 | 1.29 [-1.86, 4.45] | 16.7 s [17.5 µs, 26.3 wk] | 42 s [4.66 µs, 627 wk] |
| other | 2 | 1.09 (2 points, no CI) | 5.66 s | 12.3 s |
| peak_rss_bytes | 5 | 1.90 [1.86, 1.94] | 1.62 TB [1.34 TB, 1.96 TB] | 6.3 TB [5.06 TB, 7.84 TB] |

![certifier-synth-herm sdpa herm on desktop 1 thr src 276e268b path=sparse](certifier-synth-herm--sdpa_herm_on_desktop_1_thr_src_276e268b_path-sparse.svg)

**Fit: sdpa herm on c8a.4xlarge 1 thr src 08ffcef3 path=dense** (3 rungs, n 250–500)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 3 | 2.73 [2.18, 3.27] | 1.87 wk [16.6 h, 35.5 wk] | 13.1 wk [3.28 d, 365 wk] |
| residual | 3 | 2.93 [1.24, 4.62] | 3.98 wk [4.26 min, 3.74e+04 wk] | 32.1 wk [10.3 min, 1.01e+06 wk] |
| estimate | 2 | 2.65 (2 points, no CI) | 1.16 d | 1.1 wk |
| parse | 2 | 2.14 (2 points, no CI) | 1.23 h | 5.69 h |
| peak_rss_bytes | 3 | 0.76 [-0.41, 1.93] | 9.9 GB [17.8 MB, 5.5 TB] | 17 GB [13.3 MB, 21.7 TB] |

![certifier-synth-herm sdpa herm on c8a.4xlarge 1 thr src 08ffcef3 path=dense](certifier-synth-herm--sdpa_herm_on_c8a.4xlarge_1_thr_src_08ffcef3_path-dense.svg)

**Fit: sdpa herm on c8a.4xlarge 1 thr src 08ffcef3 path=sparse** (9 rungs, n 595–4000)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 9 | 3.06 [3.01, 3.10] | 11.4 wk [9.46 wk, 13.7 wk] | 101 wk [81.2 wk, 125 wk] |
| residual | 9 | 3.16 [3.09, 3.22] | 11.1 wk [8.6 wk, 14.4 wk] | 106 wk [78.2 wk, 143 wk] |
| factor | 9 | 2.96 [2.82, 3.11] | 2.24 wk [1.25 wk, 4.01 wk] | 18.5 wk [9.36 wk, 36.7 wk] |
| parse | 9 | 2.04 [2.03, 2.05] | 44.8 min [42.5 min, 47.3 min] | 3.2 h [3.01 h, 3.41 h] |
| symbolic | 7 | 2.29 [2.10, 2.48] | 30.1 min [14.2 min, 1.07 h] | 2.57 h [1.06 h, 6.26 h] |
| other | 8 | 2.15 [1.66, 2.64] | 27.2 min [3.8 min, 3.25 h] | 2.11 h [12.5 min, 21.3 h] |
| assemble | 7 | 2.26 [1.83, 2.69] | 20 min [3.67 min, 1.81 h] | 1.67 h [13.5 min, 12.3 h] |
| hash | 5 | 2.02 [1.98, 2.05] | 3.45 min [3.02 min, 3.95 min] | 14.6 min [12.4 min, 17.1 min] |
| estimate | 3 | 1.96 [1.95, 1.96] | 1.44 min [1.4 min, 1.48 min] | 5.81 min [5.61 min, 6.02 min] |
| peak_rss_bytes | 9 | 1.64 [1.43, 1.84] | 661 GB [282 GB, 1.55 TB] | 2.12 TB [785 GB, 5.76 TB] |

![certifier-synth-herm sdpa herm on c8a.4xlarge 1 thr src 08ffcef3 path=sparse](certifier-synth-herm--sdpa_herm_on_c8a.4xlarge_1_thr_src_08ffcef3_path-sparse.svg)

## certifier-synth-ldos

component certifier (sdpa); unit: certificate; tiers fast

sources: a95a39467021 (HEAD, tree 276e268b)

hosts: desktop: AMD Ryzen 9 9950X 16-Core Processor, 1 thread(s)

| instance | host | n | n_real | total | residual | parse | estimate | other | assemble | factor | GFLOP/s (top phase) | peak RSS | load1 | status | certified | gap to ref |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| synth-ldos-n256-s20261101-v1 | desktop | 256 | 512 | 164 ms | 110 ms (67%) | 20 ms (12%) | 18 ms (11%) | 6.01 ms (4%) | 4.01 ms (2%) | 4.01 ms (2%) | 0.81 (residual) | 130 MB | 14 | certified | 9.07551029 | +9.40e-09 |
| synth-ldos-n361-s20261101-v1 | desktop | 361 | 722 | 413 ms | 295 ms (71%) | 42.1 ms (10%) | 54.1 ms (13%) | 4.01 ms (1%) | 6.01 ms (1%) | 10 ms (2%) | 0.85 (residual) | 164 MB | 13 | certified | 11.24826514 | +1.18e-08 |
| synth-ldos-n500-s20261101-v1 | desktop | 500 | 1000 | 1.04 s | 782 ms (75%) | 78.2 ms (8%) | 126 ms (12%) | 16 ms (2%) | 14 ms (1%) | 16 ms (2%) | 0.85 (residual) | 219 MB | 13 | certified | 13.36272897 | +1.43e-08 |
| synth-ldos-n576-s20261101-v1 | desktop | 576 | 1152 | 2.02 s | 1.19 s (59%) | 102 ms (5%) | 4.01 ms (0%) | 18 ms (1%) | 20 ms (1%) | 649 ms (32%) | 0.85 (residual) | 258 MB | 13 | certified | 14.23017693 | +1.75e-08 |
| synth-ldos-n729-s20261101-v1 | desktop | 729 | 1458 | 4.06 s | 2.47 s (61%) | 164 ms (4%) | 6.01 ms (0%) | 38.1 ms (1%) | 36.1 ms (1%) | 1.3 s (32%) | 0.84 (residual) | 352 MB | 13 | certified | 16.59535931 | +2.09e-08 |
| synth-ldos-n841-s20261101-v1 | desktop | 841 | 1682 | 6.29 s | 4.04 s (64%) | 202 ms (3%) | 8.02 ms (0%) | 36.1 ms (1%) | 42.1 ms (1%) | 1.89 s (30%) | 0.78 (residual) | 381 MB | 13 | certified | 18.2741416 | +2.35e-08 |
| synth-ldos-n1024-s20261101-v1 | desktop | 1024 | 2048 | 15.4 s | 11.3 s (73%) | 349 ms (2%) | 18 ms (0%) | 50.1 ms (0%) | 62.1 ms (0%) | 3.55 s (23%) | 0.51 (residual) | 524 MB | 13 | certified | 19.76072316 | +2.70e-08 |

**Fit: sdpa ldos on desktop 1 thr src 276e268b path=dense** (3 rungs, n 256–500)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 3 | 2.75 [2.20, 3.31] | 1.88 wk [16.1 h, 37 wk] | 13.4 wk [3.21 d, 391 wk] |
| residual | 3 | 2.93 [2.43, 3.42] | 3.39 wk [1.64 d, 49 wk] | 27.3 wk [1.33 wk, 562 wk] |
| estimate | 2 | 2.60 (2 points, no CI) | 18 h | 4.8 d |
| parse | 2 | 1.90 (2 points, no CI) | 19.4 min | 1.25 h |
| peak_rss_bytes | 3 | 0.78 [-0.01, 1.57] | 11.2 GB [156 MB, 807 GB] | 19.6 GB [155 MB, 2.48 TB] |

![certifier-synth-ldos sdpa ldos on desktop 1 thr src 276e268b path=dense](certifier-synth-ldos--sdpa_ldos_on_desktop_1_thr_src_276e268b_path-dense.svg)

**Fit: sdpa ldos on desktop 1 thr src 276e268b path=sparse** (4 rungs, n 576–1024)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 4 | 3.49 [2.24, 4.74] | 87.7 wk [1.89 d, 2.86e+04 wk] | 1.06e+03 wk [1.33 wk, 8.41e+05 wk] |
| residual | 4 | 3.85 [2.19, 5.51] | 299 wk [23.3 h, 6.42e+05 wk] | 4.66e+03 wk [4.64 d, 3.28e+07 wk] |
| factor | 4 | 2.93 [2.63, 3.22] | 1.9 wk [3.37 d, 7.46 wk] | 15.3 wk [3.15 wk, 74.4 wk] |
| symbolic | 2 | 2.91 (2 points, no CI) | 6.54 h | 2.17 d |
| parse | 4 | 2.09 [1.36, 2.81] | 46.9 min [1.65 min, 22.3 h] | 3.46 h [4.35 min, 6.89 d] |
| assemble | 2 | 1.98 (2 points, no CI) | 5.52 min | 22.6 min |
| peak_rss_bytes | 4 | 1.19 [0.67, 1.71] | 89.1 GB [7.91 GB, 1 TB] | 208 GB [12.7 GB, 3.4 TB] |

![certifier-synth-ldos sdpa ldos on desktop 1 thr src 276e268b path=sparse](certifier-synth-ldos--sdpa_ldos_on_desktop_1_thr_src_276e268b_path-sparse.svg)

## solver-g1

component solver-rs (solve); unit: solve; tiers fast

sources: b3e7c22c033f (HEAD, tree 5f281df2)

hosts: desktop: AMD Ryzen 9 9950X 16-Core Processor, 1 thread(s)

| instance | host | n | n_real | total | spmv_a | outer_product | eig | spmv_at | spmm_s | setup_and_certify | GFLOP/s (top phase) | peak RSS | load1 | status | certified | gap to ref |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| g1-modeconv-60x96 | desktop | 401 | – | 15.5 s | 4.19 s (27%) | 2.65 s (17%) | 2.28 s (15%) | 1.88 s (12%) | 1.6 s (10%) | 1.33 s (9%) | 1.75 (spmv_a) | 252 MB | 20 | max_outer | 1.008645849 | +3.00e-02 |

## solver-operator

component solver-rs (operator-bench); unit: inner_iteration; tiers fast

sources: a95a39467021 (HEAD, tree 5f281df2)

hosts: desktop: AMD Ryzen 9 9950X 16-Core Processor, 1 thread(s)

| instance | host | n | n_real | total | outer_product | spmm_s | spmv_a | spmv_at | GFLOP/s (top phase) | peak RSS | load1 | status | certified | gap to ref |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| maxcut-50 | desktop | 50 | – | 6.08 µs | 3.65 µs (60%) | 1.7 µs (28%) | 0.446 µs (7%) | 0.287 µs (5%) | 7.08 (outer_product) | 119 MB | 18 | ok | – | – |
| phase-50 | desktop | 50 | – | 13.3 µs | 8.01 µs (60%) | 4.28 µs (32%) | 0.524 µs (4%) | 0.439 µs (3%) | 12.71 (outer_product) | 119 MB | 18 | ok | – | – |
| maxcut-100 | desktop | 100 | – | 11.5 µs | 6.89 µs (60%) | 3.24 µs (28%) | 0.846 µs (7%) | 0.523 µs (5%) | 7.09 (outer_product) | 119 MB | 18 | ok | – | – |
| phase-100 | desktop | 100 | – | 24 µs | 14.5 µs (60%) | 7.74 µs (32%) | 0.969 µs (4%) | 0.788 µs (3%) | 12.71 (outer_product) | 119 MB | 18 | ok | – | – |
| maxcut-200 | desktop | 200 | – | 21.9 µs | 13.2 µs (60%) | 6.19 µs (28%) | 1.61 µs (7%) | 0.978 µs (4%) | 7.20 (outer_product) | 119 MB | 18 | ok | – | – |
| phase-200 | desktop | 200 | – | 48.9 µs | 29.2 µs (60%) | 16.2 µs (33%) | 1.91 µs (4%) | 1.58 µs (3%) | 12.64 (outer_product) | 119 MB | 18 | ok | – | – |
| maxcut-400 | desktop | 400 | – | 45.3 µs | 27.2 µs (60%) | 12.8 µs (28%) | 3.26 µs (7%) | 2.08 µs (5%) | 6.89 (outer_product) | 119 MB | 18 | ok | – | – |
| phase-400 | desktop | 400 | – | 101 µs | 60.2 µs (59%) | 33.8 µs (33%) | 4.18 µs (4%) | 3.23 µs (3%) | 12.84 (outer_product) | 119 MB | 18 | ok | – | – |
| g1-modeconv-60x96 | desktop | 401 | – | 7.14 ms | 1.96 ms (27%) | 1.2 ms (17%) | 2.7 ms (38%) | 1.29 ms (18%) | 1.90 (spmv_a) | 252 MB | 18 | ok | – | – |
| g1-modeconv-120x192 | desktop | 1601 | – | 161 ms | 50.6 ms (31%) | 25.3 ms (16%) | 64.9 ms (40%) | 20 ms (12%) | 1.26 (spmv_a) | 3.68 GB | 18 | ok | – | – |

**Fit: operator-bench maxcut on desktop 1 thr src 5f281df2 block=sym** (4 rungs, n 50–400)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 4 | 0.96 [0.87, 1.06] | 7.11 ms [3.92 ms, 12.9 ms] | 14.1 ms [7.29 ms, 27.4 ms] |
| outer_product | 4 | 0.96 [0.87, 1.06] | 4.26 ms [2.36 ms, 7.67 ms] | 8.45 ms [4.39 ms, 16.3 ms] |
| spmm_s | 4 | 0.97 [0.88, 1.06] | 2.07 ms [1.16 ms, 3.71 ms] | 4.14 ms [2.17 ms, 7.9 ms] |
| peak_rss_bytes | 4 | 0.00 [0.00, 0.00] | 119 MB [119 MB, 119 MB] | 119 MB [119 MB, 119 MB] |

![solver-operator operator-bench maxcut on desktop 1 thr src 5f281df2 block=sym](solver-operator--operator-bench_maxcut_on_desktop_1_thr_src_5f281df2_block-sym.svg)

**Fit: operator-bench phase on desktop 1 thr src 5f281df2 block=herm** (4 rungs, n 50–400)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 4 | 0.98 [0.84, 1.12] | 17.7 ms [7.33 ms, 42.5 ms] | 35.6 ms [13.4 ms, 94.6 ms] |
| outer_product | 4 | 0.97 [0.85, 1.10] | 9.97 ms [4.41 ms, 22.5 ms] | 20 ms [8.07 ms, 49.4 ms] |
| spmm_s | 4 | 1.00 [0.84, 1.16] | 6.47 ms [2.39 ms, 17.5 ms] | 13.2 ms [4.37 ms, 39.9 ms] |
| peak_rss_bytes | 4 | 0.00 [0.00, 0.00] | 119 MB [119 MB, 119 MB] | 119 MB [119 MB, 119 MB] |

![solver-operator operator-bench phase on desktop 1 thr src 5f281df2 block=herm](solver-operator--operator-bench_phase_on_desktop_1_thr_src_5f281df2_block-herm.svg)

**Fit: operator-bench g1 on desktop 1 thr src 5f281df2 block=sym** (2 rungs, n 401–1601)

| phase | points | k [95% CI] | at 7λ (n=78,401) [95% CI] | at 100λ² (n=160,000) [95% CI] |
|---|---:|---|---|---|
| total | 2 | 2.25 (2 points, no CI) | 17 min | 1.41 h |
| spmv_a | 2 | 2.30 (2 points, no CI) | 8.22 min | 42.3 min |
| outer_product | 2 | 2.35 (2 points, no CI) | 7.88 min | 42.1 min |
| spmm_s | 2 | 2.21 (2 points, no CI) | 2.25 min | 10.8 min |
| spmv_at | 2 | 1.98 (2 points, no CI) | 45.2 s | 3.1 min |
| peak_rss_bytes | 2 | 1.94 (2 points, no CI) | 6.87 TB | 27.3 TB |

![solver-operator operator-bench g1 on desktop 1 thr src 5f281df2 block=sym](solver-operator--operator-bench_g1_on_desktop_1_thr_src_5f281df2_block-sym.svg)

