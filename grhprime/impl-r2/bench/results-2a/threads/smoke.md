# Threaded smoke measurements

Each cell gives median wall time / median total CPU time in milliseconds. Each prime is 1 modulo 8. The load column spans the readings immediately before and after every decision in the row. Raw CSV files include the input path, shuffle seed, method order, number of rounds and both load readings.

| Bits | Input | k | Decisions per method | Gated | Eager | mr7 | 1-min load |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1024 | prime | 1 | 3 | 0.708 / 0.707 | 0.979 / 0.979 | 1.749 / 1.748 | 152.84–152.84 |
| 1024 | prime | 2 | 3 | 1.207 / 1.075 | 0.769 / 0.761 | 1.956 / 2.836 | 152.84–152.84 |
| 1024 | prime | 3 | 3 | 1.972 / 1.377 | 0.930 / 0.882 | 1.915 / 2.862 | 198.72–198.72 |
| 1024 | prime | 4 | 3 | 0.885 / 0.780 | 1.449 / 1.291 | 14.641 / 2.713 | 198.72–198.72 |
| 1024 | composite | 1 | 1 | 0.239 / 0.239 | 0.720 / 0.656 | 0.256 / 0.256 | 152.84–152.84 |
| 1024 | composite | 2 | 1 | 0.262 / 0.263 | 1.498 / 1.854 | 1.296 / 1.040 | 152.84–152.84 |
| 1024 | composite | 3 | 1 | 0.230 / 0.230 | 1.829 / 4.052 | 2.159 / 0.753 | 198.72–198.72 |
| 1024 | composite | 4 | 1 | 0.553 / 0.552 | 1.658 / 3.552 | 0.410 / 0.419 | 198.72–198.72 |
| 2048 | prime | 1 | 3 | 9.483 / 5.019 | 60.495 / 5.423 | 52.383 / 17.382 | 152.84–152.84 |
| 2048 | prime | 2 | 3 | 4.794 / 5.516 | 17.950 / 6.535 | 36.960 / 14.562 | 152.84–152.84 |
| 2048 | prime | 3 | 3 | 11.759 / 8.657 | 5.674 / 9.744 | 13.000 / 14.197 | 198.72–198.72 |
| 2048 | prime | 4 | 3 | 10.335 / 6.201 | 4.445 / 7.954 | 13.288 / 17.371 | 198.72–198.72 |
| 2048 | composite | 1 | 1 | 7.840 / 1.391 | 3.887 / 3.559 | 1.556 / 1.554 | 152.84–152.84 |
| 2048 | composite | 2 | 1 | 1.381 / 1.380 | 9.351 / 14.025 | 1.637 / 3.211 | 152.84–152.84 |
| 2048 | composite | 3 | 1 | 1.368 / 1.368 | 13.042 / 16.817 | 6.557 / 7.769 | 198.72–198.72 |
| 2048 | composite | 4 | 1 | 1.464 / 1.463 | 10.186 / 13.262 | 3.638 / 7.824 | 198.72–198.72 |

Three shuffled blocks were run per prime and one per composite. Worker counts 1 and 2 shared one run per input, and counts 3 and 4 shared another. Scheduling and joining are inside both timers. Pending mr7 rounds stop when the first worker reports failure. Exponentiations already in progress finish before the decision returns. The four-worker session limit kept the seven-worker configuration out of these measurements.
