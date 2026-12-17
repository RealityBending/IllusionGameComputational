# Node history: which Artemis nodes were fast and which were slow

A running log of every full-data fit shard, the node it landed on, and how long
it took, to find out whether node placement predicts wall time. AGENT.md 4.4
measured a 2-3x per-gradient difference between an idle zen5 node and a loaded
zen3 one on a 120-participant fit. This file tracks the same question at
production scale. **Add a row whenever a shard finishes or is cancelled.**

All rows up to 2026-10-13: full data, warmup 1000 + 500 samples, 2 chains x 8
threads per shard, cold start; rows from the 2026-10-13 refit onwards are
1500 + 1000 (AGENT.md 4.11) and say so. Each `.out` also records every chain's
warmup and sampling seconds (`REPORT time per chain`), which is where the
per-model costs in AGENT.md 4.11 come from. "Wall" is the
`REPORT` line's wall time for the shard (both chains run in parallel). For a
shard that did not finish, it is how far it got and after how long.

Node CPUs (from `scontrol show node`):
- `artemis-rtx-00/01/02`: **amd_zen5**, 128 CPUs
- `artemis-a40-02/11`: **amd_zen3**, 128 CPUs (a40-11 is also highmem)
- `artemis-cpu-01`: **amd_zen4**, CPU-only, highmem
- `artemis-a40-16`: **amd_zen3**, highmem
- `artemis-general-02`: `virtual`, 128 CPUs (CPU type not advertised)

The rtx nodes are the only zen5 nodes in `sussexneuro` (`sinfo -N -p sussexneuro -o "%N %f"`), so `--constraint=amd_zen5` means a pool of three.

## Log

| model | job | shard | node | CPU | outcome | wall |
|---|---|---|---|---|---|---|
| gam_lnr | 11385713 | 1 | a40-16 | zen3 | cancelled at 600/1500 | 47.0 h |
| gam_lnr | 11385713 | 2 | cpu-01 | zen4 | done | 44.0 h |
| gam_lnr | 11385713 | 3 | cpu-01 | zen4 | done | 42.7 h |
| gam_lnr | 11385713 | 4 | cpu-01 | zen4 | done | 42.8 h |
| gam_lnr6 | 11385717 | 1 | a40-16 | zen3 | cancelled at 300/1500 | 46.9 h |
| gam_lnr6 | 11385717 | 2-4 | cpu-01 | zen4 | cancelled at 600-800/1500 | 46.9 h |
| gam_lnr | 11399599 | 1 | rtx-02 | zen5 | done | 25.5 h |
| gam_lnr | 11399599 | 2 | rtx-02 | zen5 | done | 29.0 h |
| gam_lnr | 11399599 | 3 | rtx-02 | zen5 | done | 16.9 h |
| gam_lnr | 11399599 | 4 | rtx-01 | zen5 | done | 22.5 h |
| gam_lnr6 | 11399603 | 1 | rtx-01 | zen5 | done | 72.8 h |
| gam_lnr6 | 11399603 | 2 | rtx-01 | zen5 | done | 70.9 h |
| gam_lnr6 | 11399603 | 3 | rtx-01 | zen5 | done | 85.9 h |
| gam_lnr6 | 11399603 | 4 | a40-11 | zen3 | **cancelled at 500/1500** | 108 h |
| gam_ddm4 | 11403693 | 2 | rtx-00 | zen5 | done | 25.3 h |
| gam_ddm4 | 11403693 | 3 | rtx-00 | zen5 | done | 38.6 h |
| gam_ddm4 | 11403693 | 4 | rtx-00 | zen5 | done | 32.2 h |
| gam_ddm4 | 11403693 | 1 | general-02 | virtual | done | 82.6 h |
| gam_ddm5 | 11404322 | 1 | rtx-02 | zen5 | done | 33.5 h |
| gam_ddm5 | 11404322 | 3 | a40-11 | zen3 | done | 76.6 h |
| gam_ddm5 | 11404322 | 2 | a40-11 | zen3 | done | 116.5 h |
| gam_ddm5 | 11404322 | 4 | a40-11 | zen3 | done | 137.1 h |
| gam_lnr6 | 11406608 | 5 | a40-02 | zen3 | **cancelled at 200/1500** | 38.6 h |
| gam_lnr6 | 11410717 | 6 | rtx-01 | zen5 (`--constraint`) | done, **chain 1 stuck** (step size 2.9e-05, lp__ -55,700 vs +38,900) | 84.8 h |
| gam_lnr_verticalhorizontal | 11411625 | 1 | rtx-00 | zen5 (`--constraint`) | done | 17.5 h |
| gam_lnr_verticalhorizontal | 11411625 | 2 | rtx-00 | zen5 (`--constraint`) | done | 20.6 h |
| gam_lnr_verticalhorizontal | 11411625 | 3 | rtx-00 | zen5 (`--constraint`) | done | 20.7 h |
| gam_lnr_verticalhorizontal | 11411625 | 4 | rtx-02 | zen5 (`--constraint`) | done | 14.5 h |
| gam_ddm4_verticalhorizontal | 11414141 | 1 | rtx-00 | zen5 (`--constraint`) | done | 26.7 h |
| gam_ddm4_verticalhorizontal | 11414141 | 2 | rtx-01 | zen5 (`--constraint`) | done | 17.8 h |
| gam_ddm4_verticalhorizontal | 11414141 | 3 | rtx-01 | zen5 (`--constraint`) | done | 21.4 h |
| gam_ddm4_verticalhorizontal | 11414141 | 4 | rtx-01 | zen5 (`--constraint`) | done | 20.1 h |
| gam_lnr6_verticalhorizontal | 11415945 | 1 | rtx-00 | zen5 (`--constraint`) | done | 41.5 h |
| gam_lnr6_verticalhorizontal | 11415945 | 2 | rtx-01 | zen5 (`--constraint`) | done | 54.2 h |
| gam_lnr6_verticalhorizontal | 11415945 | 3 | rtx-01 | zen5 (`--constraint`) | done | 48.6 h |
| gam_lnr6_verticalhorizontal | 11415945 | 4 | rtx-02 | zen5 (`--constraint`) | done | 57.0 h |
| gam_ddm5_verticalhorizontal | 11415949 | 1 | rtx-02 | zen5 (`--constraint` on sussexneuro) | done | 23.9 h |
| gam_ddm5_verticalhorizontal | 11415949 | 2 | rtx-02 | zen5 (`--constraint` on sussexneuro) | done | 23.8 h |
| gam_ddm5_verticalhorizontal | 11415949 | 3 | rtx-02 | zen5 (`--constraint` on sussexneuro) | done | 22.1 h |
| gam_ddm5_verticalhorizontal | 11415949 | 4 | rtx-02 | zen5 (`--constraint` on sussexneuro) | done | 23.4 h |
| gam_rdm_verticalhorizontal | 11417276 | 1 | rtx-00 | zen5 (`--constraint`) | done | 31.3 h |
| gam_rdm_verticalhorizontal | 11417276 | 2 | rtx-00 | zen5 (`--constraint`) | done | 29.9 h |
| gam_rdm_verticalhorizontal | 11417276 | 3 | rtx-00 | zen5 (`--constraint`) | done | 30.1 h |
| gam_rdm_verticalhorizontal | 11417276 | 4 | rtx-02 | zen5 (`--constraint`) | done | 35.5 h |
| gam_lnr6 | 11417300 | 6 (refit, `IGC_FILE_REFIT=always`) | rtx-02 | zen5 (`--constraint` on sussexneuro) | done, both chains healthy (step 0.005-0.008) | 76.7 h |
| gam_lnr_ebbinghaus | 11419150 | 1 | rtx-02 | zen5 (`--constraint`) | done, **adaptation failed** (step 1e-8 to 3e-5, Rhat 3.05; cogmod 0.3.3) | 35.9 h |
| gam_lnr_ebbinghaus | 11419150 | 2-4 | rtx-01 | zen5 (`--constraint`) | done, **adaptation failed** (step 5e-5 to 1e-3) | 32.3 / 36.5 / 32.0 h |
| gam_rdm5_verticalhorizontal | 11419122 | 1-4 | rtx-00 | zen5 (`--constraint`) | done | 65.6 / 66.7 / 64.6 / 41.1 h |
| gam_ddm4_ebbinghaus | 11423962 | 1 | rtx-00 | zen5 | done | 20.8 h (sacct) |
| gam_ddm4_ebbinghaus | 11423962 | 2 | rtx-01 | zen5 | done | 18.7 h (sacct) |
| gam_ddm4_ebbinghaus | 11423962 | 3 | rtx-00 | zen5 | done | 19.5 h (sacct) |
| gam_ddm4_ebbinghaus | 11423962 | 4 | rtx-01 | zen5 | done | 36.5 h (sacct) |
| gam_rdm_ebbinghaus | 11423963 | 1 | rtx-02 | zen5 | sampled, **saveRDS failed** (truncated shard deleted 2026-10-06) | 23.5 h (sacct) |
| gam_rdm_ebbinghaus | 11423963 | 2 | rtx-02 | zen5 | done | 33.7 h (sacct) |
| gam_rdm_ebbinghaus | 11423963 | 3 | rtx-02 | zen5 | done | 22.3 h (sacct) |
| gam_rdm_ebbinghaus | 11423963 | 4 | rtx-02 | zen5 | sampled, **saveRDS failed** (truncated shard deleted 2026-10-06) | 24.2 h (sacct) |
| gam_ddm5_ebbinghaus | 11423966 | 1 | rtx-01 | zen5 (sussexneuro) | sampled, **saveRDS failed** (truncated shard deleted 2026-10-06) | 32.4 h (sacct) |
| gam_ddm5_ebbinghaus | 11423966 | 2 | rtx-01 | zen5 (sussexneuro) | sampled, **saveRDS failed** (truncated shard deleted 2026-10-06) | 33.3 h (sacct) |
| gam_ddm5_ebbinghaus | 11423966 | 3 | rtx-01 | zen5 (sussexneuro) | sampled, **saveRDS failed** (truncated shard deleted 2026-10-06) | 32.4 h (sacct) |
| gam_ddm5_ebbinghaus | 11423966 | 4 | rtx-01 | zen5 (sussexneuro) | done | 33.6 h (sacct) |
| gam_rdm_ebbinghaus | 11430274 | 1 (refit of a failed save) | rtx-00 | zen5 (`--constraint`) | done | 25.3 h (sacct) |
| gam_rdm_ebbinghaus | 11430274 | 4 (refit of a failed save) | rtx-02 | zen5 (`--constraint`) | done | 30.3 h (sacct) |
| gam_ddm5_ebbinghaus | 11430275 | 1-3 (refit of the failed saves) | rtx-02 | zen5 (`--constraint` on sussexneuro) | done | 27.9 / 24.2 / 26.4 h (sacct) |
| gam_rdm5_ebbinghaus | 11553382 | 1-3 | rtx-01 | zen5 (`--constraint`) | done, converged (AGENT.md 4.10) | 47.4 / 59.6 / 64.0 h |
| gam_rdm5_ebbinghaus | 11553382 | 4 | rtx-00 | zen5 (`--constraint`) | done | 79.4 h |
| gam_lnr6_ebbinghaus | 11553384 | 2, 3 | rtx-02 | zen5 (`--constraint`) | done, **adaptation failed** (step 1e-4 to 5e-4, Rhat 3.05) | 84.5 / 82.0 h |
| gam_lnr6_ebbinghaus | 11553384 | 1, 4 | rtx-02 | zen5 (`--constraint`) | done 2026-10-13, same failure (step 8e-4 to 9e-6, Rhat 3.04-3.05) | 92.8 / 92.8 h (sacct) |
| gam_lnr_ebbinghaus | 11553388 | 1-4 (refit on cogmod 0.3.4) | rtx-00 | zen5 (`--constraint` on sussexneuro) | done, **adaptation failed** in all 8 chains (step 1.4e-4 to 5.7e-4, Rhat 3.04) | 61.9 / 40.7 / 35.0 / 41.6 h |
| gam_ddm4_verticalhorizontal | 11596775 | 1-4 (2026-10-13 refit: 1500 + 1000, cogmod 0.3.5) | rtx-01 | zen5 (`--constraint`) | done 2026-10-18: step 0.016-0.019 in all 8 chains, n_leapfrog 254, divergent 0-0.5%, max Rhat 1.83 per shard. Per chain ~25-28 h warmup + ~14-15 h sampling | 42.3 / 42.7 / 41.9 / 43.2 h |
| gam_ddm4_ebbinghaus | 11596774 | 4 (2026-10-13 refit: 1500 + 1000, cogmod 0.3.5) | rtx-01 | zen5 (`--constraint`) | done 2026-10-18: step 0.0163 / 0.0156, n_leapfrog 255, divergent 0, max Rhat 1.83. Chains 41.4 / 43.1 h | 43.2 h |
| gam_ddm4_ebbinghaus | 11596774 | 2, 3 (same run) | rtx-02 | zen5 (`--constraint`) | done 2026-10-19: step 0.014-0.017, n_leapfrog 254-255, divergent 0.2-0.4%, max Rhat 1.83. Chains 66.1 / 67.1 h and 58.2 / 60.5 h | 67.2 / 60.5 h |
| gam_ddm4_ebbinghaus | 11596774 | 1 (same run) | rtx-00 | zen5 (`--constraint`) | done 2026-10-19 12:51: step 0.0124 / 0.0175, mean n_leapfrog 382 (one chain at tree depth 9), divergent 0.4%, max Rhat 1.95. Chains 56.5 / 72.2 h | 72.3 h |
| gam_lnr_mullerlyer, **stanli** | 11603743 | 1 (stanli speed test, AGENT.md 6.6; 1500 + 1000, cogmod 0.3.5) | rtx-02 | zen5 (`--constraint` on sussexneuro) | done 2026-10-20 05:18: step 0.0064, n_leapfrog 766, treedepth 9.50, divergent 0.3%, max Rhat 1.83. Chains 64.4 / 57.4 h (warmup 45.0 / 44.5 h). Its 4 cmdstanr counterparts (11603736), on the same node, were at 1500-2200 / 2500 at that point | 64.8 h |
| gam_lnr_mullerlyer, **stanli** | 11603743 | 4 (same run) | rtx-00 | zen5 (`--constraint` on sussexneuro) | done 2026-10-20 04:29: step 0.00614, n_leapfrog 767, treedepth 9.50, divergent 0, max Rhat 1.83. Chains 63.6 / 55.3 h (warmup 37.9 / 39.2 h) | 64.0 h |
| gam_lnr_mullerlyer, **stanli** | 11603743 | 3 (same run) | rtx-00 | zen5 (`--constraint` on sussexneuro) | done 2026-10-20 22:46: step 0.00476, n_leapfrog 1023, **treedepth 10.00** in both chains, divergent 0, max Rhat 1.56. Chains 81.9 / 80.3 h (warmup 39.9 / 38.0 h, sampling 42 h each) | 82.3 h |
| gam_lnr_mullerlyer | 11603736 | 2, 4 (cmdstanr arm of the stanli test, 1500 + 1000, cogmod 0.3.5) | rtx-02 | zen5 (`--constraint` on sussexneuro) | done 2026-10-21 01:20 / 01:49: step 0.00683 / 0.00695, n_leapfrog 511 / 632, treedepth 9.00 / 9.13, divergent 0.1 / 0.2%, max Rhat 1.83 | 84.9 / 85.3 h |
| gam_lnr_mullerlyer | 11603736 | 3 (same run) | rtx-02 | zen5 (`--constraint` on sussexneuro) | done 2026-10-21 09:30: step 0.00642, n_leapfrog 766, treedepth 9.49, divergent 0.4%, max Rhat 1.83. Shard 1 was at 2000 / 2500 at 102 h, at treedepth 10 | 93.0 h |
| gam_lnr_mullerlyer | 11603736 | 1 (same run) | rtx-02 | zen5 (`--constraint` on sussexneuro) | done 2026-10-23 00:45: both chains at max treedepth on 99-100% of draws (AGENT.md 6.5). REPORT line not read | 132.3 h (sacct) |
| gam_lba_verticalhorizontal | 11596852 (`oc236`) | 1, 2 (2026-10-13 refit: 1500 + 1000, cogmod 0.3.5) | rtx-01 | zen5 (`--constraint`) | done 2026-10-19 18:10 / 22:07 | 77.6 / 81.6 h (sacct) |
| gam_lba_verticalhorizontal | 11596852 (`oc236`) | 3, 4 (same run) | rtx-01 / rtx-00 | zen5 (`--constraint`) | done 2026-10-20 17:30 / 2026-10-21 14:47 | 101.0 / 122.2 h (sacct) |
| gam_rdm5_ebbinghaus | 11596853 (`oc236`) | 2, 3, 4 (2026-10-13 refit: 1500 + 1000, cogmod 0.3.5) | rtx-00 | zen5 (`--constraint`) | done 2026-10-21 15:27 / 08:29 / 07:11. Shard 1 (rtx-00) still running at 125.9 h | 122.9 / 115.9 / 114.6 h (sacct) |
| gam_lnr6_mullerlyer | 11601935 (`asf25`) | 3 (2026-10-13 refit: 1500 + 1000, cogmod 0.3.5) | rtx-02 | zen5 (`--constraint`) | done 2026-10-20 19:51: step 0.0066 / 0.0052, n_leapfrog 839, divergent 0.2%, max Rhat 1.83. Shards 1, 2, 4 (rtx-02) still running at 125.6 h | 103.0 h (sacct) |
| gam_rdm5_ebbinghaus | 11596853 (`oc236`) | 1 (same run as 2-4) | rtx-00 | zen5 (`--constraint`) | done 2026-10-22 22:53 | 154.3 h (sacct) |
| gam_lnr6_mullerlyer | 11601935 (`asf25`) | 1, 2 (same run as 3) | rtx-02 | zen5 (`--constraint`) | done 2026-10-23 21:12 / 2026-10-24 04:23: step 0.0072 / 0.0032 and 0.0027 / 0.0045, n_leapfrog 767 / 1021, divergent 0.1 / 0.4%, max Rhat 1.86 / 1.83 | 176.4 / 183.6 h (sacct) |
| gam_lnr6_mullerlyer | 11601935 (`asf25`) | 4 (same run) | rtx-02 | zen5 (`--constraint`) | **`TIMEOUT`** at `long`'s 8-day wall, 2026-10-24 12:50, nothing saved. Chain 1 had finished, chain 2 was at 2400/2500 | 192.0 h |
| gam_lnr6_ebbinghaus | 11601936 (`asf25`) | 1, 2, 3 (2026-10-13 refit: 1500 + 1000, cogmod 0.3.5) | rtx-00 / rtx-02 / rtx-00 | zen5 (`--constraint`) | **`TIMEOUT`** at the 8-day wall, 2026-10-24 12:50 / 12:50 / 18:39, nothing saved. Shard 1: chain 2 done, chain 1 at 1800/2500; shard 2: both at 2000; shard 3: both at 2400 | 192.0 h each |
| gam_lnr6_ebbinghaus | 11601936 (`asf25`) | 4 (same run, started 2026-10-18 06:31) | rtx-01 | zen5 (`--constraint`) | done 2026-10-24 14:56, **adaptation failed** (step 2.6e-4 / 4.1e-4, n_leapfrog 1018, treedepth 9.98, divergent 0.7%, max Rhat 3.04: AGENT.md 4.10 C) | 152.4 h (sacct) |
| gam_lba_mullerlyer | 11602751 (`oc236`) | 1-4 (2026-10-13 refit: 1500 + 1000, cogmod 0.3.5) | rtx-01 | zen5 (`--constraint`) | done 2026-10-24 02:12 / 2026-10-24 22:23 / 2026-10-25 20:14 / 2026-10-25 15:46 | 104.0 / 120.3 / 122.7 / 104.6 h (sacct) |
| gam_rdm5_verticalhorizontal | 11601937 (`asf25`) | 1 (2026-10-13 refit: 1500 + 1000, cogmod 0.3.5) | rtx-02 | zen5 (`--constraint`) | done 2026-10-25 14:00: step 0.0047 / 0.0041, n_leapfrog 1023, treedepth 10.00, divergent 0, max Rhat 1.83 | 114.1 h (sacct) |
| gam_lba_ebbinghaus | 11602752 (`oc236`) | 3 (2026-10-13 refit: 1500 + 1000, cogmod 0.3.5) | rtx-02 | zen5 (`--constraint`) | cancelled by `oc236` 2026-10-25 14:18, resubmitted 23 s later as 11624187_3 (rtx-01). Reason not known | 94.8 h |
| gam_lba_ebbinghaus | 11602752 (`oc236`) | 1, 2 (same run) | rtx-00 / rtx-01 | zen5 (`--constraint`) | done 2026-10-26 04:52 / 12:58 | 116.4 / 118.2 h (sacct) |
| gam_ddm4_mullerlyer, **stanli** | 11615777 | 4 (stanli test, AGENT.md 6.8; 1500 + 1000, cogmod 0.3.5) | rtx-01 | zen5 (`--constraint`) | done 2026-10-25 01:09: step 0.0119, n_leapfrog 509, treedepth 8.99, divergent 0.6%, max Rhat 1.43 | 48.6 h |
| gam_ddm4_mullerlyer, **stanli** | 11615777 | 1, 2 (same run) | rtx-00 | zen5 (`--constraint`) | done 2026-10-25 19:21 / 2026-10-26 01:49: step 0.0104 / 0.0109, n_leapfrog 511 / 509, treedepth 9.00 / 8.98, divergent 0.1 / 0.4%, max Rhat 1.83 | 74.8 / 80.0 h |
| gam_ddm4_mullerlyer | 11615774 | 2 (cmdstanr arm of the 6.8 test) | rtx-00 | zen5 (`--constraint`) | done 2026-10-25 20:47: step 0.0102, n_leapfrog 511, treedepth 9.00, divergent 0, max Rhat 1.83 | 83.2 h |
| gam_rdm5_mullerlyer, **stanli** | 11612031 | 1-4 (stanli test, AGENT.md 6.7; 1500 + 1000, cogmod 0.3.5) | rtx-00 | zen5 (`--constraint` on sussexneuro) | done 2026-10-26 09:43 / 18:11 / 2026-10-25 21:52 / 2026-10-26 06:54: step 0.0032 / 0.0024 / 0.0032 / 0.0030, n_leapfrog 1023, **treedepth 10.00** in every chain, divergent 0, max Rhat 1.04 / 1.07 / 1.05 / 1.04 | 139.3 / 147.8 / 127.5 / 136.5 h |
| gam_rdm5_mullerlyer | 11612026 | 3 (cmdstanr arm of the 6.7 test) | rtx-02 | zen5 (`--constraint` on sussexneuro) | done 2026-10-26 17:12: step 0.0027 / 0.0038, n_leapfrog 1023, treedepth 10.00, divergent 0, **max Rhat 1.85**: its two chains are in different modes (AGENT.md 6.7) | 146.8 h |
| gam_lnr_mullerlyer, **stanli** | 11623606 | 2 (resubmission of 11603743_2, stanli 0.21.0) | rtx-02 | zen5 (`--constraint` on sussexneuro) | done 2026-10-27 04:42: step 0.00659, n_leapfrog 535, treedepth 9.01, divergent 0.1%, max Rhat 1.83 | 58.8 h |
| gam_ddm4_mullerlyer, **stanli** | 11615777 | 3 (stanli test, AGENT.md 6.8) | rtx-02 | zen5 (`--constraint`) | done 2026-10-27 21:23: step 0.0108, n_leapfrog 511, treedepth 9.00, divergent 0.2%, max Rhat 1.83 | 119.1 h |
| gam_ddm4_mullerlyer | 11615774 | 1 (cmdstanr arm of the 6.8 test) | rtx-00 | zen5 (`--constraint`) | done 2026-10-27 18:28: step 0.0107 / 0.0100, n_leapfrog 511, treedepth 9.00, divergent 0, max Rhat 1.83 | 128.8 h |
| gam_ddm4_mullerlyer | 11615774 | 4 (same run) | rtx-01 | zen5 (`--constraint`) | done 2026-10-28 02:06: step 0.0094 / 0.0101, n_leapfrog 511, treedepth 9.00, divergent 0.2%, max Rhat 1.83 | 135.4 h |
| gam_ddm4_mullerlyer | 11615774 | 3 (same run) | rtx-02 | zen5 (`--constraint`) | done 2026-10-28 23:31, inside the 8-day wall: step 0.0113 / 0.0098, n_leapfrog 510, treedepth 8.99, divergent 0.3%, max Rhat 1.83 | 156.9 h |
| gam_rdm5_mullerlyer | 11612026 | 1 (cmdstanr arm of the 6.7 test) | rtx-02 | zen5 (`--constraint` on sussexneuro) | done 2026-10-28 11:01: step 0.0027 / 0.0033, n_leapfrog 1023, treedepth 10.00, divergent 0, max Rhat 1.03 | 188.6 h |
| gam_rdm5_mullerlyer | 11612026 | 4 (same run) | rtx-00 | zen5 (`--constraint` on sussexneuro) | done 2026-10-29 23:20: step 0.0037 / 0.0025, n_leapfrog 1023, treedepth 10.00, divergent 0, **max Rhat 1.86**: one chain in the low mode (AGENT.md 6.7) | 224.9 h |
| gam_rdm5_mullerlyer | 11612026 | 2 (same run) | rtx-02 | zen5 (`--constraint` on sussexneuro) | done 2026-10-30 05:08: step 0.0030 / 0.0028, n_leapfrog 1023, treedepth 10.00, divergent 0, max Rhat 1.02 | 230.7 h |
| gam_lba_ebbinghaus | 11602752 (`oc236`) | 4 (2026-10-13 refit) | rtx-00 | zen5 (`--constraint`) | done 2026-10-28 09:22 | 130.5 h (sacct) |
| gam_lba_ebbinghaus | 11624187 (`oc236`) | 3 (resubmission of 11602752_3) | rtx-01 | zen5 (`--constraint`) | done 2026-10-29 05:55 | 87.6 h (sacct) |
| gam_rdm5_verticalhorizontal | 11601937 (`asf25`) | 2, 3 (2026-10-13 refit) | rtx-02 | zen5 (`--constraint`) | done 2026-10-28 19:27 / 17:57: step 0.0041 / 0.0043 and 0.0034 / 0.0044, n_leapfrog 1023, treedepth 10.00, divergent 0, max Rhat 1.03 / 1.03 | 118.3 / 109.6 h (sacct) |
| gam_rdm5_verticalhorizontal | 11601937 (`asf25`) | 4 (same run) | rtx-00 | zen5 (`--constraint`) | done 2026-10-30 05:05: step 0.0044 / 0.0044, n_leapfrog 1023, treedepth 10.00, divergent 0, max Rhat 1.84 | 136.3 h (sacct) |
| gam_lnr6_verticalhorizontal | 11601938 (`asf25`) | 1-4 (2026-10-13 refit) | rtx-02 / rtx-02 / rtx-01 / rtx-00 | zen5 (`--constraint`) | done 2026-10-29 22:36 / 2026-10-28 21:26 / 2026-10-27 22:13 / 2026-10-29 20:43: step 0.0046 / 0.0072, 0.0077 / 0.0075, 0.0092 / 0.0087, 0.0101 / 0.0064, n_leapfrog 795 / 510 / 511 / 766, divergent 0.2-0.4%, max Rhat 1.83 / 1.14 / 1.15 / 1.22 | 129.8 / 104.6 / 79.3 / 122.1 h (sacct) |
| gam_lnr_verticalhorizontal | 11626372 (`cc831`) | 1 (2026-10-13 refit settings) | rtx-02 | zen5 (`--constraint`) | done 2026-10-30 18:37: step 0.00595 / 0.0102, n_leapfrog 766 (chain 1 at treedepth 10 on every draw, chain 2 at 511), divergent 0.3%, max Rhat 1.06. Both chains took 2.4-2.8x the rtx-01 shards' chain times, so the node, not only chain 1's small step | 81.5 h |
| gam_lnr_verticalhorizontal | 11626372 (`cc831`) | 2, 3 (same run) | rtx-01 | zen5 (`--constraint`) | done 2026-10-28 14:30 / 12:43: step 0.0108 / 0.0108 and 0.0093 / 0.0100, n_leapfrog 511 / 510, divergent 0.1% / 0.4%, max Rhat 1.27 / 1.40 | 29.4 / 27.6 h |
| gam_lnr_verticalhorizontal | 11626372 (`cc831`) | 4 (same run) | rtx-00 | zen5 (`--constraint`) | done 2026-10-28 23:38: step 0.0096 / 0.0119, n_leapfrog 511, divergent 0.1%, max Rhat 1.49 | 38.5 h |
| gam_lnr_ebbinghaus | 11626373 (`cc831`) | 1, 2 (same settings) | rtx-00 | zen5 (`--constraint`) | done 2026-10-30 12:43 / 16:57, **adaptation failed again** (AGENT.md 4.10 C): step 8.0e-4 / 1.3e-4 and 2.6e-4 / 1.6e-4, n_leapfrog 1018 / 1021, divergent 1.0% / 0.3%, max Rhat 3.04, E-BFMI < 0.3 in one chain each | 75.6 / 79.9 h |
| gam_lnr_ebbinghaus | 11626373 (`cc831`) | 3 (same run) | rtx-01 | zen5 (`--constraint`) | done 2026-10-29 15:58, **adaptation failed**: step 1.1e-4 / 5.2e-5, n_leapfrog 1021, divergent 0.4%, max Rhat 3.04 | 51.9 h |
| gam_lnr_ebbinghaus | 11626373 (`cc831`) | 4 (same run) | rtx-00 | zen5 (`--constraint`) | done 2026-11-01 02:59, **adaptation failed**: step 3.6e-4 / 2.2e-4, n_leapfrog 1019, divergent 0.9%, max Rhat 3.00, E-BFMI < 0.3 in one chain | 104.5 h |
| gam_ddm5_verticalhorizontal, **stanli** | 11639227 | 1-4 (stanli 0.25.0, AGENT.md 6.10) | rtx-00 | zen5 (`--constraint`) | done 2026-11-02 11:09 / 11:57 / 11:36 / 12:24: step 0.0125 / 0.0117, 0.0108 / 0.0126, 0.0100 / 0.0108, 0.0101 / 0.0113, n_leapfrog 511, treedepth 9.00, divergent 0.1-0.2%, max Rhat 1.30 / 1.32 / 1.19 / 1.34 | 46.4 / 47.2 / 46.9 / 47.7 h |
| gam_rdm_ebbinghaus, **stanli** | 11639228 | 1-4 (same) | rtx-01 / rtx-01 / rtx-01 / rtx-00 | zen5 (`--constraint`) | done 2026-11-02 11:58 / 14:57 / 17:01 / 04:14: step 0.0065 / 0.0068 / 0.0066 / 0.0063, n_leapfrog 767 / 596 / 767 / 1002, treedepth 9.50 / 9.07 / 9.50 / 9.92, divergent 0.1%, max Rhat 1.08 / 1.08 / 1.05 / 1.04 | 46.4 / 48.6 / 50.6 / 34.5 h |
| gam_rdm_verticalhorizontal, **stanli** | 11641546 | 1-4 (same) | rtx-00 | zen5 (`--constraint`) | done 2026-11-04 05:20 / 10:56 / 12:54 / 12:39: step 0.0044 / 0.0042 / 0.0043 / 0.0042, n_leapfrog 1023, **treedepth 10.00 (every draw at the cap)**, divergent 0, max Rhat 1.02 / 1.02 / 1.02 / 1.03 | 49.1 / 47.8 / 49.3 / 48.7 h |
| gam_rdm_mullerlyer, **stanli** | 11641547 | 1-4 (same) | rtx-01 | zen5 (`--constraint`) | done 2026-11-05 07:24 / 2026-11-04 09:57 / 2026-11-05 16:27 / 14:22: step 0.0030 / 0.0030 / 0.0033 / 0.0034, n_leapfrog 1023, **treedepth 10.00 (every draw at the cap)**, divergent 0, max Rhat 1.04 / 1.04 / 1.04 / 1.03 | 67.4 / 45.5 / 73.5 / 69.3 h |
| gam_ddm5_ebbinghaus | 11643549 (`cc831`, cmdstanr) | 1-4 (1500 + 1000) | rtx-00 / rtx-02 / rtx-02 / rtx-01 | zen5 (`--constraint`) | done 2026-11-04 09:18 / 2026-11-05 07:16 / 19:02 / 06:42. `REPORT` (`cc831`'s fitlog, 2026-11-16): step 0.0115 / 0.0116, 0.0132 / 0.0106, 0.0121 / 0.0107, 0.0112 / 0.0129, n_leapfrog 510 / 474 / 511 / 511, treedepth 8.76-9.00, divergent 0.1-0.2%, max Rhat 1.27 / 1.45 / 1.62 / 1.05 | 41.5 / 62.1 / 73.9 / 58.2 h |
| gam_ddm5_mullerlyer | 11643550 (`cc831`, cmdstanr) | 1 (1500 + 1000) | rtx-02 | zen5 (`--constraint`) | done 2026-11-06 09:30. `REPORT` (fitlog, 2026-11-16): step 0.0060 / 0.0061, n_leapfrog 1023, **treedepth 10.00 (every draw at the cap)**, divergent 0.1%, max Rhat 1.45 | 75.3 h |
| gam_ddm5_mullerlyer | 11643550 (`cc831`, cmdstanr) | 2, 3, 4 (same run) | rtx-02 / rtx-00 / rtx-02 | zen5 (`--constraint`) | done 2026-11-06 12:52 / 17:09 / 2026-11-07 01:30. `REPORT`: step 0.0058 / 0.0062, 0.0061 / 0.0061, 0.0056 / 0.0061, n_leapfrog 1023, **treedepth 10.00**, divergent 0-0.1%, max Rhat 1.83 / 1.57 / 1.54. The same speed on rtx-00 as on rtx-02: the treedepth cap, not the node, sets this model's wall | 75.7 / 76.9 / 79.9 h |
| gam_lnr6_mullerlyer | 11662404 (`asf25`, cmdstanr, **`verylong`**) | 4 (rerun of the 2026-10-24 `TIMEOUT`, 1500 + 1000) | rtx-01 | zen5 (`--constraint`) | done 2026-11-11 16:56. `REPORT` (Ana's fitlog, 2026-11-16): step 0.0057 / 0.0042, n_leapfrog 1022, **treedepth 10.00**, divergent 0.2%, max Rhat 1.91; chains 97.7 / 124.7 h (warmup 54.8 / 76.9 h). The same shard ran 192 h on rtx-02 without finishing | 124.8 h (sacct) |
| gam_rdm_mullerlyer | 11698239 (cmdstanr, `long`) | 1, 2 (1500 + 1000, cmdstanr refit of 11641547, AGENT.md 6.11) | rtx-01 | zen5 (`--constraint`) | done 2026-11-18 20:05 / 2026-11-19 01:23. `REPORT`: step 0.0035 / 0.0031, 0.0030 / 0.0035, n_leapfrog 1023, **treedepth 10.00 (every draw at the cap)**, divergent 0, max Rhat 1.04 / 1.02 | 72.8 / 78.1 h |
| gam_rdm_verticalhorizontal | 11698240 (cmdstanr, `long`) | 1 (same, refit of 11641546) | rtx-02 | zen5 (`--constraint`) | done 2026-11-21 01:39. `REPORT`: step 0.0040 / 0.0039, n_leapfrog 1023, **treedepth 10.00**, divergent 0, max Rhat 1.02 | 111.8 h |
| gam_ddm5_verticalhorizontal | 11698241 (cmdstanr, `long`) | 1, 2 (same, refit of 11639227) | rtx-01 | zen5 (`--constraint`) | done 2026-11-20 18:08 / 22:25. `REPORT`: step 0.0100 / 0.0115, 0.0114 / 0.0114, n_leapfrog 511 / 510, treedepth 9.00 / 8.99, divergent 0 / 0.3%, max Rhat 1.47 / 1.24 | 46.0 / 45.0 h |
| gam_rdm5r_verticalhorizontal | 11698291 (cmdstanr, `sussexneuro`, 14 d) | 3 (1500 + 1000, AGENT.md 6.11) | rtx-02 | zen5 (`--constraint`) | done 2026-11-21 08:56. `REPORT`: step 0.0042 / 0.0046, n_leapfrog 928, treedepth 9.65, **divergent 16.0%**, accept 0.67, max Rhat 1.48 | 139.3 h |
| gam_rdm5r_mullerlyer | 11698290 (cmdstanr, `sussexneuro`, 14 d) | 4 (1500 + 1000) | rtx-02 | zen5 (`--constraint`) | done 2026-11-21 23:26. `REPORT`: step 0.0037 / 0.0041, n_leapfrog 1023, **treedepth 10.00**, divergent 0.1%, max Rhat 1.02 | 154.1 h |
| gam_rdm_mullerlyer | 11698239 (cmdstanr, `long`) | 3, 4 (same run as 1-2) | rtx-01 / rtx-02 | zen5 (`--constraint`) | done 2026-11-22 06:05 / 05:25. `REPORT`: step 0.0034 / 0.0033, 0.0032 / 0.0036, n_leapfrog 1023, **treedepth 10.00**, divergent 0, max Rhat 1.05 / 1.02. Twice shards 1-2's wall on the same node, rtx-01 | 154.8 / 139.6 h |
| gam_rdm5r_ebbinghaus | 11698292 (cmdstanr, `sussexneuro`, 14 d) | 4 (same run as 1-2) | rtx-02 | zen5 (`--constraint`) | done 2026-11-23 08:23. `REPORT`: step 0.0061 / 0.0072, n_leapfrog 767, treedepth 9.50, divergent 0, accept 0.92, max Rhat 1.19 | 185.6 h |
| gam_rdm5r_verticalhorizontal | 11698291 (cmdstanr, `sussexneuro`, 14 d) | 2, 4 (same run as 1, 3) | rtx-02 | zen5 (`--constraint`) | done 2026-11-23 14:43 / 20:18. `REPORT`: step **0.0013 / 0.0040**, 0.0043 / 0.0040, n_leapfrog 1023, **treedepth 10.00**, divergent 0, accept 0.94 / 0.93, **max Rhat 1.95** / 1.03 (shard 2's chains in the two modes) | 193.2 / 198.6 h |
| gam_rdm5r_mullerlyer | 11698290 (cmdstanr, `sussexneuro`, 14 d) | 2 (same run as 1, 4) | rtx-00 | zen5 (`--constraint`) | sampled (both chains finished, 1000 draws each), then **saveRDS failed** 2026-11-24 07:55 ("error writing to connection"; `/mnt/lustre` 89% full, no user quota; rdm_ebbinghaus shards saved fine 12 and 27 min later). CSVs kept in `models/stan_csv/gam_rdm5r_mullerlyer_MullerLyer_2_11698290/` (2 x 303 MB). **Rebuilt from them** as 11803566 (`./hpc rebuild`, a40-12, 16 min), every sibling check passed. `REPORT`: step 0.0035 / 0.0034, n_leapfrog 1023, **treedepth 10.00**, divergent 0, accept 0.93, max Rhat 1.07 | 210.8 h (sacct) |
| gam_rdm_ebbinghaus | 11698242 (cmdstanr, `long`) | 1, 2 (1500 + 1000, cmdstanr refit of 11639228) | rtx-01 | zen5 (`--constraint`) | done 2026-11-24 08:22 / 08:07. `REPORT`: step 0.0063 / 0.0061, 0.0064 / 0.0065, n_leapfrog 1020 / 782, treedepth 9.99 / 9.39, divergent 0, max Rhat 1.03 / 1.03 | 78.7 / 50.7 h |
| gam_rdm5r_verticalhorizontal | 11698291 (cmdstanr, `sussexneuro`, 14 d) | 1 (same run as 3) | rtx-02 | zen5 (`--constraint`) | done 2026-11-22 07:43. `REPORT`: step 0.0017 / 0.0042, n_leapfrog 602, treedepth 7.28, **divergent 43.4%**, accept 0.55, **max Rhat 2.00** (the two modes of AGENT.md 6.11, 2026-11-21) | 162.3 h |
| gam_rdm5r_ebbinghaus | 11698292 (cmdstanr, `sussexneuro`, 14 d) | 1, 2 (1500 + 1000) | rtx-00 / rtx-02 | zen5 (`--constraint`) | done 2026-11-22 08:38 / 13:32. `REPORT`: step 0.0061 / 0.0055, 0.0071 / 0.0066, n_leapfrog 1023 / 656, treedepth 10.00 / 9.19, divergent 0, **max Rhat 1.45** / 1.12 | 162.7 / 167.6 h |
| gam_rdm_verticalhorizontal | 11698240 (cmdstanr, `long`) | 2, 3 (same run as 1) | rtx-02 | zen5 (`--constraint`) | done 2026-11-22 12:43 / 13:37. `REPORT`: step 0.0045 / 0.0043, 0.0043 / 0.0041, n_leapfrog 1023, **treedepth 10.00**, divergent 0, max Rhat 1.02 / 1.02 | 146.9 / 147.7 h |
| gam_ddm5_verticalhorizontal | 11698241 (cmdstanr, `long`) | 3, 4 (same run as 1-2) | rtx-01 | zen5 (`--constraint`) | done 2026-11-22 14:35 / 2026-11-23 03:54. `REPORT`: step 0.0123 / 0.0128, 0.0120 / 0.0114, n_leapfrog 510, treedepth 8.99, divergent 0.3% / 0.2%, max Rhat 1.13 / 1.46 | 44.4 / 53.5 h |
| gam_rdm5r_mullerlyer | 11698290 (cmdstanr, `sussexneuro`, 14 d) | 1 (same run as 4) | rtx-01 | zen5 (`--constraint`) | done 2026-11-23 05:12. `REPORT`: step 0.0032 / 0.0029, n_leapfrog 1023, **treedepth 10.00**, divergent 0, max Rhat 1.03 | 184.1 h |
| lin_ddm5best_mullerlyer, **stanli 0.31.0** | 11900196 (`long`, 8 d) | 1, 2 (1000 + 1000, Study 2, AGENT.md 6.19) | rtx-01 | zen5 (`--constraint`) | done 2026-12-06 02:00 / 2026-12-05 23:03. `REPORT`: step 0.0069 / 0.0076, n_leapfrog 606 / 510, treedepth 8.62 / 8.99, **divergent 19.2%** / 0.3%, accept **0.59** / 0.92, **max Rhat 1.95** / 1.23 (shard 1's chain 2 at treedepth 10 from the start of sampling) | 39.9 / 37.0 h |
| lin_ddm5best_mullerlyer, **stanli 0.31.0** | 11900196 (`long`, 8 d) | 3, 4 (same run) | rtx-02 | zen5 (`--constraint`) | **bus error** 2026-12-06 09:05:00 (exit 135, "non-existent physical address" in `sample_model()`), at 1200-1300 / 2000 and 400-500 / 2000. Every shard on rtx-02 at that moment died with it, and the two started there next; none on rtx-00/01 (AGENT.md 6.19, 2026-12-08) | 30.7 / 11.9 h (sacct) |
| lin_ddm5best_ebbinghaus, **stanli 0.31.0** | 11900237 (`long`, 8 d) | 1, 2, 3 (1000 + 1000) | rtx-00 / rtx-01 / rtx-01 | zen5 (`--constraint`) | done 2026-12-07 06:24 / 12:20 / 12:41. `REPORT`: step 0.0101 / 0.0093 / 0.0097, n_leapfrog 511 / 510 / 511, treedepth 9.00, divergent 0.2-0.3%, accept 0.91-0.92, max Rhat 1.78 / 1.77 / 1.64 | 31.2 / 34.3 / 32.2 h |
| lin_ddm5best_ebbinghaus, **stanli 0.31.0** | 11900237 (`long`, 8 d) | 4 (same run) | rtx-02 | zen5 (`--constraint`) | **bus error** 2026-12-06 09:05:00 in warmup (as above) | 0.6 h (sacct) |
| lin_ddm5weber_ebbinghaus, **stanli 0.31.0** | 11900238 (`long`, 8 d) | 1, 2 / 3, 4 (1000 + 1000) | rtx-02 | zen5 (`--constraint`) | **bus error**: 1-2 at 2026-12-06 09:05:00 (started 08:30); 3-4 started on rtx-02 at 09:05:03 and died at 09:35 / 09:27, all in warmup | 0.6 / 0.5 / 0.4 h (sacct) |
| lin_ddm5sqrt_mullerlyer, **stanli 0.31.0** | 11911484 (`long`, 8 d) | 4 (refit of 11866770's stuck shard 4) | rtx-01 | zen5 (`--constraint`) | done 2026-12-08 04:59. `REPORT`: step 0.0087, n_leapfrog 511, treedepth 9.00, divergent 0.2%, accept 0.92, max Rhat 1.38 | 32.2 h |

## What it says so far (updated 2026-09-26)

- **Every zen5 (`rtx`) shard finished, and every slow shard was on something
  else.** The cleanest evidence compares shards *within the same array*, which
  share the code, data and submission time and differ only in the node:
  - gam_lnr6 11399603: 71-86 h on rtx-01; the a40-11 shard had done a third
    of its iterations after 108 h, so it was roughly 4x slower.
  - gam_ddm5 11404322: 33.5 h on rtx-02 against 76.6 h for the first a40-11
    shard to finish (2.3x); the other two a40-11 shards were
    two-thirds of the way through after 80 h.
  - gam_ddm4 11403693: 25-39 h on rtx-00 against 82.6 h on general-02 (2-3x).
  - gam_lnr6 shard 6 (rtx-01, zen5) reached iteration 300 in 21 h and 600
    in 34 h. Shard 4 (a40-11, zen3) took about 56 h to reach 300, and shard 5
    (a40-02) 17 h for its first 100.
- The backup gam_lnr6 shard on a40-02 (zen3, lightly loaded) was as slow as
  the one on a40-11, so the slowdown looks like the CPU generation rather than
  one overloaded node.
- The 2026-09-18 runs (cpu-01 and a40-16) predate the 2026-09-20 rerun, so
  comparing them with the rtx rows mixes two code versions. Within that run,
  cpu-01 (zen4) finished gam_lnr in about 43 h, while a40-16 (zen3) had done
  40% after 47 h. Across all runs the order is zen5 > zen4 > zen3.
- **Caveat:** so far that is a handful of shards per node type, and node load
  varies (rtx-01 carried 94 of its 128 CPUs and was still fast). This is a
  strong pattern, not a controlled measurement.

## Rule of thumb until the evidence says otherwise

Pin long fits to zen5 nodes:

```bash
./hpc fit <model> --constraint=amd_zen5
```

The cost is a smaller pool of nodes, so a job can queue for longer. Check
`squeue` after submitting. If it sits in `PENDING` with reason `Resources`
while zen3 nodes are free, the wait may cost more than the slowdown would.
