# ci-speed

Goal: lower the wall time of the slowest job of the impg CI workflow (`.github/workflows/rust_build_test.yml`).
Number: slowest job wall minutes, printed by `python3 runs.py 20` (per run: max, sum of jobs, created to done).
Per-step seconds: `python3 steps.py <run id> ...` (output in `steps-49814241184-49823146489.txt`).

## Per-step seconds (runs 49814241184 / 49823146489, 2026-12-16)

| Step | ubuntu-latest | ubuntu-24.04-arm | macos-latest |
|---|---|---|---|
| Install dependencies | 12 / 17 | 25 / 18 | 39 / 28 |
| rust-cache restore | 1 / 1 (no cache found) | 15 / 13 (full hit) | 28 / 29 (full hit) |
| Build (cargo test --no-run) | 534 / 436 | 228 / 222 | 392 / 325 |
| Test (--test-threads=1) | 307 / 280 | 315 / 313 | 517 / 487 |
| Check examples | 58 / 47 | 24 / 24 | 36 / 25 |
| Clippy | 33 / 26 | 29 / 27 | 42 / 28 |
| Job total (min) | 16.3 / 14.0 | 11.0 / 10.7 | 18.1 / 15.8 |

Run 49833810481 ubuntu-latest: Install dependencies took 728 s (apt mirror), job 28.0 min.

## Findings
- With a full cache hit (arm, macOS) the Build step compiles only the impg crate: library about 2.5 min on arm and 3.6 min on macOS, then 40 test binaries and bins about 1 min more.
- Test step: two tests dominate on Linux, test_align_formats.rs (75-107 s) and test_align_graph_same_alignments.rs (47-69 s), out of 280-313 s. On macOS, the wfmash tests (about 60 s each) and panel_route tests add up to 487-517 s.
- ubuntu-latest never hits the cache: the key includes an md5 of the CPU flags, which took 3 values (0c21..., 9d95..., bf2d...) across x64 runners, and the repo cache held 11.05 GB (11 entries, about 1 GB each) above the 10 GB GitHub limit.
- macOS jobs waited up to 5 min for a runner (run 49823146489: created 14:43:24 UTC, started 14:48:28 UTC). That is GitHub capacity.

## Attempts

| PR / run | Change | Slowest job before | After (cold) | After (warm) | Kept |
|---|---|---|---|---|---|
| pangenome/impg#442 | cancel superseded PR runs, rust-cache save-if main only | 15.8-21.3 min (10 runs) | not measured | not measured | open (draft) |
