# AGENTS.md: exocam-trend

Time-series convergence diagnostics for monthly-mean (`nhtfrq=0`) CESM/ExoCAM output (`cam.h0`, `cice.h`, `clm2.h0`). Computes area-weighted global means, running averages, trend slopes, and optional per-level 3D profiles (`--profile`). See `README.md` or `python trend.py --help` for full CLI flags.

## Running and layout

- Dependencies: `netCDF4`, `numpy`, `matplotlib`, `tqdm` (no `xarray` or `exocampy_tools`).
- Runs from any working directory (`vars.in`, `cache/`, `data/`, `plots/` resolve against `trend_utils.REPO_DIR`; override with `--vars` / `--cache-dir`).
- File path precedence: `--testdir PATH` (flat dir) -> `--rundir` (`$dir/rundir/<case>/run/`) -> default archive (`$dir/archive/<case>/<comp>/hist/`). Base `dir` is set near the top of `trend.py` (`/gpfsm/dnb33/etwolf/cesm_scratch/`).
- Modules: `trend.py` (6-phase driver: file scan, interval check, read/avg, energy balance, running means, output/summary), `trend_core.py` (area weights, netCDF I/O, JSONL cache, running stats), `trend_utils.py` (`vars.in` parser, screen/text/plot output, energy balance), `vars.in` (read/print/plot namelist for atm/ice/lnd).
- Tests: `test_cache.py`, `test_paths.py`.

## Key conventions and invariants

- **Per-file JSONL cache (`cache/<case>.<comp>.jsonl`).** Appended as each file is read; later records win and partial last lines are skipped. Reused only when file size, mtime, area weights, and `CACHE_VERSION` (`trend_core.py`) match. Bump `CACHE_VERSION` whenever masking, weighting, or `PMID` formulas change. Use `--no-cache` to bypass.
- **Array indexing offsets.** `vavg_vecA` has leading coordinate offset `atm_vars_offset = 4` (`time, lon, lat, lev`); ice/land have offset `1` (`time`). Derived `energy` (`etop = FSNT - FLNT`, `ebot = FSNS - FLNS - LHFLX - SHFLX`) is appended at `nvtotA-2` and `nvtotA-1` and requires those six fluxes in the atm read list. `read_monthly_files` returns `(n_months, len(varnames))` with no offset.
- **2D vs 3D fields.** `vars.in` fields are 2D (`var[0, :, :]`). 3D `cam.h0` fields are handled only via `--profile VARS` (per-model-level global means + `PMID = hyam*P0 + hybm*<PS>`, no pressure interpolation, no running means or plots).
- **Slice offset assumes complete years.** `read_monthly_files` skips `(start_year - 1) * 12` files in the sorted glob; gaps or partial years before `start_year` silently misalign the slice.
- **Grid assumptions.** `build_area_weights` assumes uniform `dlon` and identical `(nlat, nlon)` across all files in a run.
- **`data/` and `plots/` are not auto-created** (missing dirs raise `FileNotFoundError` with `--save-data` / `--plots`).
- **Known limits:** `timeSeriesPlots` only plots atmosphere variables (ice/land are stubbed). If `--int1 >= --int2`, `int1` resets to 1 year with a warning.
