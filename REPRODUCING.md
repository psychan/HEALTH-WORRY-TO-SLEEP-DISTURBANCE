# Reproducing the published numbers

1. Install R 4.3.3 and the packages listed in `README.md`.
2. Obtain the Corona Health export and save it as `data/EMA1.csv`.
3. From the repository root run:

   ```bash
   Rscript run_all.R
   ```

4. Check `output/sessionInfo.txt` and `output/package_versions.csv` against the
   versions reported with the manuscript.
5. The pipeline is deterministic given the seed in `R/00_setup.R`. The
   direction bootstrap resamples persons, not rows, and the seed is set before
   each resampling block.

Expected run time is dominated by the stability screening, the 1000-resample
direction bootstrap and the six sensitivity analyses. `Rscript run_all.R --fast`
skips those blocks and is intended only for checking that the data and
environment are set up correctly.
