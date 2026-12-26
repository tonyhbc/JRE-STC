# Joint Recurrent-Exposure Simulated Treatment Comparison (JRE-STC)

R code for *Joint recurrent-exposure simulated treatment comparison for recurrent events under informative follow-up*.

Participants at higher risk of recurrent events may also leave a trial earlier. JRE-STC jointly models event counts and follow-up termination. For each participant profile in the comparator population, it simulates both outcomes under the index treatment and the common control to estimate a marginal rate ratio for an anchored indirect comparison.

<p align="center">
  <img src="./jstc_turf.png" width="640" alt="Two buses travel from the index trial to the comparator trial. The NB-STC bus carries the outcome model alone. The JRE-STC bus also carries exposure time, follow-up status, and the covariate distribution.">
</p>

## Requirements

Install the required packages in R.

```r
install.packages(c("MASS", "survival", "ggplot2", "patchwork", "scales"))
```

## Skin cancer application

Two placebo-controlled trials provide an indirect comparison of DFMO and Î²-carotene for preventing new skin tumors. The primary analysis reconstructs participant profiles from Î²-carotene trial summaries. A benchmark uses the observed profiles.

Run the following commands from the directory containing the three R scripts and `data/`. The analysis loads `jre_stc_sv1.R` automatically.

```sh
Rscript skin_stc_sv1.R
Rscript figures.R
```

The analysis writes the manuscript table to `output/paper_table.csv`. The figure script reads the saved model fits and writes three PDFs to `output/`.

## Simulation study

Each of the 11 scenarios has two scripts. The first runs JRE-STC, plug-in negative binomial STC (NB-STC), and Bucher'ss method. The second runs NB-STC with G-computation.

Run both scripts for scenario 1 from the `Simulation/` directory.

```sh
Rscript joint_simulate_1.R
Rscript g_nbstc_simulate_1.R
```

Replace `1` in both filenames to run another scenario. By default, the scripts print results to the console. Set `JRESTC_OUTPUT_DIR` to a new directory before running them to save the results.
