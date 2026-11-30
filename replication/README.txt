IntegMultiReg replication materials (version 0.1.5)

Installation

The included source archive contains the package and its simIMR and kircIMR
example data. If CRAN provides version 0.1.5, install it in R with:

  install.packages("IntegMultiReg")

To install the included version directly, use:

  install.packages("IntegMultiReg_0.1.5.tar.gz", repos = NULL, type = "source")

Source installation requires an R-compatible C compiler and GSL (>= 2.0),
including its headers and libraries. The package requires R >= 4.0.0.
The table calculations use survival (a recommended R package); full-chain
diagnostics also use posterior. Install these R dependencies with:

  install.packages(c("survival", "posterior"))

The parallel package is included with R. No TeX or Python installation is
needed to run the scripts.

Displayed examples and figures

Open a terminal in this extracted directory and run:

  Rscript IntegMultiReg-replication.R

This ordinary R script contains all 17 displayed code blocks from the article,
in order, with section comments. It prints their output, including
print(fit, threshold = 0.5). The ranked printout includes the repeated header
abbreviated by '...' in the article. This run takes approximately 2-3 minutes
on the recorded system.

At the end, the script exports selection.pdf, top_features.pdf, trace.pdf,
theta-trace.pdf and selection-trace.pdf to figures/. These reproduce the
article's three simulated-data figures and its two appendix diagnostic figures.
The two displayed plot() calls also use R's usual script graphics device.

Tables and diagnostics

Run:

  Rscript IntegMultiReg-tables.R

With refit <- FALSE at the top of the script, this checks the supplied
intermediate results in seconds. Table 9 is formed from the pooled four-chain
inclusion summaries. Table 10 is recalculated from the subject-level
out-of-fold predictions, including subgroup and overall mean (SD) scores.
The script also prints the supplied SIM and KIRC diagnostic summaries.

Set refit <- TRUE to repeat all fitting: four chains for each of the three
simulated outcomes under IMR and BMS, five paired repetitions of five-fold
cross-validation, and four KIRC chains. The complete calculation is contained
in the same script. It reads the supplied CSV folds and seeds; no other worker
scripts or saved fitted objects are required. Fresh results are written to
results/refitted/, preserving the supplied results.

The n_cores variable controls parallel R processes (initially 4). Windows uses
one process. Recorded component times are 8-12 seconds per simIMR fit, about
7 minutes for the 150 cross-validation training fits with four processes,
and about 43 seconds per KIRC chain. A full run with four processes takes
approximately 10-15 minutes, including the diagnostics.

The results/ directory contains only the fixed design CSVs, three
out-of-fold prediction CSVs, comparison summaries, pooled inclusion summaries
and selection-diagnostic summaries needed to check these tables.

Simulation-data generation

Optionally run:

  Rscript make_simIMR.R

This regenerates simIMR with seed 2024 and writes data/simIMR.rda. The analysis
scripts use the installed package data directly.

Recorded computation settings

The numerical reference uses R 4.4.2 on macOS ARM64, GSL 2.8 and Apple Clang 17.
The scripts fix numerical-library thread counts to one and use R's
Mersenne-Twister / Inversion / Rejection random-number settings.
The displayed fitting and conditional-draw seeds are in the first script.
Four-chain runs use seeds 1-4. Cross-validation folds and round seeds are in
results/design/; the public cv_imr() function determines the fold-fit seeds.
IMR and BMS use the same folds and fitting seeds.

Long MCMC runs are exactly reproducible on the recorded platform. On other
platforms, floating-point differences can change the sampled chains, so
inclusion probabilities may differ within their Monte Carlo error; borderline
features near the 0.5 threshold, such as some kircIMR features, can then change
classification. Tables 9 and 10 can always be checked exactly from the supplied
intermediate results with refit <- FALSE in IntegMultiReg-tables.R.

Full session information for the reference environment follows.

R version 4.4.2 (2024-10-31)
Platform: aarch64-apple-darwin20
Running under: macOS 26.3.1

Matrix products: default
BLAS:   /Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/lib/libRblas.0.dylib 
LAPACK: /Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.0

locale:
[1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8

time zone: America/Chicago
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] posterior_1.6.1     survival_3.8-6      IntegMultiReg_0.1.5

loaded via a namespace (and not attached):
 [1] tensorA_0.36.2.1     backports_1.5.0      Matrix_1.7-1        
 [4] lattice_0.22-6       magrittr_2.0.3       splines_4.4.2       
 [7] glue_1.8.0           abind_1.4-8          tibble_3.2.1        
[10] pkgconfig_2.0.3      generics_0.1.3       lifecycle_1.0.4     
[13] cli_3.6.4            grid_4.4.2           vctrs_0.6.5         
[16] compiler_4.4.2       distributional_0.6.0 checkmate_2.3.2     
[19] pillar_1.10.1        rlang_1.1.5         
