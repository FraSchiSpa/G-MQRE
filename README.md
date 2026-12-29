# Generalised M-quantile random-effects model for discrete response: an application to the number of visits to physicians

Francesco Schirripa Spagnolo (1), Vincenzo Mauro (2) and Nicola Salvati (1)

1. Dipartimento di Economia e Management, Università di Pisa, Via Cosimo Ridolfi, 10, 56124 Pisa, Italy
2. Dipartimento di Scienze Politiche, della Comunicazione e delle Relazioni Internazionali, Università di Macerata, Macerata, Italy

This repository contains the code and data of the paper:

> Schirripa Spagnolo, F., Mauro, V., Salvati, N. (2021). Generalised M-quantile random-effects model for discrete response: An application to the number of visits to physicians. *Biometrical Journal*, 63(4), 859–874. https://doi.org/10.1002/bimj.202000180

Questions, comments and remarks about the code should be addressed to: Francesco Schirripa Spagnolo, email: francesco.schirripa(at)ec.unipi.it

## Content

- The file `GMQRE_2L_poisson.R` contains the function to fit the G-MQRE model proposed in Section 4
- The file `glm.mq.poisson.R` contains the function to fit the G-MQ model (Eq. 7)
- The file `opt_c_beta_function.R` contains the function to select the tuning constant in G-MQRE (Section 4.4)

### Folder `case_study`

Contains data and code to reproduce the results reported in Section 3 and Section 6 of the manuscript.

#### `./data`

Simulated data that mimic (the main features of) the real HCAMS 99/00 data are stored in the file `simHCAMS9900.RData`. The data contain the following columns:

- `id`, numerical sequential identifier
- `age2`, age group 70–74 (binary)
- `age3`, age group 75–79 (binary)
- `age4`, age group 80–84 (binary)
- `age5`, age group 85 and above (binary)
- `male`, gender (binary)
- `tuscany`, region Tuscany (binary)
- `umbria`, region Umbria (binary)
- `GV`, number of generic visits
- `SV`, number of visits to specialized doctors
- `Distretti`, HD code

A detailed description of the variables is reported in Section 3 of the manuscript.

#### `./code`

- The file `DataAnalysis_Sec3_Sec6.R` contains the code lines to run to obtain the results reported in Section 3 and Section 6 of the manuscript (NOTE: results can be different due to the use of simulated data)

### Folder `simulation`

Contains the code to reproduce the results reported in Section 5 of the manuscript.

- `Sim_Scenario1.R` contains the code lines to run to obtain the simulation results of Scenario 1 (see Section 5)
- `Sim_Scenario2.R` contains the code lines to run to obtain the simulation results of Scenario 2 (see Section 5)
- `Sim_Scenario3.R` contains the code lines to run to obtain the simulation results of Scenario 3 (see Section 5)

NOTE on `Sim_Scenario1.R`, `Sim_Scenario2.R`, `Sim_Scenario3.R`:

- To avoid running a long computation you can reduce the number of simulations (`NoSim`, line 47 or 48 in the R files).
- The number of cores for the simulations has been set as the number of available cores minus 1 (`numCores`, line 202 or 203).
- Simulations are obtained using a Linux system. If you are using Windows or macOS you have to replace the line that creates the cluster (line 203 or 204) in the three files above with:

  ```r
  cl1 <- makeCluster(numCores, type = "SOCK")
  ```

  Alternatively you can use `makePSOCKcluster(numCores)` or `makeSOCKcluster(numCores)` in package `snow`.

## How to run the code

To reproduce the results presented in the manuscript, just run the four files in the folders `case_study/code` and `simulation`.

Run all of them with the main folder of the repository as the working directory. For `DataAnalysis_Sec3_Sec6.R`, first replace line 32 with:

```r
load("case_study/data/simHCAMS9900.RData")
```

## Session info

```
> sessionInfo()
R version 3.6.2 (2019-12-12)
Platform: x86_64-pc-linux-gnu (64-bit)
Running under: Ubuntu 16.04.6 LTS

Matrix products: default
BLAS:   /usr/lib/libblas/libblas.so.3.6.0
LAPACK: /usr/lib/lapack/liblapack.so.3.6.0

locale:
 [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C
 [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8
 [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8
 [7] LC_PAPER=en_US.UTF-8       LC_NAME=C
 [9] LC_ADDRESS=C               LC_TELEPHONE=C
[11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C 

attached base packages:
[1] parallel  stats     graphics  grDevices utils     datasets  methods  
[8] base     

other attached packages:
 [1] lqmm_1.5.5        doParallel_1.0.16 iterators_1.0.13  foreach_1.5.1    
 [5] sampling_2.8      xtable_1.8-4      lme4_1.1-26       Matrix_1.2-18    
 [9] nlme_3.1-142      MASS_7.3-51.4    

loaded via a namespace (and not attached):
 [1] Rcpp_1.0.5       codetools_0.2-16 lattice_0.20-38  SparseGrid_0.8.2
 [5] grid_3.6.2       minqa_1.2.4      nloptr_1.2.2.2   boot_1.3-23     
 [9] splines_3.6.2    statmod_1.4.35   tools_3.6.2      compiler_3.6.2  
[13] lpSolve_5.6.15  


```

## License

This code is released under the [MIT License](LICENSE).
