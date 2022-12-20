## Welcome to the MR-PROLLIM wiki!  

MR-PROLLIM is an R package that implements the MR-PROLLIM algorithms.  

Mendelian randomization (MR) is a statistical technique that uses genetic variants as instrumental variables (IVs) to infer causality between traits. In dealing with a binary outcome, there are two challenging barriers on the way towards a valid MR analysis. The first one is the inconsistency of the traditional ratio estimator. Briefly, this estimator is consistent for neither the conditional logarithmic odds ratio (OR) defined by a logistic regression nor the population-averaged one given by an ideal randomized controlled trial (RCT). The second barrier, which may cause substantial distortions to MR results, is the potential horizontal pleiotropy of SNPs.  

MR-PROLLIM aims to surmount both the barriers. It adopts Pleiotropy-RObust Log-LInear Model (PROLLIM) to parameterize the associations between traits and uses risk ratio (RR), a collapsible effect measure, to define the causality. MR-PROLLIM currently consists of three different method series, of which two are novel and named as random-effects and fixed-effects MR-PROLLIM, respectively. The third method series is a collection of classic outlier-robust MR algorithms, including the weighted median, weighted mode, _Q_ statistic-based outlier removal, and additive random-effects combination. These classic algorithms are adapted to fit the log-linear models. MR-PROLLIM also accounts for the format of the exposure. It currently supports continuous and binary exposures.  

MR-PROLLIM relies on maximum likelihood estimation (MLE) and requires **individual-level data**. For binary exposure, the data should be measured in one sample. For continuous exposure, the data can be measured in one sample or two independent samples.  

***
### Installation
To install MR-PROLLIM, run `devtools::install_github("limintao-pku/MR-PROLLIM")` or `remotes::install_github("limintao-pku/MR-PROLLIM")`.  
If you haven't installed the `devtools` or `remotes` package, run `install.packages("devtools")` or `install.packages("remote")`.  
Use `library(MRprollim)` to load the package.  

***
### Flowchart for using MR-PROLLIM
![Flowchart for MR-PROLLIM package](https://user-images.githubusercontent.com/117837946/208683660-b53ac2b8-73be-4fb0-91a0-289425a57fd3.jpg)
We recommend a two-step SNP selection procedure in MR-PROLLIM practice:  
1. First-step SNP selection: Obtain a group of candidate SNPs according to external GWAS summary data. These candidates are significant and nominally independent (e.g., LD _r_<sup>2</sup> < 0.05). The first-step _P_ threshold may be set at a relaxed level to include a few thousand candidate SNPs.
2. Second-step SNP selection: Select according to Wald _P_ values calculated based on individual-level data. The second-step _P_ threshold may be stricter and should keep the probability that one zero-effect SNP passes these two sequential tests at a low level. This probability can be estimated with `calcu_fpr` if the two tests are correlated. Otherwise, it can be simply calculated as `first-step threshold * second-step threshold`.
  


