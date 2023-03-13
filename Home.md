## Welcome to the MR-PROLLIM wiki!  

MR-PROLLIM is an R package that implements the MR-PROLLIM algorithms.  

Mendelian randomization (MR) is a statistical technique that uses genetic variants as instrumental variables (IVs) to infer causality between traits. In dealing with a binary outcome, there are two challenging barriers on the way towards a valid MR analysis. The first one is the inconsistency of the traditional ratio estimator. Briefly, this estimator is consistent for neither the conditional logarithmic odds ratio (OR) defined by a logistic regression nor the population-averaged one given by an ideal randomized controlled trial (RCT). The second barrier, which may cause substantial distortions to MR results, is the potential horizontal pleiotropy of SNPs.  

MR-PROLLIM aims to surmount both the barriers. It adopts Pleiotropy-RObust Log-LInear Model (PROLLIM) to parameterize the associations between traits and uses risk ratio (RR), a collapsible effect measure, to define the causality. MR-PROLLIM currently consists of three different method series, of which two are novel and named as random-effects and fixed-effects MR-PROLLIM, respectively. The third method series is a collection of classical outlier-robust MR algorithms, including the weighted median, weighted mode, _Q_ statistic-based outlier removal, and additive random-effects combination. These classical algorithms are adapted to fit the log-linear models. MR-PROLLIM also accounts for the form of the exposure. It currently supports continuous and binary exposures.  

MR-PROLLIM relies on maximum likelihood estimation (MLE) and requires **individual-level data**. For binary exposures, the data should be measured in one sample. For continuous exposures, the data can be measured in one sample or two independent samples.  

MR-PROLLIM is specially designed for **binary outcomes**. But if a continuous outcome can be properly dichotomized, MR-PROLLIM may also be a good choice. For example, use MR-PROLLIM to analyze the causal connection between log(BMI) and whether SBP is > 140 mmHg. The resultant RR may be a better effect measure than mean difference (MD) to convey the idea that BMI is a risk factor for high blood pressure. But note that dichotomizing continuous outcomes will generally lead to a power loss, thus reducing the chance of detecting a causal connection to some extent.  

***
### Installation
To install MR-PROLLIM, run `install.packages("remotes"); remotes::install_github("limintao-pku/MR-PROLLIM")` or `install.packages("devtools"); devtools::install_github("limintao-pku/MR-PROLLIM")`.  

Use `library(MRprollim)` to load the package.  

***
### Flowchart for using MR-PROLLIM
![Flowchart for MR-PROLLIM package2](https://user-images.githubusercontent.com/117837946/219939767-a84f0730-6626-4cc0-9df0-29dbbed8a191.png)
We recommend a two-step SNP selection procedure in MR-PROLLIM practice:  
1. First-step SNP selection: Obtain a group of candidate SNPs according to external GWAS summary data or using fast GWAS algorithms. These candidates are significant and nominally independent (e.g., LD _r_<sup>2</sup> < 0.05). The first-step _P_ threshold may be set loosely to include a few thousand candidate SNPs.

2. Second-step SNP selection: Select according to Wald _P_ values calculated based on individual-level data. The second-step _P_ threshold may be stricter and should keep the probability that one zero-effect SNP passes these two sequential tests at a low level. This probability can be estimated with `calcu_fpr` if the two tests are correlated. Otherwise, it can be simply calculated as `first-step threshold * second-step threshold`.

***
### Examples
MR-PROLLIM requires individual-level data as input. For examples in this section, we will generate artificial data using the following functions.   

	#Prepare some functions for generating data
	crt_MR_g<-function(n_snp,n_sample,p_minor){
	  #this function generates genotype data
	  p_minor<-rbind(p_minor)
	  out<-matrix(NA,nrow=n_sample,ncol=n_snp)
	  for(i in 1:n_snp){
	    x<-rbinom(n_sample,1,1-(1-p_minor[,i])^2)
	    y<-rbinom(n_sample,1,p_minor[,i]^2/(1-(1-p_minor[,i])^2))+1L
	    x[x==1]<-y[x==1]
	    out[,i]<-x
	  }
	  return(out)
	}
	
	get_cont_data<-function(){
	  #this function generates genotype and phenotype data for MR-PROLLIM. The exposure is continuous.
	  n<-50000
	  n_snp<-100
	  
	  c<-rnorm(n)
	  u10<-0.9*rnorm(n)+sqrt(1-0.9^2)*c
	  u20<-0.9*rnorm(n)+sqrt(1-0.9^2)*c
	  
	  if(T){
	    pg<-runif(n_snp,0.1,0.4)
	    k0<-runif(n_snp,-0.1,0.1)
	  }
	  #the control variable c can influence the minor allele frequencies
	  g<-crt_MR_g(n_snp,n,matrix(pg,nrow=n,ncol=n_snp,byrow=T)+
	                t(t(matrix(as.numeric(c>0),nrow=n,ncol=n_snp))*k0))
	  
	  g3<-g2<-g
	  colnames(g)<-paste0("rs",1:n_snp)
	  
	  #generate SNP-exposure effect
	  #install.packages("MASS")
	  if(T){
	    sk_2<-0.08^2
	    out_k<-MASS::mvrnorm(n_snp,c(0,0),matrix(c(sk_2*1,sk_2*2*0.9,sk_2*2*0.9,sk_2*4),2))
	    k1<-out_k[,1]
	    k2<-out_k[,2]
	  }
	  
	  #see our paper for what these parameters mean
	  b1<-0.3
	  p1<-0.5
	  p2<-0.5
	  u1<-1
	  s1_2<-0.06^2
	  rho<-0.9
	  u2<-0
	  
	  #generate pleiotropic effects
	  for(j in 1:n_snp){
	    q1<-rbinom(1,1,p1)
	    q2<-rbinom(1,1,p2)
	    out_h<-q1*(MASS::mvrnorm(1,c(u2,2*u2),matrix(c(s1_2,2*rho*s1_2,2*rho*s1_2,4*s1_2),2))+
	                    c(k1[j],k2[j])*u1*q2)
	    
	    g2[which(g[,j]==1),j]<-k1[j]
	    g2[which(g[,j]==2),j]<-k2[j]
	    
	    g3[which(g[,j]==1),j]<-out_h[1]
	    g3[which(g[,j]==2),j]<-out_h[2]
	  }
	  
	  x<-g2%*%rep(1,n_snp)+0.2*c+u10

	  #The log-linear model has an innate limitation. It cannot guarantee the probabilities
	  #to be <= 1. We force these abnormal probabilities to be 1 in this function. As MR-PROLLIM
	  #focuses on individual SNPs. The log-linear model should be an appropriate approximation
	  #if there are not too many such abnormal probabilities.
	  if(T){
	    py<-b1*x+g3%*%rep(1,n_snp)+0.2*c+0.3*u20
	    py<-exp(py-mean(py)-2.3)
	    print(quantile(py,c(0.50,0.99,0.999,0.9999,1)))
	    py[py>=1]<-1
	    y<-rbinom(n,1,py)
	    print(mean(y))
	  }
	  
	  #add NAs to the SNP matrix
	  g[sample(1:length(g),round(length(g)*0.05))]<-NA
	  
	  return(list(x=x,y=y,g=g,c=c))
	}
	
	get_bi_data<-function(){
	  #this function generates genotype and phenotype data for MR-PROLLIM. The exposure is binary.
	  n<-50000
	  n_snp<-100
	  
	  c<-rnorm(n)
	  u10<-0.9*rnorm(n)+sqrt(1-0.9^2)*c
	  u20<-0.9*rnorm(n)+sqrt(1-0.9^2)*c

	  pg<-runif(n_snp,0.1,0.4)
	  k0<-runif(n_snp,-0.1,0.1)
	  g<-crt_MR_g(n_snp,n,matrix(pg,nrow=n,ncol=n_snp,byrow=T)+
	                t(t(matrix(as.numeric(c>0),nrow=n,ncol=n_snp))*k0))
	  
	  g3<-g2<-g
	  colnames(g)<-paste0("rs",1:n_snp)
	  
	  if(T){
	    sk_2<-0.15^2
	    out_k<-MASS::mvrnorm(n_snp,c(0,0),matrix(c(sk_2*1,sk_2*2*0.9,sk_2*2*0.9,sk_2*4),2))
	    k1<-out_k[,1]
	    k2<-out_k[,2]
	  }
	  
	  b1<-0.3
	  p1<-0.5
	  p2<-0.5
	  u1<-1
	  s1_2<-0.15^2
	  rho<-0.9
	  u2<-0
	  
	  for(j in 1:n_snp){
	    q1<-rbinom(1,1,p1)
	    q2<-rbinom(1,1,p2)
	    out_h<-q1*(MASS::mvrnorm(1,c(u2,2*u2),matrix(c(s1_2,2*rho*s1_2,2*rho*s1_2,4*s1_2),2))+
	                 c(k1[j],k2[j])*u1*q2)
	    
	    g2[which(g[,j]==1),j]<-k1[j]
	    g2[which(g[,j]==2),j]<-k2[j]
	    
	    g3[which(g[,j]==1),j]<-out_h[1]
	    g3[which(g[,j]==2),j]<-out_h[2]
	  }
	  
	  if(T){
	    px<-g2%*%rep(1,n_snp)+0.1*c+0.3*u10
	    px<-exp(px-mean(px)-2.3)
	    print(quantile(px,c(0.50,0.99,0.999,0.9999,1)))
	    px[px>=1]<-1
	    x<-rbinom(n,1,px)
	    print(mean(x))
	  }

	  if(T){
	    py<-b1*x+g3%*%rep(1,n_snp)+0.2*c+0.3*u20
	    py<-exp(py-mean(py)-2.3)
	    print(quantile(py,c(0.50,0.99,0.999,0.9999,1)))
	    py[py>=1]<-1
	    y<-rbinom(n,1,py)
	    print(mean(y))
	  }
	  
	  g[sample(1:length(g),round(length(g)*0.05))]<-NA
	  
	  return(list(x=x,y=y,g=g,c=c))
	}
***
We will start with an example where the exposure is continuous and all data are measured in one sample.  
	
	#The parallel package relies on L'Ecuyer-CMRG random number generator (RNG) to get reproducible results.
	#MR-PROLLIM has been modified to produce reproducible results with other kinds, such as Mersenne-Twister.
	set.seed(100,kind="L'Ecuyer-CMRG")

	#The true effect (log RR) is 0.3
	dat<-get_cont_data()

	#To see how many logical cores are available
	parallel::detectCores()

	#The following code will implement the random-effects MR-PROLLIM algorithm.
	#On Windows, set parallel_trace = T will open the CMD to print tracking messages. It relies on PowerShell.
	#Please ensure that PowerShell has been installed if you are using Windows. You may also set parallel_trace = F to disable these prints.
	#On Linux or Mac, tracking messages are printed to the console.
	#Two cores will be used for parallel computation. You may increase the number of cores to accelerate the procedure. 
	#Please keep an eye on the memory usage.
	#The global_search procedure may take several minutes. We set genoud_control$pop.size = 100 to shorten the running time.
	#If you are conducting a formal analysis. We do not recommend to lower genoud_control$pop.size.
	#The Wald P threshold is set to 1e-5 for simplicity.
	fit_p3<-est_proc_cont(x=dat$x,y=dat$y,g=dat$g,c=list(cbind(dat$c)),c_inherit=T,dt=T,mc.cores=2,parallel_trace=T,
	                      est_type="p3",p_snp=1e-5,
	                      twosample_data=NULL,
	                      control_p3=list(n_snp_limit=50),
	                      control_global_search=list(global_search=T,genoud_control=list(pop.size=100)))
	
	#Get the result summaries
	summary.mrp(fit_p3,sd(dat$x))
	#Get the classification plots based on estimated posterior probabilities
	plot.mrp.p3(fit_p3,cluster_type=3,
	            control_plot1=list(xlim=c(-0.1,0.1),ylim=c(-0.4,0.4),yaxt="n"),
	            expr1=expression(axis(side=2,at=seq(-0.4,0.4,0.1),labels=format(seq(-0.4,0.4,0.1),digits=1))),
	            control_plot2=list(xlim=c(-0.2,0.2),ylim=c(-0.8,0.8),yaxt="n"),
	            expr2=expression(axis(side=2,at=seq(-0.8,0.8,0.2),labels=format(seq(-0.8,0.8,0.2),digits=1))),
	            control_legend=list(title_cex=1,t_y_adj=-1),
	            interactive=F)
	#If you have installed ggplot2 and plotly, you can try plot.mrp.p3(fit_p3,interactive=T) to produce interactive plots.

	#The following code will implement the MR-PROLLIM classical algorithms.
	fit_mmqr<-est_proc_cont(x=dat$x,y=dat$y,g=dat$g,c=list(cbind(dat$c)),c_inherit=T,dt=T,mc.cores=2,parallel_trace=T,
	                        est_type="me_mo_q_re",p_snp=5e-8,
	                        twosample_data=NULL,
	                        control_me_mo_q_re=NULL)
	summary.mrp(fit_mmqr,sd(dat$x))

	#The following code will implement the robust fixed-effects MR-PROLLIM algorithm (with first-stage simplification).
	#Data from fit_mmqr can be used to accelerate the procedure.
	fit_p2<-est_proc_cont(x=dat$x,y=dat$y,g=dat$g,c=list(cbind(dat$c)),c_inherit=T,dt=T,mc.cores=2,parallel_trace=T,
	                      est_type="p2",p_snp=5e-8,
	                      twosample_data=NULL,
	                      control_p12=list(stage1_simplification=T),
	                      data_nohp=fit_mmqr$data_me_mo_q_re)
	summary.mrp(fit_p2,sd(dat$x))
![tutorial_result1](https://user-images.githubusercontent.com/117837946/223087684-3503699b-e211-4a7d-891f-ddc16d8ebb4c.png)  
This screenshot shows the printed messages and result summaries of random-effects MR-PROLLIM (Procedure 3) with RStuido on Windows.  
  
Note that the `se_asy_norm` column contains asymptotic standard errors for transformed parameters. In this case with a continuous exposure, 0.661181837 is the standard error for atanh(r) but not r. We assume the estimator of atanh(r) approximately follows a normal distribution.  
  
If abnormal conditions are detected, `$message` here should contain diagnostic messages, see **Deal with abnormal cases** below.  
  
In addition, MR-PROLLIM estimates p0 using SNPs that satisfy `p_snp`. If `p_snp` is set to a low value, zero-effect SNPs can hardly be included. Therefore, the estimate of p0 is generally accompanied by a relatively large sampling error, unless there are enough zero-effect SNPs. MR-PROLLIM with `control_p3$nome=F` needs to obtain posterior samples for SNPs that satisfy `p_snp`. The value of p0_hat should have little influence in this case.  
  
![tutorial_plot1](https://user-images.githubusercontent.com/117837946/223087900-cb5f88fb-20c8-4b69-898e-39badeeb0ecc.png)  
Above are the classification plots for random-effects MR-PROLLIM. See our paper for more details about these figures.  
  
![tutorial_plot2](https://user-images.githubusercontent.com/117837946/223088001-52d35559-6940-456c-951e-4e814d90d9d4.png)  
Above are the interactive versions of the classification plots. They may help users quickly locate which SNPs are highly likely to have pleiotropic effects or which SNPs are relatively ambiguous.  
  
Users may also draw their own classification plots with the data returned by `plot.mrp.p3(fit_p3,obj_name="plot_data")`, which will create an R object named "plot_data" in the global environment.  
  
See results of MR-PROLLIM classical methods and fixed-effects MR-PROLLIM at [result_mmqr](https://user-images.githubusercontent.com/117837946/224207637-42c0e267-6f3d-4815-bf82-1f19539d16be.png) and [result_fe_MP](https://user-images.githubusercontent.com/117837946/224208161-42473608-f64f-47e1-ae14-712303a60b06.png), respectively.  
***
The next example corresponds to two-sample MR.  

	#generate two-sample data
	#The true effect (log RR) is 0.3
	set.seed(200,kind="L'Ecuyer-CMRG")
	if(T){
	  n<-70000
	  n_snp<-100
	  
	  c<-rnorm(n)
	  u10<-0.9*rnorm(n)+sqrt(1-0.9^2)*c
	  u20<-0.9*rnorm(n)+sqrt(1-0.9^2)*c
	  
	  if(T){
	    pg<-runif(n_snp,0.1,0.4)
	    k0<-runif(n_snp,-0.1,0.1)
	  }
	  g<-crt_MR_g(n_snp,n,matrix(pg,nrow=n,ncol=n_snp,byrow=T)+
	                t(t(matrix(as.numeric(c>0),nrow=n,ncol=n_snp))*k0))
	  
	  g3<-g2<-g
	  colnames(g)<-paste0("rs",1:n_snp)
	  
	  if(T){
	    sk_2<-0.08^2
	    out_k<-MASS::mvrnorm(n_snp,c(0,0),matrix(c(sk_2*1,sk_2*2*0.9,sk_2*2*0.9,sk_2*4),2))
	    k1<-out_k[,1]
	    k2<-out_k[,2]
	  }
	  
	  b1<-0.3
	  p1<-0.5
	  p2<-0.5
	  u1<-1
	  s1_2<-0.06^2
	  rho<-0.9
	  u2<-0
	  
	  for(j in 1:n_snp){
	    q1<-rbinom(1,1,p1)
	    q2<-rbinom(1,1,p2)
	    out_h<-q1*(MASS::mvrnorm(1,c(u2,2*u2),matrix(c(s1_2,2*rho*s1_2,2*rho*s1_2,4*s1_2),2))+
	                 c(k1[j],k2[j])*u1*q2)
	    
	    g2[which(g[,j]==1),j]<-k1[j]
	    g2[which(g[,j]==2),j]<-k2[j]
	    
	    g3[which(g[,j]==1),j]<-out_h[1]
	    g3[which(g[,j]==2),j]<-out_h[2]
	  }
	  
	  x<-g2%*%rep(1,n_snp)+0.2*c+u10
	  
	  if(T){
	    py<-b1*x+g3%*%rep(1,n_snp)+0.2*c+0.3*u20
	    py<-exp(py-mean(py)-2.3)
	    print(quantile(py,c(0.50,0.99,0.999,0.9999,1)))
	    py[py>=1]<-1
	    y<-rbinom(n,1,py)
	    print(mean(y))
	  }
	  
	  g[sample(1:length(g),round(length(g)*0.05))]<-NA
	}
	g0<-g
	x0<-x
	c0<-c

	if(T){
	  n<-30000
	  n_snp<-100
	  
	  c<-rnorm(n)
	  u10<-0.9*rnorm(n)+sqrt(1-0.9^2)*c
	  u20<-0.9*rnorm(n)+sqrt(1-0.9^2)*c
	  
	  if(F){
	    pg<-runif(n_snp,0.1,0.4)
	    k0<-runif(n_snp,-0.1,0.1)
	  }
	  g<-crt_MR_g(n_snp,n,matrix(pg,nrow=n,ncol=n_snp,byrow=T)+
	                t(t(matrix(as.numeric(c>0),nrow=n,ncol=n_snp))*k0))
	  
	  g3<-g2<-g
	  colnames(g)<-paste0("rs",1:n_snp)
	  
	  if(F){
	    sk_2<-0.08^2
	    out_k<-MASS::mvrnorm(n_snp,c(0,0),matrix(c(sk_2*1,sk_2*2*0.9,sk_2*2*0.9,sk_2*4),2))
	    k1<-out_k[,1]
	    k2<-out_k[,2]
	  }
	  
	  b1<-0.3
	  p1<-0.5
	  p2<-0.5
	  u1<-1
	  s1_2<-0.06^2
	  rho<-0.9
	  u2<-0
	  
	  for(j in 1:n_snp){
	    q1<-rbinom(1,1,p1)
	    q2<-rbinom(1,1,p2)
	    out_h<-q1*(MASS::mvrnorm(1,c(u2,2*u2),matrix(c(s1_2,2*rho*s1_2,2*rho*s1_2,4*s1_2),2))+
	                 c(k1[j],k2[j])*u1*q2)
	    
	    g2[which(g[,j]==1),j]<-k1[j]
	    g2[which(g[,j]==2),j]<-k2[j]
	    
	    g3[which(g[,j]==1),j]<-out_h[1]
	    g3[which(g[,j]==2),j]<-out_h[2]
	  }
	  
	  x<-g2%*%rep(1,n_snp)+0.2*c+u10
	  
	  if(T){
	    py<-b1*x+g3%*%rep(1,n_snp)+0.2*c+0.3*u20
	    py<-exp(py-mean(py)-2.3)
	    print(quantile(py,c(0.50,0.99,0.999,0.9999,1)))
	    py[py>=1]<-1
	    y<-rbinom(n,1,py)
	    print(mean(y))
	  }
	  
	  g[sample(1:length(g),round(length(g)*0.05))]<-NA
	}

	#MR-PROLLIM has a built-in model selection (degeneration) procedure. See more details in our paper.
	fit_p3<-est_proc_cont(x=x0,y=y,g=g,c=list(cbind(c)),c_inherit=T,dt=T,mc.cores=2,parallel_trace=T,
	                      est_type="p3",p_snp=1e-5,
	                      twosample_data=list(g=g0,c=list(cbind(c0))),
	                      control_p3=list(n_snp_limit=50),
	                      control_global_search=list(global_search=T,genoud_control=list(pop.size=100)))
	summary.mrp(fit_p3,sd(x0))
	plot.mrp.p3(fit_p3,interactive=F)

	fit_mmqr<-est_proc_cont(x=x0,y=y,g=g,c=list(cbind(c)),c_inherit=T,dt=T,mc.cores=2,parallel_trace=T,
	                        est_type="me_mo_q_re",p_snp=5e-8,
	                        twosample_data=list(g=g0,c=list(cbind(c0))),
	                        control_me_mo_q_re=NULL)
	summary.mrp(fit_mmqr,sd(x0))

	fit_p2<-est_proc_cont(x=x0,y=y,g=g,c=list(cbind(c)),c_inherit=T,dt=T,mc.cores=2,parallel_trace=T,
	                      est_type="p2",p_snp=5e-8,
	                      twosample_data=list(g=g0,c=list(cbind(c0))),
	                      control_p12=list(stage1_simplification=T),
	                      data_nohp=fit_mmqr$data_me_mo_q_re)
	summary.mrp(fit_p2,sd(x0))
***
The following is an example for binary exposures.  

	set.seed(300,kind="L'Ecuyer-CMRG")
	#The true effect (log RR) is 0.3
	dat<-get_bi_data()

	#snp_exp_check is by default set to T. This argument controls whether to check the SNP-exposure effects according to p_snp for other
	#estimating procedures (p1, p2, and me_mo_q_re). Note that random-effects MR-PROLLIM (p3) always calculates the SNP-exposure effects
	#unless data_p3_k, data_p3, or data_p3_opt is provided. We set snp_exp_check=F here for me_mo_q_re and p2 because data_p32data_me_mo_q_re
	#and data_p32data_p12 have already conducted the SNP selection. Setting snp_exp_check=F here avoids repeated tasks and saves a lot of time.
	dat_bi<-est_proc_bi(x=dat$x,y=dat$y,g=dat$g,c=list(cbind(dat$c)),c_inherit=T,dt=T,mc.cores=5,parallel_trace=T,
	                    est_type="p3",snp_exp_check=F,p_snp=1e-5,
	                    control_p3=list(n_snp_limit=50,inspect_data_p3=T))
	fit_p3<-est_proc_bi(x=dat$x,y=dat$y,g=dat$g,c=list(cbind(dat$c)),c_inherit=T,dt=T,mc.cores=2,parallel_trace=T,
	                    est_type="p3",snp_exp_check=F,p_snp=1e-5,
	                    control_p3=list(n_snp_limit=50),data_p3=dat_bi,
	                    control_global_search=list(global_search=T,genoud_control=list(pop.size=100)))
	summary.mrp(fit_p3,1)
	plot.mrp.p3(fit_p3,interactive=F)

	dat_bi2<-data_p32data_me_mo_q_re(data_p3=dat_bi,length_all=length(dat$x),p_cut=5e-8)
	fit_mmqr<-est_proc_bi(x=dat$x,y=dat$y,g=dat$g,c=list(cbind(dat$c)),c_inherit=T,dt=T,mc.cores=2,parallel_trace=T,
	                      est_type="me_mo_q_re",snp_exp_check=F,p_snp=5e-8,
	                      control_me_mo_q_re=NULL,data_me_mo_q_re=dat_bi2)
	summary.mrp(fit_mmqr,1)

	dat_bi3<-data_p32data_p12(data_p3=dat_bi,p_cut=5e-8)
	fit_p2<-est_proc_bi(x=dat$x,y=dat$y,g=dat$g,c=list(cbind(dat$c)),c_inherit=T,dt=T,mc.cores=2,parallel_trace=T,
	                    est_type="p2",snp_exp_check=F,p_snp=5e-8,
	                    control_p12=list(stage1_simplification=T),data_p12=dat_bi3)
	summary.mrp(fit_p2,1)
![tutorial_result2](https://user-images.githubusercontent.com/117837946/223088122-8aa1b398-b8e0-4b80-92a8-08112030148b.png)  
This screenshot shows the printed messages and result summaries of random-effects MR-PROLLIM (Procedure 3) with RStuido on Windows.  
  
Note that the `se_asy_norm` column contains asymptotic standard errors for transformed parameters. In this case with a binary exposure, 0.10463090 is the standard error for 1-exp(-b1) but not b1, and 0.31455009 is the standard error for atanh(r). We assume the estimators of 1-exp(-b1) and atanh(r) approximately follow normal distributions.  
***
The following example shows how to use the function `calcu_fpr`, which may help users decide the Wald _P_ threshold, especially when the first-step SNP selection is correlated with the second-step selection. There are several other recommendations about setting the threshold in **Supplementary Table 8** of our paper, though they may not be as important as controlling for the type I error.  

	set.seed(400,kind="L'Ecuyer-CMRG")
	n<-10000
	x<-rnorm(n)
	g<-crt_MR_g(1000,n,runif(1000,0.1,0.5))
	colnames(g)<-paste0("rs",1:1000)
	eff<-se<-NA
	#Suppose the first-step tests only use half of the sample.
	for(i in 1:1000){
	  fit<-lm(x[1:5000]~g[1:5000,i])
	  eff[i]<-coef(fit)[2]
	  se[i]<-sqrt(vcov(fit)[2,2])
	}

	#Users should ensure SNPs in summary_data and g have been aligned (i.e., coded in the same way) before using calcu_fpr.
	#The function will recode 2 SNPs because the genotypes that correspond to two copies of the major allele seem to be coded with 2.
	#The function will automatically remove 3 SNPs because they do not satisfy n_min_limit.
	fit<-calcu_fpr(p1=1e-3,p2=c(1e-5,1e-6,1e-7),summary_data=data.frame(snp=paste0("rs",1:1000),eff=eff,se=se),
	               x=x,g=g,c=NULL,c_inherit=T,type="c",
	               n_min_limit=100,
	               mc.cores=5,parallel_trace=F,dt=T,cd=T,
	               cover=0.9999)
	fit$p_fpr
***
The following example shows how to use the function `get_sig_snp`, which may be useful if there are a large number of candidate SNPs before a formal MR analysis.

	set.seed(500,kind="L'Ecuyer-CMRG")
	n<-10000
	g<-crt_MR_g(1000,n,runif(1000,0.1,0.5))
	colnames(g)<-paste0("rs",1:1000)
	k<-rnorm(1000,0,0.1)
	k[sample(1:1000,800)]<-0
	u<-rnorm(n)
	c<-rnorm(n)

	px<-g%*%k+0.2*c+0.5*u
	px<-exp(px-mean(px)-2.6)
	print(quantile(px,c(0.50,0.99,0.999,0.9999,1)))
	px[px>=1]<-1
	x<-rbinom(n,1,px)
	print(mean(x))

	#Six SNPs will be recoded.
	#Five SNPs will be removed because they do not satisfy n_min_limit.
	fit<-get_sig_snp(x=x,g=g,c=list(cbind(c)),c_inherit=T,type="b",bi_type="log",
	                 p_cut=c(1e-5),cd_g_code=T,trinary_only=T,n_min_limit=100,
	                 mc.cores=5,parallel_trace=T,dt=T,nlm=T)
	summary(fit$p);hist(fit$p)
	fit$sig_snp[[1]]

***
### Notes
MR-PROLLIM relies on the `parallel` package to perform parallel computations. If you are using **RStudio server on Linux**, please use `top` on the terminal to check whether parallelization is correctly implemented. The %CPU of each of your processes is expected to be close to 100%. Otherwise, the parallel computation may be inefficient. One possible way to fix it is to reinstall R following the steps on the official website of R (not RStudio; see https://cloud.r-project.org/ or https://cran.r-project.org/src/base/R-4/).
  
Most MR-PROLLIM algorithms require random sampling. It is recommended to **set a random seed** (`set.seed`) before running `est_proc_cont`, `est_proc_bi` and `calcu_fpr`.  
  
MR-PROLLIM may require a relatively long time to obtain the results. We generally need to wait for **1-2 hours** when analyzing the UKB data (about 340 thousand individuals and several hundred final SNPs; about 12 control variables; implement all MR-PROLLIM algorithms) per trait pair on a Linux platform (20-32 logical cores and 4Gb RAM per core are available; Intel Xeon E5-2697A V4).  

***
### Deal with abnormal cases  
**Abnormal case 1**: MR-PROLLIM unexpectedly removes a large number of SNPs with 'NA_gradient' warnings.  
  
This may happen if some of the predicted probabilities of a log-linear regression are > 1, which is typically caused by inappropriate forms of control variables that are strongly associated with the exposure and/or outcome. There are several ways to avoid such cases (see **Supplementary Note, Section SN5** of our paper for more details):  
1. Remove unnecessary control variables. Variables that are strong but not likely to influence the validity of MR-PROLLIM (e.g., age) can be considered as unnecessary.  
2. Discretize continuous control variables.  
3. Change the forms of continuous control variables. For example, log(age) may be a more appropriate control variable than age for log-linear models.  
4. Modify the extreme values of control variables.  
  
  
**Abnormal case 2**: summary.mrp says that s1_hat may be too small.  
  
If s1 = 0, the causal parameter is unidentifiable. In this case, we recommend users fit the Egger or intercept model.  
To refit the data with an alternative random-effects MR-PROLLIM model, users can use the `data_remp2data_p3_opt` function to transform fit_p3 to data_p3_opt and input data_p3_opt to the main estimating function of MR-PROLLIM.  
1. Let MR-PROLLIM automatically decide which model to use: `control_p3 = list(p1_sp=1, p2_sp=0, r_sp=NULL, model_u2=T, Egger="auto")`  
2. Fit the Egger model: `control_p3 = list(p1_sp=1, p2_sp=0, r_sp=NULL, model_u2=T, Egger=T)`  
3. Fit the intercept model: `control_p3 = list(p1_sp=1, p2_sp=0, r_sp=NULL, model_u2=T, Egger=F)`  
  
  
**Abnormal case 3**: summary.mrp says that a large p1_hat*p2_hat is detected.  
  
A large p1_hat*p2_hat means a large information loss for the causal inference. Users are recommended to judge whether the current model is appropriate. See **Supplementary Note, Section SN8** for more details.  
1. The heterogeneity _P_ can be derived from Procedure 'me_mo_q_re' with the same final SNPs. The results are stored in `fit_mmqr$heterogeneity_test`.    
2. Fit the reduced model: `control_p3 = list(p1_sp=NULL, p2_sp=1, r_sp=NULL, model_u2=T)`  
3. Fit the zero-correlation model: `control_p3 = list(p1_sp=NULL, p2_sp=0, r_sp=NULL, model_u2=T)`  
  
  
**Abnormal case 4**: MR-PROLLIM outputs positive infinities as point and/or interval estimates.  
  
This may happen in double log-linear models when the exposure effect is strong and positive, and the information is relatively lacking for a precise causal inference (or there are substantial deviations from the model assumptions). Users may code the binary exposure inversely (i.e., change the reference level) and manually transform the final results backward to avoid positive infinities. See **Supplementary Note, Section SN11** for more details.  
1. This function will transform b1 backward: `rev_b1<-function(b1_est,lower,upper){c(b1_est=-b1_est,lower=-upper,upper=-lower)}`  
2. Note that if the recoded version also outputs infinities, the transformed RR will be zero. For example, if b1 = -0.51 (-1.62, Inf), the transformed RR will be 1.67 (0.00, 5.05).  
  
  
**Abnormal case 5**: MR-PROLLIM assuming double log-linear models outputs an extremely large estimate of b1.  
  
Random-effects MR-PROLLIM by default carries out an optimization on b1 but not 1-exp(-b1). If the global optimum of 1-exp(-b1) is > 1, an extremely large estimate of b1 (e.g., > 10) may be produced. Users are recommended to set `control_p3$t_b1 = T` to obtain more precise _P_ values, but the resultant b1_hat will become infinity.  
  
  
**Abnormal case 6**: There are no suitable SNPs for fixed-effects MR-PROLLIM or fixed-effects MR-PROLLIM (with first-stage simplification) seems to use pleiotropic SNPs as valid IVs.  
  
Fixed-effects MR-PROLLIM may sometimes terminate prematurely due to insufficient suitable SNPs. We have set a relatively lax selection procedure for suitable SNPs (`suit_p_cut=0.1` and `suit_adj_m="fdr"` in `control_p12` of `est_proc_cont`; `k1_td_p=0.1` and `k1_td_adj_m="fdr"` in `control_p12` of `est_proc_bi`; other parameters controlling the selection procedures can be viewed in the help files of `est_proc_cont` and `est_proc_bi`) as the default. If there is still a lack of suitable SNPs after reasonable adjustments, users may turn to other methods or fill the blank with the classical weighted median estimate output by MR-PROLLIM.  
   
To double check the SNPs used to construct the first-stage fixed-effects MR-PROLLIM estimator under the assumption of no horizontal pleiotropy (HP), the following data may be helpful:  
1. Suitable SNP names and results of direct HP tests are stored in `fit_p2$d_hp_test[1:2]`. _P_ values for pleiotropic effects can be calculated as `pnorm(-abs(fit_p2$d_hp_test$eff[2,]/fit_p2$d_hp_test$se[2,]))*2`.  
2. SNPs judged by MR-PROLLIM to be without HP and estimates under the assumption of no HP can be found in `fit_p2$fs_no_hp[1:2]`.  
3. SNPs finally used to construct the first-stage estimator can be found in `fit_p2$IVW_suit`. These SNPs may be less than that in `fit_p2$fs_no_hp[1:2]` because of outlier removal procedures.  
  
If some of these SNPs seem to be bias-introducing, users may directly remove them before running MR-PROLLIM. The following alternative treatments may also be helpful:  
1. Apply stricter criteria to the removal of likely pleiotropic SNPs. For example, increase `control_p12$p2_hp_p` in `est_proc_cont` or `control_p12$p2_cut/p2_cut2` in `est_proc_bi` to 0.1 (default is 0.05).  
2. Disable the outlier removal procedure (i.e., set `control_p12$outlier_detect = F`), if there are only several suitable SNPs and heterogeneity is detected among them (in case the procedure removes the "right" SNPs and keeps the "wrong" SNPs).  
3. Turn to MR-PROLLIM without the first-stage simplification (i.e., set `control_p12$stage1_simplification = F`).  
  
***
### Contact us
Please contact us via email at mintaoli_pku@163.com for queries, bug reports, or suggestions about this package.  
Contact the first author (Mintao Li) at limintao@pku.edu.cn.  
Contact the corresponding author at jzjia@pku.edu.cn (Professor Jinzhu Jia) or huang.tao@pku.edu.cn (Professor Tao Huang).