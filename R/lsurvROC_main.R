
lsurvROC_main <- function(dat.long, dat.short, time.window,
                     cutoff.type.basis, sens.type.basis,
                     covariate1, covariate2, tau, nResap = 200, nknot = NULL,    
                     restore.threshold = FALSE, s0= NULL){                             

  n <-  nrow(dat.short)

  resap.weight.mat <- matrix(rexp(n*nResap, 1), nrow =n, ncol = nResap) #generate weight matrix for pertubation
  #fit models 
  res <- lsurvROC_tmp(1, dat.long, dat.short, time.window, 
                      cutoff.type.basis, sens.type.basis, 
                      covariate1,covariate2, tau, nknot,                       
                      restore.threshold = restore.threshold, 
                      s0)                  

  
  #perturbation
  resap.res <- apply(resap.weight.mat, 2, lsurvROC_tmp, dat.long, dat.short, 
                     time.window, cutoff.type.basis, sens.type.basis, covariate1,
                     covariate2, tau, nknot,                                 
                     restore.threshold = restore.threshold,
                     s0)                 

  
  return(list(model.results = res, resap.results = resap.res))
}

