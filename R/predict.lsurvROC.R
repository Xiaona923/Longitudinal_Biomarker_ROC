#' @title Predict method for lsurvROC objects
#' @description Predict with newdata for lsurvROC class.
#' @param object a lsurvROC object.
#' @param newdata a data.frame for prediction.
#' @param method character string specifying the monotone method
#' @method predict lsurvROC
#' @export
predict.lsurvROC <- function(object, newdata, method = "both", ...){
  model_results <- object
  cutoff.type.basis <- object$param$cutoff.type.basis
  sens.type.basis <- object$param$sens.type.basis
  tol = object$param$tol
  tau = object$param$taus
    
  my.ROC <- get_ROC(model = model_results$model$model.results,
                    method = method,
                    cutoff.type.basis = cutoff.type.basis,
                    sens.type.basis = sens.type.basis,
                    my.newdat = newdata,
                    tau = tau, 
                    tol = tol)
  rownames(my.ROC$ROC) <- NULL
  
  #get perturbed ROC curves
  ROC.resap <- lapply(model_results$model$resap.results, 
                      function(x){get_ROC(x,
                                          method = method,
                                          cutoff.type.basis = cutoff.type.basis,
                                          sens.type.basis = sens.type.basis,
                                          my.newdat = newdata, 
#                                          tau = tau)})
                                          tau = tau, tol = tol)})  ##edit: use the same tolerance for original and perturbed ROC estimation
  if(nrow(newdata) > 1){
    AUC.resap = do.call(rbind, lapply(ROC.resap, "[[", "AUC"))
    AUC.sd = apply(AUC.resap, 2, sd)
  }else{
    AUC.resap = unlist(lapply(ROC.resap, "[", "AUC"))
    AUC.sd = sd(AUC.resap)
  }
  
  output <- list(model = model_results,
                 ROC = list(ROC = my.ROC$ROC, ROC.resap = ROC.resap),
                 AUC = list(AUC = my.ROC$AUC, sd = AUC.sd, AUC.resap = AUC.resap),
                 threshold = my.ROC$threshold,
                 param = list(
                              cutoff.type.basis = cutoff.type.basis,
                              sens.type.basis = sens.type.basis, 
                              monotone.method = method))
  
  
}
