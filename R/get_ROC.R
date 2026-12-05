
get_ROC <- function(model, method = "both", cutoff.type.basis = NULL, sens.type.basis = NULL, my.newdat, tau, tol = 1e3){
  #function to get monotoned ROC curve

  restore.threshold <- method %in% c("threshold", "both")                  
  if(restore.threshold != isTRUE(model$threshold.restored)){              
    stop("This method requires a different threshold fitting procedure; refit with the requested monotone.method.")  
  }                                                                       

  
  
  if (nrow(my.newdat) > 1) {
    res_list <- lapply(seq_len(nrow(my.newdat)), function(i) {
      get_ROC(
        model = model,
        method = method,
        cutoff.type.basis = cutoff.type.basis,
        sens.type.basis = sens.type.basis,
        my.newdat = my.newdat[i, , drop = FALSE],
        tau = tau,
        tol = tol
      )
    })
    
    return(list(
      ROC       = lapply(res_list, `[[`, "ROC"),
      AUC       = sapply(res_list, `[[`, "AUC"),
      threshold = lapply(res_list, `[[`, "threshold")
    ))
  }
  
  #get original value for threshold & sensitivity
  predicted.cutoff <- pred_spec(model$cutoff.model$model, my.newdat, cutoff.type.basis)
  predicted.sens <- unlist(lapply(model$sensitivity.model, 
                                  function(x){pred_sens(x$model, my.newdat, sens.type.basis)}))
  #only keep converged results
  model_sens_clean <- unlist(lapply(model$sensitivity.model, function(y){ 
    x = y$model
    isTRUE(x$converged) && all(is.finite(x$coefficients)) && all(abs(x$coefficients) < tol)     
  }))
  
  origin.res <- data.frame(tau = tau, FalsePos = 1 - tau, pred.sens = predicted.sens) %>%
    filter(model_sens_clean == TRUE) %>% 
    arrange(FalsePos)
  
  if(is.na(method)){#original results
    orig.roc <- data.frame(FalsePos = origin.res$FalsePos, 
                           TruePos = origin.res$pred.sens) %>%
      add_row(FalsePos = c(0,1), TruePos = c(0, 1)) %>%
      arrange(FalsePos)
    
    auc.val <- get_AUC(orig.roc$FalsePos, orig.roc$TruePos)
    thres.out <- data.frame(tau = tau, threshold = as.vector(predicted.cutoff))
    
    return(list(ROC = orig.roc, AUC = auc.val, threshold = thres.out))
    
  }
  
  
  if(method == "sensitivity"){#only monotone sensitivity

    mono.roc <- monotone_value(x = origin.res$FalsePos,                      
                              y.origin = origin.res$pred.sens, ROC = TRUE,  
                              xout = sort(unique(c(0, origin.res$FalsePos, 1))))  
    auc.val <- get_AUC(mono.roc$x,
                       mono.roc$y.mono)
    colnames(mono.roc) <- c("FalsePos", "TruePos")
    thres.out <- data.frame(tau = tau, threshold = as.vector(predicted.cutoff))  

    
    rownames(mono.roc) = 1:nrow(mono.roc)
    rownames(thres.out) = 1:nrow(thres.out)
    return(list(ROC = mono.roc, AUC = auc.val, threshold = thres.out))
  }else if(method == "threshold"){#only monotone threshold
    mono.threshold <- monotone_value(x = tau,                               
                                     y.origin = predicted.cutoff,           
                                     ROC = FALSE, xout = tau)               

    colnames(mono.threshold) <- c("tau", "threshold")

    roc.out <- origin.res %>%                                               
      dplyr::select(FalsePos, pred.sens) %>% rename(TruePos = pred.sens) %>%  
      dplyr::add_row(FalsePos = 0, TruePos = 0) %>%                         
      dplyr::add_row(FalsePos = 1, TruePos = 1) %>%                         
      arrange(FalsePos)                                                     

      
    auc.val <- get_AUC(roc.out$FalsePos, roc.out$TruePos)
    rownames(roc.out) = 1:nrow(roc.out)
    rownames(mono.threshold) = 1:nrow(mono.threshold)
    return(list(ROC = roc.out, AUC = auc.val, threshold = mono.threshold))
    
  }else if(method == "both"){#monotone both
    #monotone threshold 
    mono.threshold <- monotone_value(x = tau, y.origin = predicted.cutoff, 
                                     ROC = FALSE, xout = tau)             
    mono.roc <- monotone_value(x = origin.res$FalsePos,                    
                              y.origin = origin.res$pred.sens, ROC = TRUE, 
                              xout = sort(unique(c(0, origin.res$FalsePos, 1))))  

    
    auc.val <- get_AUC(mono.roc$x, mono.roc$y.mono)
    thres.out <- mono.threshold                                            

    
    colnames(mono.roc) <- c("FalsePos", "TruePos")
    colnames(thres.out) <- c("tau", "threshold")
    rownames(mono.roc) = 1:nrow(mono.roc)
    rownames(thres.out) = 1:nrow(thres.out)
    return(list(ROC = mono.roc, AUC = auc.val, threshold = thres.out))
  }
  
}

