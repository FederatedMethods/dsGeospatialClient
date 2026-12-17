#' Fit Grouped Generalised Linear Models Across DataSHIELD Studies
#'
#' @description
#' Fits separate generalised linear models (GLMs) for each level of a
#' specified grouping variable across one or more DataSHIELD studies,
#' without transferring individual-level data to the client.
#'
#' @details
#' This function extends the DataSHIELD generalised linear modelling
#' approach to perform group-specific regression analysis.
#'
#' The server-side function \code{groupglmDS1()} performs initial model
#' validation and disclosure checks separately for each group.
#' The server-side function \code{groupglmDS2()} calculates group-specific
#' score vectors, information matrices and deviance values at each
#' iteration.
#'
#' Model parameters are estimated using an iterative reweighted least
#' squares (IRLS) approach. Score vectors and information matrices are
#' combined across participating studies separately for each group.
#'
#' Groups do not need to be present in all studies. Each group is fitted
#' using the studies in which that group is available. Coefficient names
#' must be consistent across contributing studies within each group.
#'
#' Unlike mixed-effects models, this function fits independent regression
#' models for each group without sharing regression parameters across
#' groups or applying partial pooling.
#'
#' Disclosure checks are performed during model initialisation and
#' subsequent iterations. If a potential disclosure risk is identified
#' in any contributing study for any group, model fitting is terminated.
#'
#' Groups that do not converge within the specified maximum number of
#' iterations generate a warning and their model results are omitted.
#'
#' @param formula A character string or formula object specifying the
#'   regression model, in the form \code{response ~ predictors}.
#' @param data Character string specifying the name of the data frame
#'   available on the server side. This argument is required.
#' @param family Character string specifying the GLM family, such as
#'   \code{"gaussian"}, \code{"binomial"} or \code{"poisson"}.
#' @param offset Character string specifying the name of an optional
#'   offset variable. Default is \code{NULL}.
#' @param weights Character string specifying the name of an optional
#'   regression weights variable. Default is \code{NULL}.
#' @param checks Logical. If \code{TRUE}, performs additional checks on
#'   the variables included in the model. Default is \code{FALSE}.
#' @param maxit Integer specifying the maximum number of model fitting
#'   iterations. Default is 20.
#' @param CI Numeric value specifying the confidence level for regression
#'   coefficients. Default is 0.95.
#' @param viewIter Logical. If \code{TRUE}, displays intermediate model
#'   fitting information for each group. Default is \code{FALSE}.
#' @param viewVarCov Logical. If \code{TRUE}, includes the variance-
#'   covariance matrix calculated during model fitting in the results.
#'   Default is \code{FALSE}.
#' @param viewCor Logical. If \code{TRUE}, includes the correlation
#'   matrix of the estimated coefficients. Default is \code{FALSE}.
#' @param datasources A list of \code{DSConnection} objects representing
#'   the connected DataSHIELD studies. If \code{NULL}, connections are
#'   obtained using \code{datashield.connections_find()}.
#' @param index Character string specifying the name of the grouping
#'   column in \code{data}. A separate GLM is fitted for each group.
#'
#' @return
#' A named list containing model results for each successfully fitted
#' group. Each group contains the following components:
#' \describe{
#'   \item{Nvalid}{Number of valid observations.}
#'   \item{Nmissing}{Number of missing observations.}
#'   \item{Ntotal}{Total number of observations.}
#'   \item{disclosure.risk}{Disclosure risk indicators by study.}
#'   \item{errorMessage}{Error messages returned by contributing studies.}
#'   \item{nsubs}{Number of observations used in model fitting.}
#'   \item{iter}{Total number of fitting iterations performed.}
#'   \item{family}{GLM family used for model fitting.}
#'   \item{formula}{Regression model formula.}
#'   \item{coefficients}{Matrix containing regression estimates,
#'     standard errors, z-values, p-values and confidence intervals.}
#'   \item{dev}{Model deviance.}
#'   \item{df}{Residual degrees of freedom.}
#'   \item{VarCovMatrix}{Variance-covariance matrix, returned when
#'     \code{viewVarCov = TRUE}.}
#'   \item{CorrMatrix}{Coefficient correlation matrix, returned when
#'     \code{viewCor = TRUE}.}
#'   \item{output.information}{Additional information about the output.}
#' }
#'
#' For binomial models, the coefficient table additionally includes
#' transformed estimates and confidence intervals on the probability
#' scale for the intercept and the odds ratio scale for subsequent
#' coefficients, assuming a logit link and an intercept model.
#'
#' For Poisson models, exponentiated estimates and their confidence
#' intervals are additionally returned.
#'
#' If disclosure checks fail, a list containing disclosure indicators
#' and/or model termination messages is returned instead of the fitted
#' models.
#'
#' @examples
#' \dontrun{
#' # Establish a DataSHIELD connection
#' library(DSOpal)
#' library(dsGeospatialClient)
#'
#' builder <- DSI::newDSLoginBuilder()
#'
#' builder$append(
#'   server = "study1",
#'   url = "http://localhost:8880",
#'   user = "administrator",
#'   password = "password",
#'   table = "UPRN.greenspace_distance_metrics",
#'   profile = "grove"
#' )
#'
#' logindata <- builder$build()
#'
#' conns <- DSI::datashield.login(
#'   logins = logindata,
#'   assign = TRUE,
#'   symbol = "D"
#' )
#'
#' # Fit a separate logistic regression model for each LSOA
#' result <- ds.groupglm(
#'   formula = has_asthma ~ distance_local_greenspace,
#'   data = "D",
#'   family = "binomial",
#'   index = "lsoa11cd",
#'   datasources = conns
#' )
#'
#' # View the available LSOA groups
#' names(result)
#'
#' # View model results for the first LSOA
#' result[[1]]
#'
#' # Extract regression coefficients for the first LSOA
#' result[[1]]$coefficients
#'
#' # Extract regression coefficients across all LSOAs
#' coefficients <- lapply(result, function(x) x$coefficients)
#'
#' # Disconnect from the DataSHIELD server
#' DSI::datashield.logout(conns)
#' }
#'
#' @seealso \code{\link[DSI]{datashield.aggregate}}
#'
#' @export
ds.groupglm <- function(formula=NULL, data=NULL, family=NULL, offset=NULL, weights=NULL, checks=FALSE, maxit=20, CI=0.95,
                        viewIter=FALSE, viewVarCov=FALSE, viewCor=FALSE, datasources=NULL, index=NULL){
  
  # look for DS connections
  if(is.null(datasources)){
    datasources <- datashield.connections_find()
  }
  
  # ensure datasources is a list of DSConnection-class
  if(!(is.list(datasources) && all(unlist(lapply(datasources, function(d) {methods::is(d,"DSConnection")}))))){
    stop("The 'datasources' were expected to be a list of DSConnection-class objects", call.=FALSE)
  }
  
  # verify that 'formula' was set
  if(is.null(formula)){
    stop(" Please provide a valid regression formula!", call.=FALSE)
  }
  
  # check if user gave offset or weights directly in formula, if so the argument 'offset' or 'weights'
  # to provide name of offset or weights variable
  if(sum(as.numeric(grepl('offset', formula, ignore.case=TRUE)))>0 ||
     sum(as.numeric(grepl('weights', formula, ignore.case=TRUE)))>0){
    message("\n\n WARNING: you may have specified an offset or regression weights")
    message("\n as part of the model formula. In ds.glm (unlike the usual glm in R)")
    message("\n you must specify an offset or weights separately from the formula")
    message("\n using the offset or weights argument.\n\n")
  }
  
  formula <- stats::as.formula(formula)
  
  # check that 'family' was set
  if(is.null(family)){
    stop(" Please provide a valid 'family' argument!", call.=FALSE)
  }
  
  # if the argument 'data' is set, check that the data frame is defined (i.e. exists) on the server site
  if(!(is.null(data))){
    defined <- isDefined(datasources, data)
  }
  
  # beginning of optional checks - the process stops if any of these checks fails #
  if(checks){
    message(" -- Verifying the variables in the model")
    # call the function that checks the variables in the formula are defined (exist) on the server site and are not missing at complete
    glmChecks(formula, data, offset, weights, datasources)
  }else{
    #message("WARNING:'checks' is set to FALSE; variables in the model are not checked and error messages may not be intelligible!")
  }
  
  if (is.null(index) || !is.character(index) || length(index) != 1L)
    stop("Please provide a single grouping column name in 'index'", call. = FALSE)
  if (is.null(data))
    stop("'data' is required for grouped GLM fitting", call. = FALSE)
  
  # Original glmDS1 validation, now performed separately for each group.
  iteration.count <- 0
  numstudies <- length(datasources)
  cally1 <- call('groupglmDS1', formula, family, weights, offset, data, index)
  study.summary.0 <- DSI::datashield.aggregate(datasources, cally1)
  group.names <- sort(unique(unlist(lapply(study.summary.0, names))))
  if (!length(group.names)) stop("No groups returned by groupglmDS1")
  
  beta.vect.next <- vector("list", length(group.names))
  names(beta.vect.next) <- group.names
  coef.names.by.group <- vector("list", length(group.names))
  names(coef.names.by.group) <- group.names
  
  # Preserve the original first disclosure trap and error tables.
  for (g in group.names) {
    y.invalid <- NULL
    Xpar.invalid <- NULL
    w.invalid <- NULL
    o.invalid <- NULL
    glm.saturation.invalid <- NULL
    errorMessage <- NULL
    at.least.one.study.data.error <- 0
    coef.names <- NULL
    num.par.glm <- NULL
    
    # Groups may be absent from some servers. Only contributing servers
    # are checked; an invalid group on any contributing server stops fitting.
    participating <- which(vapply(study.summary.0,
                                  function(study) !is.null(study[[g]]), logical(1)))
    for (ss in participating) {
      group.result <- study.summary.0[[ss]][[g]]
      if (!isTRUE(group.result$valid) ||
          !identical(group.result$errorMessage, "No errors")) {
        at.least.one.study.data.error <- 1
      }
      if (!is.null(group.result$coef.names)) {
        if (is.null(coef.names)) {
          coef.names <- group.result$coef.names
          num.par.glm <- length(coef.names)
        } else if (!identical(coef.names, group.result$coef.names)) {
          at.least.one.study.data.error <- 1
        }
      }
      # groupglmDS1 may return only valid=FALSE and errorMessage.
      y.invalid <- c(y.invalid, if (is.null(group.result$y.invalid)) NA_real_ else group.result$y.invalid)
      Xpar.invalid <- rbind(Xpar.invalid,
                            if (is.null(group.result$Xpar.invalid)) NA_real_ else group.result$Xpar.invalid)
      w.invalid <- c(w.invalid, if (is.null(group.result$w.invalid)) NA_real_ else group.result$w.invalid)
      o.invalid <- c(o.invalid, if (is.null(group.result$o.invalid)) NA_real_ else group.result$o.invalid)
      glm.saturation.invalid <- c(glm.saturation.invalid,
                                  if (is.null(group.result$glm.saturation.invalid)) NA_real_ else group.result$glm.saturation.invalid)
      errorMessage <- c(errorMessage, group.result$errorMessage)
    }
    
    y.invalid <- as.matrix(y.invalid)
    sum.y.invalid <- sum(y.invalid, na.rm=TRUE)
    dimnames(y.invalid) <- list(names(datasources)[participating], "Y VECTOR")
    
    Xpar.invalid <- as.matrix(Xpar.invalid)
    sum.Xpar.invalid <- sum(Xpar.invalid, na.rm=TRUE)
    if (!is.null(coef.names) && ncol(Xpar.invalid) == length(coef.names)) {
      dimnames(Xpar.invalid) <- list(names(datasources)[participating], coef.names)
    } else {
      at.least.one.study.data.error <- 1
    }
    
    w.invalid <- as.matrix(w.invalid)
    sum.w.invalid <- sum(w.invalid, na.rm=TRUE)
    dimnames(w.invalid) <- list(names(datasources)[participating], "WEIGHT VECTOR")
    
    o.invalid <- as.matrix(o.invalid)
    sum.o.invalid <- sum(o.invalid, na.rm=TRUE)
    dimnames(o.invalid) <- list(names(datasources)[participating], "OFFSET VECTOR")
    
    glm.saturation.invalid <- as.matrix(glm.saturation.invalid)
    sum.glm.saturation.invalid <- sum(glm.saturation.invalid, na.rm=TRUE)
    dimnames(glm.saturation.invalid) <- list(names(datasources)[participating], "MODEL OVERPARAMETERIZED")
    
    errorMessage <- as.matrix(errorMessage)
    dimnames(errorMessage) <- list(names(datasources)[participating], "ERROR MESSAGES")
    
    output.blocked.information.1 <- "MODEL FITTING TERMINATED AT FIRST ITERATION:"
    output.blocked.information.2 <- "Any values of 1 in the following tables denote potential disclosure risks"
    output.blocked.information.3 <- "please review the invalid groups and contributing datasources."
    output.blocked.information.4 <- "Errors by study are as follows:"
    
    if (sum.y.invalid>0 || sum.Xpar.invalid>0 || sum.w.invalid>0 ||
        sum.o.invalid>0 || sum.glm.saturation.invalid>0 ||
        at.least.one.study.data.error==1) {
      message("\n\nMODEL FITTING TERMINATED AT FIRST ITERATION for group ", g,
              ":\nAny values of 1 in the following tables denote potential disclosure risks\n",
              "Errors by study are as follows:\n")
      message(y.invalid)
      message(Xpar.invalid)
      message(w.invalid)
      message(o.invalid)
      message(glm.saturation.invalid)
      message(errorMessage)
      return(list(output.blocked.information.1,
                  output.blocked.information.2,
                  output.blocked.information.3,
                  output.blocked.information.4,
                  group=g,
                  y.vector.error=y.invalid,
                  X.matrix.error=Xpar.invalid,
                  weight.vector.error=w.invalid,
                  offset.vector.error=o.invalid,
                  glm.overparameterized=glm.saturation.invalid,
                  errorMessage=errorMessage))
    }
    if (is.null(num.par.glm)) stop("Unable to initialise coefficients for group: ", g)
    coef.names.by.group[[g]] <- coef.names
    beta.vect.next[[g]] <- rep(0, num.par.glm)
  }
  
  # Original IRLS iteration, with group-specific state.
  dev.old <- stats::setNames(rep(9.99e+99, length(group.names)), group.names)
  converge.state <- stats::setNames(rep(FALSE, length(group.names)), group.names)
  epsilon <- 1.0e-08
  last.summary <- vector("list", length(group.names))
  names(last.summary) <- group.names
  
  while (!all(converge.state) && iteration.count < maxit) {
    iteration.count <- iteration.count + 1
    message("Iteration ", iteration.count, "...")
    beta.to.send <- paste(
      vapply(names(beta.vect.next), function(g) {
        paste0(g, ":", paste(beta.vect.next[[g]], collapse = ","))
      }, character(1)),
      collapse = ";"
    )
    
    # CHANGED: Pass character string instead of list
    cally2 <- call(
      "groupglmDS2", formula, family, beta.to.send,
      offset, weights, data, index
    )
    
    study.summary <- DSI::datashield.aggregate(datasources, cally2)
    
    for (g in group.names) {
      participating <- which(vapply(study.summary,
                                    function(study) !is.null(study[[g]]), logical(1)))
      group.summary <- lapply(study.summary[participating], function(study) study[[g]])
      .select <- function(l, field) lapply(l, function(obj) obj[[field]])
      
      disclosure.risk.total <- Reduce(f="+", .select(group.summary, 'disclosure.risk'))
      disclosure.risk <- NULL
      errorMessage2 <- NULL
      for (ss2 in seq_along(group.summary)) {
        disclosure.risk <- c(disclosure.risk, group.summary[[ss2]][[9]])
        errorMessage2 <- c(errorMessage2, group.summary[[ss2]][[10]])
      }
      disclosure.risk <- as.matrix(disclosure.risk)
      dimnames(disclosure.risk) <- list(names(datasources)[participating], "RISK OF DISCLOSURE")
      errorMessage2 <- as.matrix(errorMessage2)
      dimnames(errorMessage2) <- list(names(datasources)[participating], "ERROR MESSAGES")
      
      # Preserve the original glmDS2 backup disclosure trap.
      if (disclosure.risk.total>0) {
        message("Potential disclosure risk in y.vect, X.mat, w.vect or offset \n",
                "or model overparameterized in at least one study.\n",
                "In addition clientside function appears to have been modified\n",
                "to avoid traps in first serverside function.\n",
                "Score vectors and information matrices therefore destroyed in all invalid studies\n",
                "and model fitting terminated. This error is recorded in the log file but\n",
                "please report it to the DataSHIELD team as we need to understand how\n",
                "the controlled shutdown traps in glmDS1 have been circumvented\n\n")
        output.blocked.information.1 <- "Potential disclosure risk in y.vect, X.mat, w.vect or offset"
        output.blocked.information.2 <- "or model overparameterized in at least one study."
        output.blocked.information.3 <- "In addition clientside function appears to have been modified"
        output.blocked.information.4 <- "to avoid disclosure traps in first serverside function."
        output.blocked.information.5 <- "Score vectors and information matrices therefore destroyed in all invalid studies"
        output.blocked.information.6 <- "and model fitting terminated. This error is recorded in the log file but"
        output.blocked.information.7 <- "please also report it to the DataSHIELD team as we need to understand how"
        output.blocked.information.8 <- "the controlled shutdown traps in glmDS1 have been circumvented."
        return(list(output.blocked.information.1,
                    output.blocked.information.2,
                    output.blocked.information.3,
                    output.blocked.information.4,
                    output.blocked.information.5,
                    output.blocked.information.6,
                    output.blocked.information.7,
                    output.blocked.information.8))
      }
      
      info.matrix.total <- Reduce(f="+", .select(group.summary, 'info.matrix'))
      score.vect.total <- Reduce(f="+", .select(group.summary, 'score.vect'))
      dev.total <- Reduce(f="+", .select(group.summary, 'dev'))
      Nvalid.total <- Reduce(f="+", .select(group.summary, 'Nvalid'))
      Nmissing.total <- Reduce(f="+", .select(group.summary, 'Nmissing'))
      Ntotal.total <- Reduce(f="+", .select(group.summary, 'Ntotal'))
      message("CURRENT DEVIANCE [", g, "]:      ", dev.total)
      
      if (iteration.count==1) {
        nsubs.total <- Reduce(f="+", .select(group.summary, 'numsubs'))
        family.value <- group.summary[[1]]$family
        f <- if (is.list(family.value) && "family" %in% names(family.value)) family.value$family else family.value
      } else {
        nsubs.total <- last.summary[[g]]$nsubs
        f <- last.summary[[g]]$family
      }
      
      variance.covariance.matrix.total <- solve(info.matrix.total)
      beta.update.vect <- variance.covariance.matrix.total %*% score.vect.total
      if (iteration.count==1) {
        beta.vect.next[[g]] <- rep(0, length(beta.update.vect))
      }
      beta.vect.next[[g]] <- beta.vect.next[[g]] + as.vector(beta.update.vect)
      sqrt.diagonal <- sqrt(1/diag(variance.covariance.matrix.total))
      correlation <- rep(sqrt.diagonal, dim(variance.covariance.matrix.total)[1]) *
        variance.covariance.matrix.total *
        rep(sqrt.diagonal, each=dim(variance.covariance.matrix.total)[1])
      
      converge.value <- abs(dev.total-dev.old[[g]])/(abs(dev.total)+0.1)
      if (converge.value<=epsilon) converge.state[[g]] <- TRUE
      if (converge.value>epsilon) dev.old[[g]] <- dev.total
      
      if (viewIter) {
        message("SUMMARY OF MODEL STATE after iteration ", iteration.count, " [", g, "]")
        message("Current deviance ", dev.total, " on ",
                (nsubs.total-length(beta.vect.next[[g]])), " degrees of freedom")
        message("Convergence criterion ", converge.state[[g]], " (", converge.value, ")")
        message("\nbeta: ", paste(as.vector(beta.vect.next[[g]]), collapse=" "))
        message("\nInformation matrix overall:")
        message(paste(utils::capture.output(info.matrix.total), collapse="\n"))
        message("\nScore vector overall:")
        message(paste(utils::capture.output(score.vect.total), collapse="\n"))
        message("\nCurrent deviance: ", dev.total, "\n")
      }
      last.summary[[g]] <- list(info=info.matrix.total, score=score.vect.total,
                                dev=dev.total, Nvalid=Nvalid.total,
                                Nmissing=Nmissing.total, Ntotal=Ntotal.total,
                                nsubs=nsubs.total, family=f,
                                covariance=variance.covariance.matrix.total,
                                correlation=correlation,
                                disclosure.risk=disclosure.risk,
                                errorMessage2=errorMessage2)
    }
  }
  
  results <- vector("list", length(group.names))
  names(results) <- group.names
  beta.by.group <- beta.vect.next
  for (g in group.names) {
    current <- last.summary[[g]]
    if (is.null(current)) {
      results[[g]] <- NULL
      next
    }
    beta.vect.next <- beta.by.group[[g]]
    variance.covariance.matrix.total <- current$covariance
    score.vect.total <- current$score
    dev.total <- current$dev
    nsubs.total <- current$nsubs
    Nvalid.total <- current$Nvalid
    Nmissing.total <- current$Nmissing
    Ntotal.total <- current$Ntotal
    disclosure.risk <- current$disclosure.risk
    errorMessage2 <- current$errorMessage2
    f <- current$family
    correlation <- current$correlation
    if (converge.state[[g]]) {
      family.identified<-0
      
      beta.vect.final<-beta.vect.next
      
      scale.par <- 1
      if(f == 'gaussian') {
        scale.par <- dev.total / (nsubs.total-length(beta.vect.next))
      }
      
      family.identified<-1
      se.vect.final <- sqrt(diag(variance.covariance.matrix.total)) * sqrt(scale.par)
      z.vect.final<-beta.vect.final/se.vect.final
      pval.vect.final<-2*stats::pnorm(-abs(z.vect.final))
      parameter.names<-names(score.vect.total[,1])
      model.parameters<-cbind(beta.vect.final,se.vect.final,z.vect.final,pval.vect.final)
      dimnames(model.parameters)<-list(parameter.names,c("Estimate","Std. Error","z-value","p-value"))
      
      if(CI > 0)
      {
        ci.mult <- stats::qnorm(1-(1-CI)/2)
        low.ci.lp <- model.parameters[,1]-ci.mult*model.parameters[,2]
        hi.ci.lp <- model.parameters[,1]+ci.mult*model.parameters[,2]
        estimate.lp <- model.parameters[,1]
        
        
        
        if(family=="gaussian"){
          estimate.natural <- estimate.lp
          low.ci.natural <- low.ci.lp
          hi.ci.natural <- hi.ci.lp
          name1 <- paste0("low",CI,"CI")
          name2 <- paste0("high",CI,"CI")
          ci.mat <- cbind(low.ci.lp,hi.ci.lp)
          dimnames(ci.mat) <- list(NULL,c(name1,name2))
        }
        
        if(family=="binomial"){
          family.identified  <-  1
          num.parms <- length(low.ci.lp)
          name1 <- paste0("low",CI,"CI.LP")
          name2 <- paste0("high",CI,"CI.LP")
          name3 <- paste0("P_OR")
          name4 <- paste0("low",CI,"CI.P_OR")
          name5 <- paste0("high",CI,"CI.P_OR")
          estimate.natural <- exp(estimate.lp)/(1+exp(estimate.lp))
          low.ci.natural <- exp(low.ci.lp)/(1+exp(low.ci.lp))
          hi.ci.natural <- exp(hi.ci.lp)/(1+exp(hi.ci.lp))
          if(num.parms > 1){
            estimate.natural[2:num.parms] <- exp(estimate.lp[2:num.parms])
            low.ci.natural[2:num.parms] <- exp(low.ci.lp[2:num.parms])
            hi.ci.natural[2:num.parms] <- exp(hi.ci.lp[2:num.parms])
          }
          ci.mat <- cbind(low.ci.lp,hi.ci.lp,estimate.natural,low.ci.natural,hi.ci.natural)
          dimnames(ci.mat) <- list(NULL,c(name1,name2,name3,name4,name5))
          
        }
        
        if(family=="poisson"){
          family.identified <- 1
          num.parms <- length(low.ci.lp)
          estimate.natural <- exp(estimate.lp)
          low.ci.natural <- exp(low.ci.lp)
          hi.ci.natural <- exp(hi.ci.lp)
          name1 <- paste0("low",CI,"CI.LP")
          name2 <- paste0("high",CI,"CI.LP")
          name3 <- paste0("EXPONENTIATED RR")
          name4 <- paste0("low",CI,"CI.EXP")
          name5 <- paste0("high",CI,"CI.EXP")
          ci.mat <- cbind(low.ci.lp,hi.ci.lp,estimate.natural,low.ci.natural,hi.ci.natural)
          dimnames(ci.mat) <- list(NULL,c(name1,name2,name3,name4,name5))
        }
        
        if(family.identified==0)
        {
          estimate.natural <- estimate.lp
          low.ci.natural <- low.ci.lp
          hi.ci.natural <- hi.ci.lp
          name1 <- paste0("low",CI,"CI")
          name2 <- paste0("high",CI,"CI")
          ci.mat <- cbind(low.ci.lp,hi.ci.lp)
          dimnames(ci.mat) <- list(NULL,c(name1,name2))
        }
        
      }
      
      model.parameters<-cbind(model.parameters,ci.mat)
      
      if(!is.null(offset)&&!is.null(weights)){
        formulatext <- paste0(Reduce(paste, deparse(formula)), paste0(" + offset(", offset, ")"), paste0(" + weights(", weights, ")"))
      }
      if(!is.null(offset)&&is.null(weights)){
        formulatext <- paste0(Reduce(paste, deparse(formula)), paste0(" + offset(", offset, ")"))
      }
      if(is.null(offset)&&!is.null(weights)){
        formulatext <- paste0(Reduce(paste, deparse(formula)), paste0(" + weights(", weights, ")"))
      }
      
      if(is.null(offset)&&is.null(weights)){
        formulatext <- Reduce(paste, deparse(formula))
      }
      
      if(!viewVarCov & !viewCor){
        glmds <- list(
          Nvalid=Nvalid.total,
          Nmissing=Nmissing.total,
          Ntotal=Ntotal.total,
          disclosure.risk=disclosure.risk,
          errorMessage=errorMessage2,
          nsubs=nsubs.total,
          iter=iteration.count,
          family=f,
          formula=formulatext,
          coefficients=model.parameters,
          dev=dev.total,
          df=(nsubs.total-length(beta.vect.next)),
          output.information="SEE TOP OF OUTPUT FOR INFORMATION ON MISSING DATA AND ERROR MESSAGES"
        )
        
        #   class(glmds) <- 'glmds'
        
        results[[g]] <- glmds
      }
      
      if(viewVarCov & viewCor){
        glmds <- list(
          Nvalid=Nvalid.total,
          Nmissing=Nmissing.total,
          Ntotal=Ntotal.total,
          disclosure.risk=disclosure.risk,
          errorMessage=errorMessage2,
          VarCovMatrix=variance.covariance.matrix.total,
          CorrMatrix=correlation,
          nsubs=nsubs.total,
          iter=iteration.count,
          family=f,
          formula=formulatext,
          coefficients=model.parameters,
          dev=dev.total,
          df=(nsubs.total-length(beta.vect.next)),
          output.information="SEE TOP OF OUTPUT FOR INFORMATION ON MISSING DATA AND ERROR MESSAGES"
        )
        #   class(glmds) <- 'glmds'
        results[[g]] <- glmds
      }
      if(!viewVarCov & viewCor){
        glmds <- list(
          Nvalid=Nvalid.total,
          Nmissing=Nmissing.total,
          Ntotal=Ntotal.total,
          disclosure.risk=disclosure.risk,
          errorMessage=errorMessage2,
          CorrMatrix=correlation,
          nsubs=nsubs.total,
          iter=iteration.count,
          family=f,
          formula=formulatext,
          coefficients=model.parameters,
          dev=dev.total,
          df=(nsubs.total-length(beta.vect.next)),
          output.information="SEE TOP OF OUTPUT FOR INFORMATION ON MISSING DATA AND ERROR MESSAGES"
        )
        results[[g]] <- glmds
      }
      
      
      if(viewVarCov & !viewCor){
        glmds <- list(
          Nvalid=Nvalid.total,
          Nmissing=Nmissing.total,
          Ntotal=Ntotal.total,
          disclosure.risk=disclosure.risk,
          errorMessage=errorMessage2,
          VarCovMatrix=variance.covariance.matrix.total,
          nsubs=nsubs.total,
          iter=iteration.count,
          family=f,
          formula=formulatext,
          coefficients=model.parameters,
          dev=dev.total,
          df=(nsubs.total-length(beta.vect.next)),
          output.information="SEE TOP OF OUTPUT FOR INFORMATION ON MISSING DATA AND ERROR MESSAGES"
        )
        results[[g]] <- glmds
      }
      
    } else {
      warning(paste("Group", g, "did not converge after", maxit, "iterations."))
      results[[g]] <- NULL
    }
  } # End group summary loop
  
  return(results)
}
# ds.groupglm
