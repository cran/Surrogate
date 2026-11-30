MumixedContCont.MultS <- function(Dataset, Endpoints=True~Surr.1+Surr.2,  
    Treat="Treat", Trial.ID="Trial.ID", Pat.ID="Pat.ID", 
    Model=c("Full"), Min.Trial.Size=2, Alpha=.05, Opt="nlminb"){
  
  if ((Model==c("Full") | Model==c("Reduced"))==FALSE){stop ("The specification of the Model=c(\"...\") argument of the call is incorrect. Use either Model=c(\"Full\") or Model=c(\"Reduced\").")}     
  
  
  
  # Confidence interval for population R-squared
  # Random predictors, based on Lee (1971).
  # Copied from the methodology implemented in MBESS::ci.R2()
  ci.R2 <-
    function (R2 = NULL, df.1 = NULL, df.2 = NULL, conf.level = 0.94999999999999996, 
              Random.Predictors = TRUE, Random.Regressors, F.value = NULL, 
              N = NULL, p = NULL, K, alpha.lower = NULL, alpha.upper = NULL, 
              tol = 1.0000000000000001e-09) 
    {
      tmp <- try(is.null(K), silent = TRUE)
      if (tmp == TRUE | tmp == FALSE) {
        if (!is.null(p)) {
          if (p != K) 
            stop("Specificy 'p' or 'K', but not both (your 'p' and 'K' are different)")
        }
        p <- K
      }
      if (!missing(Random.Regressors)) 
        Random.Predictors <- Random.Regressors
      if ((!is.null(N) | !is.null(p)) & (!is.null(df.1) | !is.null(df.2))) 
        stop("Either specify 'df.1' and 'df.2' or 'N' and 'p,' but not both combinations.")
      if (!is.null(N) & !is.null(p) & is.null(df.1) & is.null(df.2)) {
        df.1 <- p
        df.2 <- N - p - 1
      }
      if (!is.null(df.1) & !is.null(df.2) & is.null(N) & is.null(p)) {
        N <- df.1 + df.2 + 1
        p <- df.1
      }
      if (!is.null(conf.level) & is.null(alpha.lower) & is.null(alpha.upper)) {
        if (!is.null(alpha.lower) | !is.null(alpha.upper)) 
          stop("Since conf.level has been specified (which is done by default), you cannot specifiy 'alpha.lower' and 'alpha.upper'. If you want to specify 'alpha.lower' or 'alpha.upper', set 'conf.level=NULL'")
        alpha.lower <- alpha.upper <- (1 - conf.level)/2
        conf.level <- NULL
      }
      if (is.null(F.value)) {
        F.value <- Rsquare2F(R2 = R2, df.1 = df.1, df.2 = df.2, 
                             p = p, N = N)
      }
      if (is.null(R2)) {
        R2 <- F2Rsquare(F.value = F.value, df.1 = df.1, df.2 = df.2)
      }
      if (Random.Predictors == FALSE) {
        Limits <- conf.limits.ncf(F.value = F.value, df.1 = df.1, 
                                  df.2 = df.2, conf.level = NULL, tol = tol, alpha.lower = alpha.lower, 
                                  alpha.upper = alpha.upper)
        if (length(Limits) == 4) {
          LL <- Lambda2Rsquare(Limits$Lower.Limit, N = N)
          Prob.LL <- Limits$Prob.Less.Lower
          UL <- Lambda2Rsquare(Limits$Upper.Limit, N = N)
          Prob.UL <- Limits$Prob.Greater.Upper
          if (is.na(Limits$Lower.Limit)) {
            LL <- 0
            Prob.LL <- 0
          }
          if (is.na(Limits$Upper.Limit)) {
            UL <- 1
            Prob.UL <- 0
          }
          return(list(Lower.Conf.Limit.R2 = LL, Prob.Less.Lower = Prob.LL, 
                      Upper.Conf.Limit.R2 = UL, Prob.Greater.Upper = Prob.UL))
        }
        if (length(Limits) == 2 & is.null(Limits$Upper.Limit)) {
          return(list(Lower.Conf.Limit.R2 = Lambda2Rsquare(Limits$Lower.Limit, 
                                                           N = N), Prob.Less.Lower = Limits$Prob.Less.Lower, 
                      Upper.Conf.Limit.R2 = 1, Prob.Greater.Upper = 0))
        }
        if (length(Limits) == 2 & is.null(Limits$Lower.Limit)) {
          return(list(Lower.Conf.Limit.R2 = 0, Prob.Less.Lower = 0, 
                      Upper.Conf.Limit.R2 = Lambda2Rsquare(Limits$Upper.Limit, 
                                                           N = N), Prob.Greater.Upper = Limits$Prob.Greater.Upper))
        }
      }
      if (Random.Predictors == TRUE) {
        pul <- alpha.upper
        pll <- 1 - alpha.lower
        df1 <- N - 1
        df2 <- N - p - 1
        R2.Tilda <- R2/(1 - R2)
        x2 <- 0.99999899999999997
        x1 <- 9.9999999999999995e-07
        x3 <- 0.5
        diff3 <- 1
        ulrhosq <- 0.5
        llrhosq <- 0.5
        if (pul != 0) {
          while ((abs(diff3) > 1.0000000000000001e-05) & (round(ulrhosq, 
                                                                5) < 1)) {
            x3 <- (x1 + x2)/2
            yy <- x3/(1 - x3)
            GAMMA <- sqrt(1 + yy)
            PHI.1 <- df1 * (GAMMA^2 - 1) + p
            PHI.2 <- df1 * (GAMMA^4 - 1) + p
            PHI.3 <- df1 * (GAMMA^6 - 1) + p
            g <- (PHI.2 - sqrt(PHI.2^2 - PHI.1 * PHI.3))/PHI.1
            nu <- (PHI.2 - 2 * yy * GAMMA * (sqrt(df1 * df2)))/(g^2)
            LAMBDA.U <- yy * GAMMA * (sqrt(df1 * df2))/(g^2)
            limit <- df2 * R2.Tilda/(nu * g)
            diff3 <- pf(limit, nu, df2, ncp = LAMBDA.U) - 
              pul
            yy <- x1/(1 - x1)
            GAMMA <- sqrt(1 + yy)
            PHI.1 <- df1 * (GAMMA^2 - 1) + p
            PHI.2 <- df1 * (GAMMA^4 - 1) + p
            PHI.3 <- df1 * (GAMMA^6 - 1) + p
            g <- (PHI.2 - sqrt(PHI.2^2 - PHI.1 * PHI.3))/PHI.1
            nu <- (PHI.2 - 2 * yy * GAMMA * (sqrt(df1 * df2)))/(g^2)
            LAMBDA.U <- yy * GAMMA * (sqrt(df1 * df2))/(g^2)
            limit <- df2 * R2.Tilda/(nu * g)
            diff1 <- pf(limit, nu, df2, ncp = LAMBDA.U) - 
              pul
            ifelse((diff1 * diff3 < 0), (x2 <- x3), (x1 <- x3))
            ulrhosq <- x3
          }
        }
        x2 <- 0.99999899999999997
        x1 <- 9.9999999999999995e-07
        x3 <- 0.5
        if (pll != 1) {
          yy <- x3/(1 - x3)
          GAMMA <- sqrt(1 + yy)
          PHI.1 <- df1 * (GAMMA^2 - 1) + p
          PHI.2 <- df1 * (GAMMA^4 - 1) + p
          PHI.3 <- df1 * (GAMMA^6 - 1) + p
          g <- (PHI.2 - sqrt(PHI.2^2 - PHI.1 * PHI.3))/PHI.1
          nu <- (PHI.2 - 2 * yy * GAMMA * (sqrt(df1 * df2)))/(g^2)
          LAMBDA.U <- yy * GAMMA * (sqrt(df1 * df2))/(g^2)
          limit <- df2 * R2.Tilda/(nu * g)
          diff3 <- pf(limit, nu, df2, ncp = LAMBDA.U) - pll
          while ((abs(diff3) > 1.0000000000000001e-05) & (round(llrhosq, 
                                                                5) < 1)) {
            x3 <- (x1 + x2)/2
            yy <- x3/(1 - x3)
            GAMMA <- sqrt(1 + yy)
            PHI.1 <- df1 * (GAMMA^2 - 1) + p
            PHI.2 <- df1 * (GAMMA^4 - 1) + p
            PHI.3 <- df1 * (GAMMA^6 - 1) + p
            g <- (PHI.2 - sqrt(PHI.2^2 - PHI.1 * PHI.3))/PHI.1
            nu <- (PHI.2 - 2 * yy * GAMMA * (sqrt(df1 * df2)))/(g^2)
            LAMBDA.U <- yy * GAMMA * (sqrt(df1 * df2))/(g^2)
            limit <- df2 * R2.Tilda/(nu * g)
            diff3 <- pf(limit, nu, df2, ncp = LAMBDA.U) - 
              pll
            yy <- x1/(1 - x1)
            GAMMA <- sqrt(1 + yy)
            PHI.1 <- df1 * (GAMMA^2 - 1) + p
            PHI.2 <- df1 * (GAMMA^4 - 1) + p
            PHI.3 <- df1 * (GAMMA^6 - 1) + p
            g <- (PHI.2 - sqrt(PHI.2^2 - PHI.1 * PHI.3))/PHI.1
            nu <- (PHI.2 - 2 * yy * GAMMA * (sqrt(df1 * df2)))/(g^2)
            LAMBDA.U <- yy * GAMMA * (sqrt(df1 * df2))/(g^2)
            limit <- df2 * R2.Tilda/(nu * g)
            diff1 <- pf(limit, nu, df2, ncp = LAMBDA.U) - 
              pll
            ifelse((diff1 * diff3 < 0), (x2 <- x3), (x1 <- x3))
            llrhosq <- x3
          }
        }
        if (round(llrhosq, 5) == 1 & llrhosq > R2) 
          llrhosq <- 0
        if (pll == 1) 
          llrhosq <- 0
        if (pul == 0) 
          ulrhosq <- 1
        if (llrhosq > ulrhosq) 
          warning("There is a problem; the lower limit is greater than the upper limit (Are you at one of the boundries of Rho^2 or is alpha very large?).")
        if (pll == 1) 
          return(list(Lower.Conf.Limit.R2 = 0, Prob.Less.Lower = 0, 
                      Upper.Conf.Limit.R2 = ulrhosq, Prob.Greater.Upper = pul))
        if (pul == 0) 
          return(list(Lower.Conf.Limit.R2 = llrhosq, Prob.Less.Lower = 1 - 
                        pll, Upper.Conf.Limit.R2 = 1, Prob.Greater.Upper = 0))
        return(list(Lower.Conf.Limit.R2 = llrhosq, Prob.Less.Lower = 1 - 
                      pll, Upper.Conf.Limit.R2 = ulrhosq, Prob.Greater.Upper = pul))
      }
    }
  Rsquare2F <-
    function (R2 = NULL, df.1 = NULL, df.2 = NULL, p = NULL, N = NULL) 
    {
      if (is.null(df.1) & is.null(df.2) & !is.null(N) & !is.null(p)) {
        df.1 <- p
        df.2 <- N - p - 1
      }
      if (is.null(df.1) | is.null(df.2)) 
        stop("You have not specified 'df.1', 'df.2', 'N', and/or 'p' correctly.")
      return((R2/df.1)/((1 - R2)/df.2))
    }
  F2Rsquare <-
    function (F.value = NULL, df.1 = NULL, df.2 = NULL) 
    {
      if (is.null(df.1) | is.null(df.2)) 
        stop("You have not specified 'df.1' and/or 'df.2'.")
      return(F.value * df.1/(F.value * df.1 + df.2))
    }
  Lambda2Rsquare <-
    function (Lambda = NULL, N = NULL) 
    {
      if (is.null(Lambda) | is.null(N)) 
        stop("You must specify 'Lambda' (i.e., a noncentral parameter) and 'N' (i.e., sample size) in order to calculate the noncentraility paramter.")
      return(Lambda/(Lambda + N))
    }
  conf.limits.ncf <-
    function (F.value = NULL, conf.level = 0.94999999999999996, df.1 = NULL, 
              df.2 = NULL, alpha.lower = NULL, alpha.upper = NULL, tol = 1.0000000000000001e-09, 
              Jumping.Prop = 0.10000000000000001) 
    {
      if (Jumping.Prop <= 0 | Jumping.Prop >= 1) 
        stop("The Jumping Proportion ('Jumping.Prop') must be between zero and one.")
      if (is.null(F.value)) 
        stop("Your 'F.value' is not correctly specified.")
      if (F.value < 0) 
        stop("Your 'F.value' is not correctly specified.")
      if (is.null(df.1) | is.null(df.2)) 
        stop("You must specify the degrees of freedom ('df.1' and 'df.2').")
      if (is.null(alpha.lower) & is.null(alpha.upper) & is.null(conf.level)) 
        stop("You need to specify the confidence interval parameters.")
      if ((!is.null(alpha.lower) | !is.null(alpha.upper)) & !is.null(conf.level)) 
        stop("You must specify only one method of defining the confidence limits.")
      if (!is.null(conf.level)) {
        if (conf.level >= 1 | conf.level <= 0) 
          stop("Your confidence level ('conf.level') must be between 0 and 1.")
        alpha.lower <- alpha.upper <- (1 - conf.level)/2
      }
      if (alpha.lower == 0) 
        alpha.lower <- NULL
      if (alpha.upper == 0) 
        alpha.upper <- NULL
      FAILED <- NULL
      if (!is.null(alpha.lower)) {
        LL.0 <- qf(p = alpha.lower * 0.00050000000000000001, 
                   df1 = df.1, df2 = df.2)
        Diff <- pf(q = F.value, df1 = df.1, df2 = df.2, ncp = LL.0) - 
          (1 - alpha.lower)
        if (pf(q = F.value, df1 = df.1, df2 = df.2, ncp = LL.0) < 
            (1 - alpha.lower)) {
          FAILED <- if (pf(q = F.value, df1 = df.1, df2 = df.2, 
                           ncp = 0) < 1 - alpha.lower) 
            LL.0 <- 1e-08
          if (pf(q = F.value, df1 = df.1, df2 = df.2, ncp = LL.0) < 
              1 - alpha.lower) 
            FAILED <- TRUE
        }
        if (is.null(FAILED)) {
          LL.1 <- LL.2 <- LL.0
          while (Diff > tol) {
            LL.2 <- LL.1 * (1 + Jumping.Prop)
            Diff <- pf(q = F.value, df1 = df.1, df2 = df.2, 
                       ncp = LL.2) - (1 - alpha.lower)
            LL.1 <- LL.2
          }
          LL.1 <- LL.2/(1 + Jumping.Prop)
          LL.Bounds <- c(LL.1, (LL.1 + LL.2)/2, LL.2)
          Diff <- pf(q = F.value, df1 = df.1, df2 = df.2, ncp = LL.Bounds[2]) - 
            (1 - alpha.lower)
          while (abs(Diff) > tol) {
            Diff.1 <- pf(q = F.value, df1 = df.1, df2 = df.2, 
                         ncp = LL.Bounds[1]) - (1 - alpha.lower) > tol
            Diff.2 <- pf(q = F.value, df1 = df.1, df2 = df.2, 
                         ncp = LL.Bounds[2]) - (1 - alpha.lower) > tol
            Diff.3 <- pf(q = F.value, df1 = df.1, df2 = df.2, 
                         ncp = LL.Bounds[3]) - (1 - alpha.lower) > tol
            if (Diff.1 == TRUE & Diff.2 == TRUE & Diff.3 == 
                FALSE) {
              LL.Bounds <- c(LL.Bounds[2], (LL.Bounds[2] + 
                                              LL.Bounds[3])/2, LL.Bounds[3])
            }
            if (Diff.1 == TRUE & Diff.2 == FALSE & Diff.3 == 
                FALSE) {
              LL.Bounds <- c(LL.Bounds[1], (LL.Bounds[1] + 
                                              LL.Bounds[2])/2, LL.Bounds[2])
            }
            Diff <- pf(q = F.value, df1 = df.1, df2 = df.2, 
                       ncp = LL.Bounds[2]) - (1 - alpha.lower)
          }
          LL <- LL.Bounds[2]
        }
      }
      if (!is.null(FAILED)) 
        LL <- NA
      if (!is.null(alpha.upper)) {
        FAILED.Up <- NULL
        UL.0 <- qf(p = 1 - alpha.upper * 0.00050000000000000001, 
                   df1 = df.1, df2 = df.2)
        Diff <- pf(q = F.value, df1 = df.1, df2 = df.2, ncp = UL.0) - 
          alpha.upper
        if (Diff < 0) 
          UL.0 <- 1e-08
        Diff <- pf(q = F.value, df1 = df.1, df2 = df.2, ncp = UL.0) - 
          alpha.upper
        if (Diff < 0) {
          FAILED.Up <- TRUE
        }
        if (is.null(FAILED.Up)) {
          UL.1 <- UL.2 <- UL.0
          while (Diff > tol) {
            UL.2 <- UL.1 * (1 + Jumping.Prop)
            Diff <- pf(q = F.value, df1 = df.1, df2 = df.2, 
                       ncp = UL.2) - alpha.upper
            UL.1 <- UL.2
          }
          UL.1 <- UL.2/(1 + Jumping.Prop)
          UL.Bounds <- c(UL.1, (UL.1 + UL.2)/2, UL.2)
          Diff <- pf(q = F.value, df1 = df.1, df2 = df.2, ncp = UL.Bounds[2]) - 
            alpha.upper
          while (abs(Diff) > tol) {
            Diff.1 <- pf(q = F.value, df1 = df.1, df2 = df.2, 
                         ncp = UL.Bounds[1]) - alpha.upper > tol
            Diff.2 <- pf(q = F.value, df1 = df.1, df2 = df.2, 
                         ncp = UL.Bounds[2]) - alpha.upper > tol
            Diff.3 <- pf(q = F.value, df1 = df.1, df2 = df.2, 
                         ncp = UL.Bounds[3]) - alpha.upper > tol
            if (Diff.1 == TRUE & Diff.2 == TRUE & Diff.3 == 
                FALSE) {
              UL.Bounds <- c(UL.Bounds[2], (UL.Bounds[2] + 
                                              UL.Bounds[3])/2, UL.Bounds[3])
            }
            if (Diff.1 == TRUE & Diff.2 == FALSE & Diff.3 == 
                FALSE) {
              UL.Bounds <- c(UL.Bounds[1], (UL.Bounds[1] + 
                                              UL.Bounds[2])/2, UL.Bounds[2])
            }
            Diff <- pf(q = F.value, df1 = df.1, df2 = df.2, 
                       ncp = UL.Bounds[2]) - alpha.upper
          }
          UL <- UL.Bounds[2]
        }
        if (!is.null(FAILED.Up)) 
          UL <- NA
      }
      if (!is.null(alpha.lower) & !is.null(alpha.upper)) 
        return(list(Lower.Limit = LL, Prob.Less.Lower = 1 - pf(q = F.value, 
                                                               df1 = df.1, df2 = df.2, ncp = LL), Upper.Limit = UL, 
                    Prob.Greater.Upper = pf(q = F.value, df1 = df.1, 
                                            df2 = df.2, ncp = UL)))
      if (is.null(alpha.lower) & !is.null(alpha.upper)) 
        return(list(Upper.Limit = UL, Prob.Greater.Upper = pf(q = F.value, 
                                                              df1 = df.1, df2 = df.2, ncp = UL)))
      if (!is.null(alpha.lower) & is.null(alpha.upper)) 
        return(list(Lower.Limit = LL, Prob.Less.Lower = 1 - pf(q = F.value, 
                                                               df1 = df.1, df2 = df.2, ncp = LL)))
    }
  
  
  
  
  Surr.1 <- endpoint <- outcome <- lmeControl <- ci.R2 <- R2ind <- NULL
  Vars <- all.vars(Endpoints)
  True <- Vars[1]
  Surr <- Vars[-1]
  Dataset.Wide <- na.exclude(Dataset[,c(Surr, True, Treat, Trial.ID, Pat.ID)])
  names(Dataset.Wide) <- c(paste("Surr", 1:1000, sep=".")[1:length(Surr)], "True", "Treat", "Trial.ID", "Pat.ID")
  Dataset.Wide$Trial.ID <- as.character(Dataset.Wide$Trial.ID) # LS
  # Remove trials with less patients than specified in Min.Trial.Size
  Select.Trial.IDs <- names(table(Dataset.Wide$Trial.ID))[table(Dataset.Wide$Trial.ID)>=Min.Trial.Size]
  Dataset.Wide <- Dataset.Wide[Dataset.Wide$Trial.ID %in% Select.Trial.IDs,]
  
  # Check coding
  if (length(unique(Dataset.Wide$Treat))!=2) stop("Please make sure that the treatment variable has only 2 levels.")
  if ((sort(unique(Dataset.Wide$Treat))[1]==c(-0.5)) & (sort(unique(Dataset.Wide$Treat))[2]==c(0.5))){
    Dataset.Wide$Treat <- Dataset.Wide$Treat+.5}
  if (((sort(unique(Dataset.Wide$Treat))[1]==c(0) & sort(unique(Dataset.Wide$Treat))[2]==c(1))==FALSE) & 
      ((sort(unique(Dataset.Wide$Treat))[1]==c(-1) & sort(unique(Dataset.Wide$Treat))[2]==c(1))==FALSE))
    stop("Please make sure that the treatment is either coded as control = -1 and experimental = 1, or as control = 0 and experimental = 1.")
  
  
  Obs.per.trial <- table(Dataset.Wide$Trial.ID)
  N.total <- dim(Dataset.Wide)[1]
  data <- na.exclude(tidyr::gather(Dataset.Wide, endpoint, outcome, c(Surr.1):True))
  
  if (Model==c("Full")){
     ctrl <- nlme::lmeControl(opt=Opt)
     Fitted.Model <- nlme::lme(outcome~ -1 + as.factor(endpoint):Treat + as.factor(endpoint), 
                          random=~ -1 + as.factor(endpoint) + as.factor(endpoint):Treat|as.factor(Trial.ID),
                          correlation = nlme::corSymm(form=~1|as.factor(Trial.ID)/as.factor(Pat.ID)), data=data,
                          weights=nlme::varIdent(form=~1|endpoint), control=ctrl) 
     Fixed.Effect.Pars <- data.frame(summary(Fitted.Model)$coef$fixed)
     row.names(Fixed.Effect.Pars) <- c(paste("Intercept.S", 1:1000, sep="")[c(1:length(Vars)-1)], "Intercept.T", 
                  paste("Treatment.S", 1:1000, sep="")[c(1:length(Vars)-1)], "Treatment.T")
     names(Fixed.Effect.Pars) <- "Estimate"
     
     Random.effect.pars <- data.frame(summary(Fitted.Model)$coef$random)
     names(Random.effect.pars) <- c(paste("Intercept.S", 1:1000, sep="")[c(1:length(Vars)-1)], "Intercept.T", 
                                       paste("Treatment.S", 1:1000, sep="")[c(1:length(Vars)-1)], "Treatment.T")
     Residuals <- residuals(Fitted.Model, type='response')
     }
  
  if (Model==c("Reduced")){
    
    ctrl <- nlme::lmeControl(opt=Opt)
    Fitted.Model <- nlme::lme(outcome~ -1 + as.factor(endpoint):Treat + as.factor(endpoint), 
                         random=~ -1 + as.factor(endpoint):Treat|as.factor(Trial.ID),
                         correlation = nlme::corSymm(form=~1|as.factor(Trial.ID)/as.factor(Pat.ID)), data=data,
                         weights=nlme::varIdent(form=~1|endpoint), control = ctrl) 
    
    Fixed.Effect.Pars <- data.frame(summary(Fitted.Model)$coef$fixed)
    row.names(Fixed.Effect.Pars) <- c(paste("Intercept.S", 1:1000, sep="")[c(1:length(Vars)-1)], "Intercept.T", 
                                      paste("Treatment.S", 1:1000, sep="")[c(1:length(Vars)-1)], "Treatment.T")
    names(Fixed.Effect.Pars) <- "Estimate"
    
    Random.effect.pars <- data.frame(summary(Fitted.Model)$coef$random)
    names(Random.effect.pars) <- c(paste("Treatment.S", 1:1000, sep="")[c(1:length(Vars)-1)], "Treatment.T")
    Residuals <- residuals(Fitted.Model, type='response')
   }
  
  
  # Trial-level surrogacy estimates
  if (Model==c("Full")){
    
    D <- matrix(as.matrix(Fitted.Model$modelStruct$reStruct$`as.factor(Trial.ID)`), ncol=length(Vars)*2)
    rownames(D) <- colnames(D) <- c(paste("Intercept.S", 1:1000, sep="")[c(1:length(Vars)-1)], "Intercept.T", 
                                    paste("Treatment.S", 1:1000, sep="")[c(1:length(Vars)-1)], "Treatment.T")
    Min.Eigen.D <- min(eigen(D)$values)
    if (Min.Eigen.D <= 0) warning(paste("The R-square Trial estimate may be invalid, because its calculation is based on a non-positive definite covariance matrix"))
    singular  <- svd(D)$d
    Cond.Number.D.Matrix <- max(singular)/min(singular)
    if (Cond.Number.D.Matrix > 100) warning(paste("The R-square Trial estimate may not be thrustworthy, as the conditioning number of the D matrix is high and equals",
                                                  deparse(Cond.Number.D.Matrix)))  

    Select.Rows <- grepl(x = row.names(D), ".T")==FALSE
    Select.Col <- grepl(x = row.names(D), "Treatment.T")==TRUE # LS row.names
    Treatment.T.Indicator <- grepl(x = row.names(D), "Treatment.T")==TRUE # LS row.names
    D.ST <- matrix(D[Select.Rows, Select.Col], ncol = 1); D.ST
    Select.Rows <- Select.Cols <- grepl(x = row.names(D), ".S")==TRUE
    D.SS <- D[Select.Rows, Select.Cols]
    D.TT <- D[Treatment.T.Indicator, Treatment.T.Indicator]
    Trial.R2.value <- c(t(D.ST) %*% solve(D.SS) %*% D.ST)/D.TT
    }
  
  if (Model==c("Reduced")){
    
    D <- matrix(as.matrix(Fitted.Model$modelStruct$reStruct$`as.factor(Trial.ID)`), ncol=length(Vars))
    rownames(D) <- colnames(D) <- c(paste("Treatment.S", 1:1000, sep="")[c(1:length(Vars)-1)], "Treatment.T")
    Min.Eigen.D <- min(eigen(D)$values)
    if (Min.Eigen.D <= 0) warning(paste("The R-square Trial estimate may be invalid, because its calculation is based on a non-positive definite covariance matrix"))
    singular  <- svd(D)$d
    Cond.Number.D.Matrix <- max(singular)/min(singular)
    if (Cond.Number.D.Matrix > 100) warning(paste("The R-square Trial estimate may not be thrustworthy, as the conditioning number of the D matrix is high and equals",
                                                  deparse(Cond.Number.D.Matrix)))  
    Select.Rows <- grepl(x = row.names(D), ".T")==FALSE
    Select.Col <- grepl(x = row.names(D), "Treatment.T")==TRUE # LS row.names
    Treatment.T.Indicator <- grepl(x = row.names(D), "Treatment.T")==TRUE # LS row.names
    D.ST <- matrix(D[Select.Rows, Select.Col], ncol = 1); D.ST
    Select.Rows <- Select.Cols <- grepl(x = row.names(D), ".S")==TRUE
    D.SS <- D[Select.Rows, Select.Cols]
    D.TT <- D[Treatment.T.Indicator, Treatment.T.Indicator]
    Trial.R2.value <- c(t(D.ST) %*% solve(D.SS) %*% D.ST)/D.TT
      }
  
  N.trial <- length(Obs.per.trial)
  Num.Preds <- length(D.ST)
  
  # CI Lee
  Trial.R2.lb.Lee <- ci.R2(R2 = Trial.R2.value, conf.level = 1-Alpha, N=N.trial, p = Num.Preds)$Lower.Conf.Limit.R2
  Trial.R2.ub.Lee <- ci.R2(R2 = Trial.R2.value, conf.level = 1-Alpha, N=N.trial, p = Num.Preds)$Upper.Conf.Limit.R2
  Trial.R2 <- data.frame(cbind(Trial.R2.value, Trial.R2.lb.Lee, Trial.R2.ub.Lee), stringsAsFactors = TRUE)
  colnames(Trial.R2) <- c("R2 Trial", "CI lower limit", "CI upper limit")
  rownames(Trial.R2) <- c(" ")
  Trial.R2.Lee.Method <- Trial.R2
  
  # R2 indiv
  cors <- nlme::corMatrix(Fitted.Model$modelStruct$corStruct)[[1]]
  
  # CI based on Lee
  rho.sigma.ST <- matrix(cors[,c(length(Vars))][-length(cors[,c(length(Vars))])], ncol = 1)#; rho.sigma.ST
  rho.sigma.SS <- cors[c(1:c(length(Vars)-1)), c(1:c(length(Vars)-1))]
  R2ind <- t(rho.sigma.ST) %*% solve(rho.sigma.SS) %*% rho.sigma.ST
  Indiv.R2.lb.Lee <- ci.R2(R2 = R2ind, conf.level = 1-Alpha, N=N.total, p = Num.Preds)$Lower.Conf.Limit.R2
  Indiv.R2.ub.Lee <- ci.R2(R2 = R2ind, conf.level = 1-Alpha, N=N.total, p = Num.Preds)$Upper.Conf.Limit.R2
  Indiv.R2 <- data.frame(cbind(R2ind, Indiv.R2.lb.Lee, Indiv.R2.ub.Lee), stringsAsFactors = TRUE)
  colnames(Indiv.R2) <- c("R2 Indiv", "CI lower limit", "CI upper limit")
  rownames(Indiv.R2) <- c(" ")
  Indiv.R2.Lee <- Indiv.R2

  
  Min.Eigen.CorResid <- min(eigen(cors)$values)    # lowest eigenvalue
  if (Min.Eigen.CorResid <= 0) warning(paste("The R-square Individual estimate may be invalid, because its calculation is based on a non-positive definite correlation matrix. "))
  singular  <- svd(cors)$d
  Cond.Number.Sigma.Matrix <- max(singular)/min(singular)
  
  fit <- 
    list(Data.Analyze=Dataset.Wide, Obs.Per.Trial=Obs.per.trial, 
        Fixed.Effect=Fixed.Effect.Pars, Random.Effect=Random.effect.pars, 
        Trial.R2.Lee=Trial.R2.Lee.Method, Indiv.R2.Lee=Indiv.R2.Lee, 
        D=D, Cond.Number.D.Matrix=Cond.Number.D.Matrix, Cond.Number.Sigma.Matrix=Cond.Number.Sigma.Matrix, 
        Fitted.Model=Fitted.Model,
        Call=match.call())
  
  class(fit) <- "MumixedContCont.MultS"
  
  fit
  
}
