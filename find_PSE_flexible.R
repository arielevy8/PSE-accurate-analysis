# -------------------------------------------------------------------
# Flexible PSE estimator (stan_glm / stan_glmer versions)
# Expects df with columns: predictor, choice (0/1), subject_id  -- in that order
# Dependencies:
# install.packages(c("plyr","lme4","rstanarm"))
# -------------------------------------------------------------------
library(plyr)
library(lme4)
library(rstanarm)

# safe PSE = -b0/b1
.pse_safe <- function(b0, b1) {
  if (!is.finite(b0) || !is.finite(b1) || abs(b1) < .Machine$double.eps) return(NA_real_)
  -b0 / b1
}

find_PSE_flexible <- function(df,
                              link = "logit",
                              approach = "hier_glmer",
                              random_slopes = TRUE,
                              # Stan settings (used only for *_stan approaches)
                              chains = 4, iter = 1000, cores = 4,
                              refresh = 0) {
  # Backward compatibility if user supplies link/approach as c(...)
  if (length(link) > 1) link <- link[1]
  if (length(approach) > 1) approach <- approach[1]

  # Match arguments only against allowed values, but use provided or default as needed
  link <- match.arg(link, choices = c("logit","probit"))
  approach <- match.arg(approach, choices = c("mle","hier_glmer","bayes_stan","hier_bayes_stan"))

  # Infer column names (1: predictor, 2: choice, 3: subject)
  predictor   <- names(df)[1]
  choice      <- names(df)[2]
  subject_col <- names(df)[3]

  # Binomial family for GLM/GLMM and stan_* (works with 0/1 data)
  fam <- binomial(link = link)

  # ----------------------- Per-subject MLE (glm) -----------------------------
  if (approach == "mle") {
    inner_fun <- function(data) {
      predictor_i <- names(data)[1]
      choice_i    <- names(data)[2]
      form <- as.formula(paste(choice_i, "~", predictor_i))
      m <- try(glm(form, data = data, family = fam), silent = TRUE)
      if (inherits(m, "try-error")) return(data.frame(PSE = NA_real_))
      b <- coef(m)
      data.frame(PSE = .pse_safe(b[1], b[2]))
    }
    out <- ddply(df[, c(predictor, choice, subject_col)],
                 .variables = subject_col,
                 .fun = inner_fun)
    names(out)[1] <- subject_col
    return(out)
  }

  # ------------------ Hierarchical GLM (glmer: lme4) ------------------------
  if (approach == "hier_glmer") {
    fix <- paste(choice, "~", predictor)
    ran <- if (random_slopes) paste0("(1 + ", predictor, " | ", subject_col, ")")
           else               paste0("(1 | ", subject_col, ")")
    form <- as.formula(paste(fix, "+", ran))

    m <- glmer(formula = form, data = df, family = fam,
               control = glmerControl(optimizer = "bobyqa",
                                      optCtrl = list(maxfun = 2e5)))

    fe <- fixef(m)
    re <- ranef(m)[[subject_col]]

    if (!random_slopes && !predictor %in% colnames(re)) re[[predictor]] <- 0

    subj_ids <- rownames(re)
    b0 <- fe["(Intercept)"] + re[,"(Intercept)"]
    b1 <- fe[predictor]     + re[,predictor]

    out <- data.frame(subject_id = subj_ids,
                      PSE = mapply(.pse_safe, b0, b1),
                      row.names = NULL, check.names = FALSE)
    names(out)[1] <- subject_col
    return(out)
  }

  # --------------------- Bayesian per-subject (stan_glm) --------------------
  if (approach == "bayes_stan") {
    inner_fun <- function(data) {
      predictor_i <- names(data)[1]
      choice_i    <- names(data)[2]
      form <- as.formula(paste(choice_i, "~", predictor_i))
      m <- try(
        rstanarm::stan_glm(form, data = data, family = fam,
                           chains = chains, iter = iter, cores = cores, refresh = refresh),
        silent = TRUE
      )
      if (inherits(m, "try-error")) return(data.frame(PSE = NA_real_))

      # extract posterior draws and compute median intercept/slope
      draws <- as.matrix(m)
      b0 <- median(draws[, "(Intercept)"], na.rm = TRUE)
      b1 <- median(draws[, predictor_i],  na.rm = TRUE)

      data.frame(PSE = .pse_safe(b0, b1))
    }

    out <- ddply(df[, c(predictor, choice, subject_col)],
                 .variables = subject_col,
                 .fun = inner_fun)
    names(out)[1] <- subject_col
    return(out)
  }

  # --------------- Hierarchical Bayesian (stan_glmer) -----------------------
  if (approach == "hier_bayes_stan") {
    fix <- paste(choice, "~", predictor)
    ran <- if (random_slopes) paste0("(1 + ", predictor, " | ", subject_col, ")")
           else               paste0("(1 | ", subject_col, ")")
    form <- as.formula(paste(fix, "+", ran))

    m <- stan_glmer(form, data = df, family = fam,
                    chains = chains, iter = iter, cores = cores, refresh = refresh)

    # rstanarm provides posterior means for subject-level coefs via coef()
    # coef(m)[[subject_col]] is a matrix with columns "(Intercept)" and predictor
    coef_list <- coef(m)
    subj_mat  <- coef_list[[subject_col]]    # rows: subjects; cols: intercept, predictor
    subj_ids  <- rownames(subj_mat)

    b0 <- as.numeric(subj_mat[, "(Intercept)"])
    b1 <- as.numeric(subj_mat[, predictor])

    out <- data.frame(subject_id = subj_ids,
                      PSE = mapply(.pse_safe, b0, b1),
                      row.names = NULL, check.names = FALSE)
    names(out)[1] <- subject_col
    return(out)
  }

  stop("Unknown approach.")
}