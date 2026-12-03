library(GRAPPLE)

snp <- seq_len(40)
for (n_exposures in 1:2) {
    exposure <- cbind(0.15 * sin(snp), 0.12 * cos(snp / 2))
    exposure <- exposure[, seq_len(n_exposures), drop = FALSE]
    beta <- c(0.8, -0.6)[seq_len(n_exposures)]
    se_exp <- 0.04
    se_out <- 0.025
    dat <- data.frame(SNP = paste0("rs", snp),
                      gamma_out1 = drop(exposure %*% beta), se_out1 = se_out)
    for (j in seq_len(n_exposures)) {
        dat[[paste0("gamma_exp", j)]] <- exposure[, j]
        dat[[paste0("se_exp", j)]] <- se_exp
    }

    # At the exact L2 fit the residuals vanish and the residual variance
    # is constant, giving a closed form for the beta-only covariance.
    gram_inv <- solve(crossprod(exposure))
    residual_var <- se_out^2 + se_exp^2 * sum(beta^2)
    beta_only <- residual_var * gram_inv
    for (tau2 in list(NULL, 0)) {
        fit <- grappleRobustEst(dat, tau2 = tau2, loss.function = "l2",
                                diagnosis = FALSE, plot.it = FALSE)
        expected_tau2_se <- if (is.null(tau2)) 0 else NA
        expected_log_p <- log(2) + pnorm(abs(fit$beta.hat) / sqrt(diag(beta_only)),
                                       lower.tail = FALSE, log.p = TRUE)
        stopifnot(fit$tau2.hat == 0,
                  identical(fit$tau2.se, expected_tau2_se),
                  max(abs(fit$beta.hat - beta)) < 1e-5,
                  max(abs(fit$beta.var - beta_only)) < 1e-7,
                  max(abs(log(fit$beta.p.value) - expected_log_p)) < 0.01)
    }

    # A tiny positive supplied value still uses the existing joint covariance.
    # For this exact-fit fixture the added term simplifies to the expression below.
    positive_tau2 <- 1e-12
    joint <- (residual_var + positive_tau2) * gram_inv +
        2 * length(snp) * tcrossprod(gram_inv %*% (se_exp^2 * beta))
    fit <- grappleRobustEst(dat, tau2 = positive_tau2, loss.function = "l2",
                            diagnosis = FALSE, plot.it = FALSE)
    stopifnot(identical(fit$tau2.hat, positive_tau2), is.na(fit$tau2.se),
              max(abs(fit$beta.var - joint)) < 1e-7)
}
