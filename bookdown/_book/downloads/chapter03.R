# 第三章均值 Lasso 及第四章同一样本中位数对照；显式迭代，稀疏例用 Matrix。
# 可直接 Rscript 运行，也可由 lecture/build.R 用 source() 执行。
# 在 lecture/R 中输出到 lecture；单独下载时输出到脚本所在目录。
local({
  source_files <- unlist(lapply(sys.frames(), function(frame) frame$ofile))
  script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  script_file <- c(rev(source_files), script_arg)[1L]
  if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
  script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
  output_dir <- if (basename(script_dir) == "R") dirname(script_dir) else script_dir
  fig_dir <- file.path(output_dir, "figures", "chapter03")
  res_dir <- file.path(output_dir, "results", "chapter03")
  ## ---- c3-data
  set.seed(20261214, kind = "Mersenne-Twister", normal.kind = "Inversion")
  n <- 100
  p <- 1100
  X <- cbind(1, scale(matrix(rnorm(n * p), nrow = n)))
  # beta[1] 是截距，beta[j + 1] 对应第 j 个解释变量。
  true_support <- c(3L, 21L, 108L, 507L, 999L)
  beta_true <- numeric(p + 1L)
  beta_true[1] <- 1
  beta_true[true_support + 1L] <- c(2.0, -1.7, 1.4, -1.1, 0.9)
  y <- drop(X %*% beta_true) + rnorm(n, sd = 0.65)
  tau <- 0.5
  h <- 0.7
  ## ---- end c3-data

  ## ---- c3-losses
  ## ---- c3-demo-losses
  ls_loss <- function(beta) {  # eq:ols-objective [1.47]
    u <- y - drop(X %*% beta)
    mean(u^2) / 2
  }
  # eq:c3-ls-gradient [3.2]
  ls_gradient <- function(beta) {  # eq:c3-ls-gradient [3.2]
    u <- y - drop(X %*% beta)
    drop(crossprod(X, -u)) / n
  }
  ## ---- end c3-demo-losses
  # eq:c3-quantile-loss [4.1]
  quantile_loss <- function(beta) {  # eq:c3-quantile-loss [4.1]
    u <- y - drop(X %*% beta)
    mean(u * (tau - pnorm(-u / h)) + h * dnorm(u / h))
  }
  # eq:c3-quantile-gradient [4.3]
  quantile_gradient <- function(beta) {  # eq:c3-quantile-gradient [4.3]
    u <- y - drop(X %*% beta)
    drop(crossprod(X, pnorm(-u / h) - tau)) / n
  }
  ## ---- end c3-losses

  ## ---- c3-tuning
  # eq:c3-dual-gram [3.34]  用 n x n 的 XX'/n 求最大特征值。
  L_ls <- max(eigen(tcrossprod(X) / n, symmetric = TRUE, only.values = TRUE)$values)
  # eq:c3-quantile-L [4.14]
  L_quantile <- dnorm(0) / h * L_ls

  # eq:c3-lambda-zero [3.10]  先拟合仅有截距的模型，再取斜率得分的最大绝对值。
  ls_null <- c(mean(y), numeric(p))
  quantile_intercept <- uniroot(
    function(a) mean(pnorm((a - y) / h)) - tau, range(y), tol = 1e-12
  )$root
  quantile_null <- c(quantile_intercept, numeric(p))
  lambda_fraction <- 0.20
  lambda_ls <- lambda_fraction * max(abs(ls_gradient(ls_null)[-1]))
  lambda_quantile <- lambda_fraction * max(abs(quantile_gradient(quantile_null)[-1]))
  ## ---- end c3-tuning

  ## ---- c3-proximal-gradient
  # eq:c3-soft [3.24]  对斜率施加软阈值。
  soft <- function(value, threshold) sign(value) * pmax(abs(value) - threshold, 0)  # eq:c3-soft [3.24]

  # 仅存非零斜率；第一列是解释变量下标 j，截距不在选择轨迹中。
  sparse_slopes <- function(beta) {
    j <- which(beta[-1] != 0)
    cbind(j = j, beta = beta[j + 1L])
  }

  proximal_gradient <- function(beta, loss, gradient, lambda, alpha,
                                backtracking = FALSE, tol = 1e-8,
                                maxit = 10000L, record_selection = FALSE) {
    current_loss <- loss(beta)
    objective <- numeric(maxit + 1L)
    objective[1] <- current_loss + lambda * sum(abs(beta[-1]))  # eq:c3-lasso [3.1]：首项是第 0 次迭代的含惩罚目标。
    selection <- if (record_selection) vector("list", maxit + 1L) else NULL
    if (record_selection) selection[[1L]] <- sparse_slopes(beta)
    previous_alpha <- NA_real_
    rejected <- 0L
    for (k in seq_len(maxit + 1L)) {  # 算法 3.1 第 2 行／3.2 第 3 行：已有 k-1 次接受更新。
      g <- gradient(beta)  # 算法 3.1 第 3 行／3.2 第 4 行：当前点只算一次梯度。
      # eq:c3-backtrack [3.36]：算法 3.2 第 5–13 行。下一轮沿用接受值。
      # 目标值相减时允许舍入误差；固定步长直接使用 1/L。
      repeat {
        # eq:c3-update [3.16]：算法 3.1 第 4 行／3.2 第 6 行。
        z <- beta - alpha * g
        candidate <- c(z[1], soft(z[-1], alpha * lambda))  # eq:c3-soft-piecewise [3.23]：算法 3.1 第 5 行／3.2 第 7 行。
        step <- candidate - beta
        candidate_loss <- loss(candidate)
        upper <- current_loss + sum(g * step) + sum(step^2) / (2 * alpha)  # eq:c3-backtrack [3.36]：算法 3.2 第 8 行的二次模型。
        rounding <- 8 * .Machine$double.eps * max(1, abs(current_loss))
        if (!backtracking || candidate_loss <= upper + rounding) break
        alpha <- alpha / 2  # 算法 3.2 第 9 行：减半后重算候选点。
        rejected <- rejected + 1L
        if (alpha < .Machine$double.eps) stop("Backtracking step underflow")
      }
      # eq:c3-mapping [3.31]：算法 3.1 第 6–9 行／3.2 第 14–17 行。
      mapping <- max(abs(step)) / alpha
      if (mapping <= tol) {
        return(list(beta = beta, iterations = k - 1L, mapping = mapping,
                    alpha = previous_alpha, rejected = rejected,
                    objective = objective[seq_len(k)],  # objective 有 k 项，含初值；最后一项与返回的 beta 配对。
                    selection = if (record_selection) selection[seq_len(k)] else NULL))
      }
      if (k > maxit) break  # 达到更新上限时终止，不记录本次试步。
      beta <- candidate  # 算法 3.1 第 13 行／3.2 第 21 行：正式接受。
      current_loss <- candidate_loss
      previous_alpha <- alpha
      objective[k + 1L] <- current_loss + lambda * sum(abs(beta[-1]))
      if (record_selection) selection[[k + 1L]] <- sparse_slopes(beta)
    }
    stop("Proximal gradient did not converge within ", maxit, " updates")
  }
  ## ---- end c3-proximal-gradient

  ## ---- c3-kkt-check
  # 分别计算截距、非零斜率和零斜率的违约量。
  kkt_residual <- function(beta, gradient, lambda) {  # eq:c3-kkt [3.4]
    g <- gradient(beta)
    slopes <- beta[-1]
    active <- slopes != 0
    max(abs(g[1]),  # eq:c3-kkt [3.4]
        abs(g[-1][active] + lambda * sign(slopes[active])),  # eq:c3-kkt-nonzero [3.5]
        pmax(abs(g[-1][!active]) - lambda, 0))  # eq:c3-kkt-zero [3.9]
  }
  ## ---- end c3-kkt-check

  ## ---- c3-fit-comparison
  models <- list(LS = list(loss = ls_loss, gradient = ls_gradient,
                           lambda = lambda_ls, L = L_ls, null = ls_null),
                 Median = list(loss = quantile_loss, gradient = quantile_gradient,
                               lambda = lambda_quantile, L = L_quantile,
                               null = quantile_null))
  beta_initial <- numeric(p + 1L)
  fits <- lapply(models, function(model) {
    list(Spectral = proximal_gradient(beta_initial, model$loss, model$gradient,
                                      model$lambda, 1 / model$L,
                                      record_selection = identical(model, models$LS)),
         Backtracking = proximal_gradient(beta_initial, model$loss, model$gradient,
                                          model$lambda, 1, backtracking = TRUE))
  })
  ## ---- end c3-fit-comparison

  ## ---- c3-validation
  # 中心差分检查包含截距的方向，以及单独的截距和一真一假斜率。
  direction <- c(1, cos(seq_len(p)))
  coordinates <- outer(seq_along(beta_initial), c(1, 4, 5), "==")
  directions <- cbind(direction / sqrt(sum(direction^2)), coordinates)
  gradient_error <- function(beta, loss, gradient) {
    epsilon <- 1e-5
    finite_difference <- apply(directions, 2, function(d) {
      (loss(beta + epsilon * d) - loss(beta - epsilon * d)) / (2 * epsilon)
    })
    max(abs(finite_difference - drop(crossprod(directions, gradient(beta)))))
  }
  support <- function(beta) which(beta[-1] != 0)
  for (name in names(models)) {
    model <- models[[name]]
    fixed <- fits[[name]]$Spectral
    back <- fits[[name]]$Backtracking
    stopifnot(abs(model$gradient(model$null)[1]) < 1e-10,
              identical(support(fixed$beta), support(back$beta)),
              max(abs(fixed$beta - back$beta)) < 1e-6,
              abs(tail(fixed$objective, 1) - tail(back$objective, 1)) < 1e-10)
    for (beta in list(beta_initial, fixed$beta, back$beta)) {
      stopifnot(gradient_error(beta, model$loss, model$gradient) < 1e-8)
    }
    for (fit in fits[[name]]) {
      stopifnot(all(is.finite(fit$objective)),
                all(diff(fit$objective) <= 1e-12 * max(1, fit$objective[1])),
                fit$mapping <= 1e-8,
                kkt_residual(fit$beta, model$gradient, model$lambda) <= 1.01e-8)
    }
  }
  ## ---- end c3-validation

  ## ---- c3-exports
  results <- do.call(rbind, lapply(names(models), function(name) {
    model <- models[[name]]
    do.call(rbind, lapply(names(fits[[name]]), function(method) {
      fit <- fits[[name]][[method]]
      selected <- support(fit$beta)
      data.frame(loss = name, method = method, lambda = model$lambda,
                 alpha = fit$alpha, updates = fit$iterations,
                 rejected = fit$rejected, objective = tail(fit$objective, 1),
                 mapping = fit$mapping,
                 kkt = kkt_residual(fit$beta, model$gradient, model$lambda),
                 FP = length(setdiff(selected, true_support)),
                 FN = length(setdiff(true_support, selected)),
                 support = paste(selected, collapse = ", "))
    }))
  }))
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
  rows <- with(results, sprintf(
    "%s & %s & %.5f & %.4f & %d & %.8f & $%.2f\\times 10^{-9}$ & %d & %d \\\\",
    ifelse(loss == "LS", "最小二乘", "光滑中位数"),
    ifelse(method == "Spectral", "谱步长", "回溯"),
    lambda, alpha, updates, objective, kkt / 1e-9, FP, FN
  ))
  writeLines(c(
    "\\begin{center}", "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{llrrrrrrr}", "\\toprule",
    paste0("损失 & 步长规则 & $\\lambda$ & 末步 $\\alpha$ & 更新 & 目标值",
           " & KKT 残差 & FP & FN \\\\"),
    "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\par\\smallskip",
    sprintf("真支撑集 $\\{%s\\}$（解释变量下标）。", paste(true_support, collapse = ", ")),
    "\\end{center}"
  ), file.path(res_dir, "lasso-results.tex"), useBytes = TRUE)
  cat(sprintf("L (LS) = %.8f, L bound (smoothed median) = %.8f\n", L_ls, L_quantile))
  print(results[, names(results) != "support"], row.names = FALSE)
  cat("真支撑集", paste(true_support, collapse = ", "), "\n")
  for (name in names(models)) {
    cat(name, "估计支撑集", results$support[results$loss == name &
                                           results$method == "Spectral"], "\n")
  }
  ## ---- end c3-exports

  ## ---- c3-selection-figure
  spectral_slopes <- rbind(beta_true[-1], fits$LS$Spectral$beta[-1],
                          fits$Median$Spectral$beta[-1])
  back_slopes <- rbind(fits$LS$Backtracking$beta[-1],
                       fits$Median$Backtracking$beta[-1])
  # 图注：左图为 5 个真支撑集变量。右图按两个模型的谱步长估计中
  # 较大的绝对斜率排序，取误选变量的前 5 个；同分取下标较小者。
  # 两面板按变量下标排列，各用自己的纵轴尺度。空心圆为回溯结果。
  magnitude <- pmax(abs(spectral_slopes[2, ]), abs(spectral_slopes[3, ]))
  false_indices <- setdiff(which(magnitude > 0), true_support)
  ranked <- false_indices[order(-magnitude[false_indices], false_indices)]
  shown_false <- sort(head(ranked, 5L))
  cat("图中误选变量", paste(shown_false, collapse = ", "), "\n")
  colors <- c("#3B4149", "#2268A3", "#B55328")
  draw_slopes <- function(indices, include_truth, title) {
    series <- if (include_truth) 1:3 else 2:3
    offsets <- if (include_truth) c(-0.22, 0, 0.22) else c(0, -0.11, 0.11)
    positions <- seq_along(indices)
    plot(NA, xlim = c(0.7, max(1, length(indices)) + 0.3),
         ylim = extendrange(c(0, spectral_slopes[series, indices]), f = 0.10),
         xaxt = "n", main = title, xlab = "Predictor index", ylab = "Slope")
    axis(1, at = positions, labels = indices)
    abline(h = 0, col = "#B8BFC6")
    for (i in series) {
      if (!length(indices)) break
      values <- spectral_slopes[i, indices]
      x <- positions + offsets[i]
      segments(x, 0, x, values, col = colors[i], lwd = 1.2)
      points(x, values, col = colors[i], pch = 16, cex = 0.55)
      if (i > 1L) {
        points(x, back_slopes[i - 1L, indices],
               col = colors[i], pch = 1, cex = 0.90)
      }
    }
  }
  pdf(file.path(fig_dir, "lasso-selection.pdf"), width = 7.2, height = 3.6)
  layout(matrix(c(1, 1, 2, 3), nrow = 2, byrow = TRUE),
         widths = c(3.2, 4), heights = c(0.35, 3.25))
  par(mar = rep(0, 4))
  plot.new()
  legend("center", horiz = TRUE, bty = "n", cex = 0.82,
         legend = c("Truth", "LS spectral", "Median spectral", "Backtracking"),
         col = c(colors, "#3B4149"), pch = c(16, 16, 16, 1))
  par(mar = c(4, 4.1, 2, 0.7), mgp = c(2.55, 0.65, 0), cex.axis = 0.82)
  draw_slopes(true_support, include_truth = TRUE, "True predictors")
  draw_slopes(shown_false, include_truth = FALSE, "Largest false positives")
  invisible(dev.off())
  ## ---- end c3-selection-figure

  ## ---- c3-orthogonal-lasso
  ## ---- c3-soft-relationship
  lambda_orthogonal <- 0.6
  # eq:c3-orthogonal-ols [3.26]  横轴遍历任意 OLS 斜率，不生成观测数据。
  ols_slope <- sort(unique(c(seq(-3, 3, length.out = 601), -lambda_orthogonal,
                             lambda_orthogonal)))
  # eq:c3-orthogonal-solution [3.29]  正交设计下的 Lasso 斜率。
  # eq:c3-soft-piecewise [3.23]  对 OLS 斜率施加软阈值 lambda。
  lasso_slope <- sign(ols_slope) * pmax(abs(ols_slope) - lambda_orthogonal, 0)
  stopifnot(all(lasso_slope[abs(ols_slope) <= lambda_orthogonal] == 0),
            max(abs(lasso_slope - ifelse(ols_slope > lambda_orthogonal,
              ols_slope - lambda_orthogonal, ifelse(ols_slope < -lambda_orthogonal,
              ols_slope + lambda_orthogonal, 0)))) < 1e-12)
  ## ---- end c3-soft-relationship

  pdf(file.path(fig_dir, "orthogonal-lasso.pdf"), width = 5.6, height = 3.6)
  par(mar = c(4.6, 5.2, 0.8, 0.8), mgp = c(3.0, 0.65, 0))
  plot(ols_slope, lasso_slope, type = "n", xlim = c(-3, 3), ylim = c(-3, 3),
       xlab = expression(hat(beta)[1]^OLS), ylab = expression(hat(beta)[1]^Lasso),
       xaxt = "n", xaxs = "i")
  axis(1, at = c(-3, -2, -1, 0, 1, 2, 3))
  mtext(expression(-lambda), side = 1, at = -lambda_orthogonal, line = 1.5)
  mtext(expression(lambda), side = 1, at = lambda_orthogonal, line = 1.5)
  abline(h = 0, col = "#B8BFC6")
  abline(v = c(-lambda_orthogonal, lambda_orthogonal), col = "#8B949D", lty = 3)
  abline(a = 0, b = 1, col = "#2268A3", lty = 2, lwd = 1.5)
  lines(ols_slope, lasso_slope, col = "#B55328", lwd = 2.4)
  legend("topleft", expression(OLS, Lasso~~(lambda == 0.6)),
         col = c("#2268A3", "#B55328"), lty = c(2, 1), lwd = c(1.5, 2.4), bty = "n")
  invisible(dev.off())
  ## ---- end c3-orthogonal-lasso

  ## ---- c3-lasso-step-comparison
  ## ---- c3-demo-tuning
  L_ls <- max(eigen(tcrossprod(X) / n, symmetric = TRUE, only.values = TRUE)$values)
  ls_null <- c(mean(y), numeric(p))
  lambda_ls <- 0.2 * max(abs(ls_gradient(ls_null)[-1]))
  beta_initial <- numeric(p + 1L)
  ## ---- end c3-demo-tuning

  ## ---- c3-demo-fits
  small_alpha <- 0.01
  step_tolerance <- 1e-8
  # eq:c3-mapping [3.31]  两种步长均以 ||(beta - candidate) / alpha||_inf 停止。
  step_fits <- list(
    small = proximal_gradient(beta_initial, ls_loss, ls_gradient, lambda_ls,
                              small_alpha, tol = step_tolerance, record_selection = TRUE),
    spectral = proximal_gradient(beta_initial, ls_loss, ls_gradient, lambda_ls,
                                 1 / L_ls, tol = step_tolerance, record_selection = TRUE)
  )
  ## ---- end c3-demo-fits
  stopifnot(identical(step_fits$spectral, fits$LS$Spectral),
            step_fits$spectral$iterations == 444L)
  stopifnot(small_alpha < 1 / L_ls, step_fits$spectral$alpha == 1 / L_ls,
            step_fits$small$objective[1] == step_fits$spectral$objective[1],
            max(abs(step_fits$small$beta - step_fits$spectral$beta)) < 1e-6,
            abs(tail(step_fits$small$objective, 1) -
                tail(step_fits$spectral$objective, 1)) < 1e-10)
  for (fit in step_fits) {
    stopifnot(length(fit$objective) == fit$iterations + 1L,
              length(fit$selection) == length(fit$objective),
              nrow(fit$selection[[1]]) == 0L,
              identical(tail(fit$selection, 1)[[1]], sparse_slopes(fit$beta)),
              all(is.finite(fit$objective)),
              all(diff(fit$objective) <= 1e-12 * max(1, fit$objective[1])),
              fit$mapping <= step_tolerance)
    # 每帧还原全部 p 个斜率，再独立核验它确实来自同一次软阈值更新。
    # 未存的坐标必须严格为零；不按显示精度舍入，也不另设选择阈值。
    beta_frame <- beta_initial
    for (k in seq_along(fit$selection)) {
      frame <- fit$selection[[k]]
      stopifnot(ncol(frame) == 2L, all(frame[, 2] != 0),
                all(frame[, 1] >= 1 & frame[, 1] <= p),
                !anyDuplicated(frame[, 1]))
      if (k > 1L) {
        z <- beta_frame - fit$alpha * ls_gradient(beta_frame)
        beta_frame <- c(z[1], soft(z[-1], fit$alpha * lambda_ls))
      }
      stopifnot(identical(frame, sparse_slopes(beta_frame)),
                abs(ls_loss(beta_frame) + lambda_ls * sum(abs(beta_frame[-1])) -
                    fit$objective[k]) < 1e-12)
    }
    cat(sprintf("LS alpha=%.12g: %d updates, objective %.12f -> %.12f, mapping %.3g\n",
                fit$alpha, fit$iterations, fit$objective[1], tail(fit$objective, 1),
                fit$mapping))
  }
  ## ---- end c3-lasso-step-comparison

  ## ---- c3-lasso-step-exports
  loss_limits <- range(step_fits$small$objective, step_fits$spectral$objective)
  max_iteration <- max(step_fits$small$iterations, step_fits$spectral$iterations)
  ticks <- c(0, 1, 5, 20, 100, 500, 2500)
  ticks <- ticks[ticks <= max_iteration]
  step_colors <- c("#B55328", "#2268A3")
  pdf(file.path(fig_dir, "lasso-step-demo.pdf"), width = 5.6, height = 3.6)
  par(mar = c(4, 4, 0.8, 0.8), mgp = c(2.55, 0.65, 0))
  plot(NA, xlim = log1p(c(0, max_iteration)), ylim = loss_limits, xaxt = "n",
       xlab = "Iteration (log1p scale)", ylab = "Lasso objective")
  axis(1, at = log1p(ticks), labels = ticks)
  for (i in seq_along(step_fits)) {
    fit <- step_fits[[i]]
    iterations <- seq.int(0, fit$iterations)
    lines(log1p(iterations), fit$objective, col = step_colors[i], lwd = 2, lty = i)
    points(log1p(fit$iterations), tail(fit$objective, 1), col = step_colors[i], pch = 16)
  }
  legend("topright", c(expression(alpha == 0.01), expression(alpha == 1 / L)),
         col = step_colors, lwd = 2, lty = 1:2, bty = "n")
  invisible(dev.off())

  # loss 和 selection 同步包含 k = 0；空初始帧写成 []。
  # selection[k] = [[j, beta_j], ...] 仅存非零斜率，j = 1,...,p。
  number_json <- function(values) paste(sprintf("%.17g", values), collapse = ",")
  selection_json <- function(frames) {
    paste0("[", paste(vapply(frames, function(frame) {
      pairs <- sprintf("[%d,%.17g]", as.integer(frame[, 1]), frame[, 2])
      paste0("[", paste(pairs, collapse = ","), "]")
    }, character(1)), collapse = ","), "]")
  }
  fit_json <- function(fit) {
    paste0('{"alpha":', sprintf("%.17g", fit$alpha), ',"loss":[',
           number_json(fit$objective), '],"selection":', selection_json(fit$selection), "}")
  }
  selection_limits <- extendrange(c(beta_true[-1], unlist(lapply(step_fits, function(fit) {
    unlist(lapply(fit$selection, function(frame) frame[, 2]))
  }))), f = 0.08)
  writeLines(enc2utf8(c(
    '{"lossLabel":"Lasso 目标值","iterationScale":"log1p","tolerance":1e-8,',
    paste0('"selection":{"p":', p, ',"trueSupport":[', number_json(true_support),
           '],"trueBeta":[', number_json(beta_true[true_support + 1L]),
           '],"ylim":[', number_json(selection_limits), ']},'),
    paste0('"small":', fit_json(step_fits$small), ","),
    paste0('"spectral":', fit_json(step_fits$spectral), "}")
  )), file.path(res_dir, "lasso-step-demo.json"), useBytes = TRUE)
  ## ---- end c3-lasso-step-exports

  ## ---- c3-lasso-step-selection-snapshot
  pdf(file.path(fig_dir, "lasso-step-selection.pdf"), width = 7.2, height = 4.2)
  par(mfrow = c(2, 1), mar = c(3.4, 4.1, 2, 0.8), mgp = c(2.3, 0.65, 0),
      cex.axis = 0.8)
  for (i in seq_along(step_fits)) {
    fit <- step_fits[[i]]
    selected <- support(fit$beta)
    TP <- length(intersect(selected, true_support))
    FP <- length(setdiff(selected, true_support))
    FN <- length(setdiff(true_support, selected))
    plot(NA, xlim = c(1, p), ylim = selection_limits, xaxs = "i", xaxt = "n",
         xlab = "Predictor index j (all 1100 slopes)", ylab = "Slope",
         main = sprintf("%s: k = %d; TP = %d, FP = %d, FN = %d",
                        names(step_fits)[i], fit$iterations, TP, FP, FN))
    axis(1, at = c(1, 200, 400, 600, 800, 1000, p))
    abline(h = 0, col = "#B8BFC6")
    segments(true_support, 0, true_support, beta_true[true_support + 1L],
             col = "#3B4149", lwd = 3)
    points(true_support, beta_true[true_support + 1L], col = "#3B4149", pch = 1)
    segments(selected, 0, selected, fit$beta[selected + 1L],
             col = step_colors[i], lwd = 1.5)
    points(selected, fit$beta[selected + 1L], col = step_colors[i], pch = 16, cex = 0.65)
    legend("topright", c("Truth", "Lasso"), col = c("#3B4149", step_colors[i]),
           pch = c(1, 16), lwd = c(3, 1.5), bty = "n", cex = 0.8)
  }
  invisible(dev.off())
  ## ---- end c3-lasso-step-selection-snapshot

  ## ---- c3-sparse-data
  # 例 3.4：独立新样本；不覆盖例 3.2 的 n、p、X、y 或 lambda。
  stopifnot(requireNamespace("Matrix", quietly = TRUE))
  sparse_seed <- 20261215L
  set.seed(sparse_seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
  sparse_n <- 300L
  sparse_p <- 5000L
  sparse_rows <- unlist(replicate(sparse_p, sample.int(sparse_n, 10L), simplify = FALSE))
  sparse_values <- unlist(replicate(sparse_p, {
    values <- rnorm(5L)
    values <- c(values, -values)  # 每列严格保留 10 个非零值，配对保证列和为零。
    values * sqrt(sparse_n / sum(values^2))
  }, simplify = FALSE))
  sparse_X <- Matrix::sparseMatrix(
    i = c(seq_len(sparse_n), sparse_rows),
    j = c(rep.int(1L, sparse_n), rep(seq_len(sparse_p) + 1L, each = 10L)),
    x = c(rep.int(1, sparse_n), sparse_values), dims = c(sparse_n, sparse_p + 1L))
  sparse_true_support <- c(3L, 121L, 1008L, 2507L, 4999L)
  sparse_beta_true <- numeric(sparse_p + 1L)
  sparse_beta_true[1] <- 1
  sparse_beta_true[sparse_true_support + 1L] <- c(2, -1.7, 1.4, -1.1, 0.9)
  sparse_y <- as.numeric(sparse_X %*% sparse_beta_true) + rnorm(sparse_n, sd = 0.65)
  ## ---- end c3-sparse-data

  ## ---- c3-sparse-losses
  sparse_loss <- function(beta) {  # eq:ols-objective [1.47]
    u <- sparse_y - as.numeric(sparse_X %*% beta)
    mean(u^2) / 2
  }
  sparse_gradient <- function(beta) {  # eq:c3-ls-gradient [3.2]
    u <- sparse_y - as.numeric(sparse_X %*% beta)
    as.numeric(Matrix::crossprod(sparse_X, -u)) / sparse_n
  }
  ## ---- end c3-sparse-losses

  ## ---- c3-sparse-curvature
  # eq:c3-dual-gram [3.34]  仅将 300 x 300 的对偶 Gram 阵转为稠密阵。
  sparse_spectral_curvature <- function() {  # eq:c3-dual-gram [3.34]
    max(eigen(as.matrix(Matrix::tcrossprod(sparse_X) / sparse_n),
              symmetric = TRUE, only.values = TRUE)$values)
  }
  # eq:c3-trace-bound [3.35]  包括截距列；Matrix 仅做存储及矩阵运算。
  sparse_trace_curvature <- function() sum(sparse_X * sparse_X) / sparse_n  # eq:c3-trace-bound [3.35]
  sparse_L <- sparse_spectral_curvature()
  sparse_M <- sparse_trace_curvature()
  sparse_null <- c(mean(sparse_y), numeric(sparse_p))
  sparse_null_threshold <- max(abs(sparse_gradient(sparse_null)[-1]))
  sparse_lambda <- 0.2 * sparse_null_threshold
  sparse_initial <- numeric(sparse_p + 1L)
  ## ---- end c3-sparse-curvature

  # 独立检查 Gram 对角线之和、原始列平方和、列和与压缩存储密度。
  sparse_gram <- as.matrix(Matrix::tcrossprod(sparse_X) / sparse_n)
  sparse_column_squares <- c(sparse_n, colSums(matrix(sparse_values^2, nrow = 10L)))
  sparse_column_sums <- colSums(matrix(sparse_values, nrow = 10L))
  sparse_nnz <- length(sparse_X@x)
  sparse_density <- sparse_nnz / prod(dim(sparse_X))
  stopifnot(inherits(sparse_X, "dgCMatrix"),
            identical(diff(sparse_X@p), c(sparse_n, rep.int(10L, sparse_p))),
            all(sparse_X@x != 0), max(abs(sparse_column_sums)) < 1e-12,
            max(abs(sparse_column_squares - sparse_n)) < 1e-10,
            abs(sum(diag(sparse_gram)) - sparse_M) < 1e-9,
            abs(sum(sparse_column_squares) / sparse_n - sparse_M) < 1e-9,
            abs(sparse_M - 5001) < 1e-9, sparse_M >= sparse_L,
            abs(sparse_gradient(sparse_null)[1]) < 1e-12)

  ## ---- c3-sparse-fits
  sparse_tolerance <- 1e-6
  sparse_maxit <- 150000L
  # 迭代核心见例 3.2；三次调用显式给出步长，均记录每次接受更新。
  sparse_fits <- list(
    Spectral = proximal_gradient(sparse_initial, sparse_loss, sparse_gradient,
      sparse_lambda, 1 / sparse_L, tol = sparse_tolerance, maxit = sparse_maxit,
      record_selection = TRUE),
    Trace = proximal_gradient(sparse_initial, sparse_loss, sparse_gradient,
      sparse_lambda, 1 / sparse_M, tol = sparse_tolerance, maxit = sparse_maxit,
      record_selection = TRUE),
    Backtracking = proximal_gradient(sparse_initial, sparse_loss, sparse_gradient,
      sparse_lambda, 1, backtracking = TRUE, tol = sparse_tolerance, maxit = sparse_maxit,
      record_selection = TRUE)
  )
  ## ---- end c3-sparse-fits
  for (method in names(sparse_fits)) {
    cat(sprintf("Sparse recorded %s: %d updates; mapping %.3g; alpha %.10g; rejected %d\n",
                method, sparse_fits[[method]]$iterations, sparse_fits[[method]]$mapping,
                sparse_fits[[method]]$alpha, sparse_fits[[method]]$rejected))
  }

  ## ---- c3-curvature-preprocessing
  # 计时不包括数据生成、lambda 调参及上面的动画记录。
  timing_batches <- 3L
  preprocessing_warmups <- 1L
  preprocessing_repetitions <- c(Spectral = 5L, Trace = 100L)
  curvature_functions <- list(Spectral = sparse_spectral_curvature, Trace = sparse_trace_curvature)
  preprocessing_times <- lapply(names(curvature_functions), function(method) {
    calculate <- curvature_functions[[method]]
    for (i in seq_len(preprocessing_warmups)) invisible(calculate())
    repeats <- preprocessing_repetitions[[method]]
    do.call(rbind, lapply(seq_len(timing_batches), function(batch) {
      elapsed <- system.time({
        for (i in seq_len(repeats)) invisible(calculate())
      }, gcFirst = FALSE)[["elapsed"]]
      data.frame(phase = "preprocessing", method = method, batch = batch,
                 repetitions = repeats, elapsed_ms = elapsed * 1000,
                 ms_per_run = elapsed * 1000 / repeats)
    }))
  })
  preprocessing_times <- do.call(rbind, preprocessing_times)
  ## ---- end c3-curvature-preprocessing

  ## ---- c3-curvature-benchmark
  benchmark_tolerance <- sparse_tolerance
  benchmark_maxit <- sparse_maxit
  benchmark_alpha <- c(Spectral = 1 / sparse_L, Trace = 1 / sparse_M, Backtracking = 1)
  benchmark_solve <- function(method) {
    proximal_gradient(sparse_initial, sparse_loss, sparse_gradient, sparse_lambda,
                      benchmark_alpha[[method]], backtracking = method == "Backtracking",
                      tol = sparse_tolerance, maxit = sparse_maxit, record_selection = FALSE)
  }
  solver_warmups <- 1L
  solver_repetitions <- 3L
  benchmark_fits <- list()
  solver_times <- list()
  for (method in names(benchmark_alpha)) {
    cat("Sparse curvature benchmark:", method, "(warmup and 3 timed solves)\n")
    for (i in seq_len(solver_warmups)) invisible(benchmark_solve(method))
    for (batch in seq_len(solver_repetitions)) {
      elapsed <- system.time({ fit <- benchmark_solve(method) }, gcFirst = FALSE)[["elapsed"]]
      stopifnot(identical(fit$beta, sparse_fits[[method]]$beta),
                identical(fit$objective, sparse_fits[[method]]$objective),
                identical(fit$iterations, sparse_fits[[method]]$iterations),
                is.null(fit$selection))
      solver_times[[length(solver_times) + 1L]] <- data.frame(
        phase = "solver", method = method, batch = batch, repetitions = 1L,
        elapsed_ms = elapsed * 1000, ms_per_run = elapsed * 1000)
    }
    benchmark_fits[[method]] <- sparse_fits[[method]]
  }
  solver_times <- do.call(rbind, solver_times)
  timing_raw <- rbind(preprocessing_times, solver_times)
  ## ---- end c3-curvature-benchmark

  ## ---- c3-curvature-validation
  reference <- benchmark_fits$Spectral
  for (fit in benchmark_fits) {
    stopifnot(length(fit$objective) == fit$iterations + 1L,
              length(fit$selection) == length(fit$objective),
              nrow(fit$selection[[1L]]) == 0L,
              identical(tail(fit$selection, 1)[[1]], sparse_slopes(fit$beta)),
              fit$objective[1] == reference$objective[1],
              all(is.finite(fit$objective)),
              all(diff(fit$objective) <= 1e-12 * max(1, fit$objective[1])),
              fit$mapping <= sparse_tolerance,
              kkt_residual(fit$beta, sparse_gradient, sparse_lambda) <= 1.01 * sparse_tolerance,
              identical(support(fit$beta), support(reference$beta)),
              max(abs(fit$beta - reference$beta)) < 1e-4,
              abs(tail(fit$objective, 1) - tail(reference$objective, 1)) < 1e-10)
    for (frame in fit$selection) {
      stopifnot(ncol(frame) == 2L, all(frame[, 2] != 0),
                all(frame[, 1] >= 1 & frame[, 1] <= sparse_p), !anyDuplicated(frame[, 1]))
    }
  }
  # 原有四个拟合与例 3.2 两步长演示仍使用原样本、原精度。
  stopifnot(fits$LS$Spectral$iterations == 444L,
            fits$LS$Backtracking$iterations == 193L,
            fits$Median$Spectral$iterations == 2838L,
            fits$Median$Backtracking$iterations == 548L,
            step_fits$small$iterations == 2508L,
            identical(step_fits$spectral, fits$LS$Spectral))
  ## ---- end c3-curvature-validation

  ## ---- c3-curvature-exports
  benchmark_results <- do.call(rbind, lapply(names(benchmark_fits), function(method) {
    fit <- benchmark_fits[[method]]
    selected <- support(fit$beta)
    prep <- preprocessing_times$ms_per_run[preprocessing_times$method == method]
    solve <- solver_times$ms_per_run[solver_times$method == method]
    data.frame(method = method, n = sparse_n, p = sparse_p,
               nonzeros_per_predictor = 10L, nnz = sparse_nnz, density = sparse_density,
               selected_slopes = length(selected), model_density = length(selected) / sparse_p,
               lambda = sparse_lambda,
               tolerance = benchmark_tolerance, maxit = benchmark_maxit,
               L = sparse_L, M = sparse_M, alpha_initial = benchmark_alpha[[method]],
               alpha_final = fit$alpha,
               preprocessing_ms = if (length(prep)) median(prep) else 0,
               updates = fit$iterations, solver_ms = median(solve),
               total_ms = (if (length(prep)) median(prep) else 0) + median(solve),
               objective = tail(fit$objective, 1), mapping = fit$mapping,
               kkt = kkt_residual(fit$beta, sparse_gradient, sparse_lambda), rejected = fit$rejected,
               TP = length(intersect(selected, sparse_true_support)),
               FP = length(setdiff(selected, sparse_true_support)),
               FN = length(setdiff(sparse_true_support, selected)),
               support = paste(selected, collapse = ", "))
  }))
  rownames(benchmark_results) <- NULL
  write.csv(benchmark_results, file.path(res_dir, "curvature-benchmark.csv"), row.names = FALSE)
  write.csv(timing_raw, file.path(res_dir, "curvature-benchmark-timings.csv"), row.names = FALSE)

  cpu <- if (Sys.info()[["sysname"]] == "Darwin") {
    # 受限运行环境可能禁止查询芯片型号；此时明确报告平台，不猜测硬件。
    tryCatch(paste(system2("/usr/sbin/sysctl", c("-n", "machdep.cpu.brand_string"),
                          stdout = TRUE, stderr = FALSE), collapse = " "),
             warning = function(w) "", error = function(e) "")
  } else ""
  machine_description <- if (nzchar(cpu)) cpu else {
    paste(R.version$platform, Sys.info()[["machine"]], sep = " / ")
  }
  metadata <- c(cpu = if (nzchar(cpu)) cpu else "unavailable in restricted environment",
                platform = R.version$platform, system = Sys.info()[["sysname"]],
                release = Sys.info()[["release"]], architecture = Sys.info()[["machine"]],
                R = R.version.string, BLAS = unname(extSoftVersion()["BLAS"]),
                measuredAt = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                Matrix = as.character(utils::packageVersion("Matrix")),
                seed = as.character(sparse_seed), RNG = paste(RNGkind(), collapse = ", "),
                design = "300 x 5001 dgCMatrix including intercept; 10 nonzeros per predictor",
                normalization = "paired +/- normal; shuffled distinct rows; squared column norms n",
                nnz = as.character(sparse_nnz), density = sprintf("%.17g", sparse_density),
                predictorDensity = sprintf("%.17g", 10 / sparse_n),
                columnNormRange = paste(sprintf("%.17g", sqrt(range(sparse_column_squares))), collapse = ", "),
                maxAbsColumnSum = sprintf("%.17g", max(abs(sparse_column_sums))),
                diagonalTrace = sprintf("%.17g", sum(diag(sparse_gram))),
                trueIntercept = "1", trueSupport = paste(sparse_true_support, collapse = ","),
                trueBeta = "2,-1.7,1.4,-1.1,0.9", zeroSlopes = "4995", noiseSD = "0.65",
                nullThreshold = sprintf("%.17g", sparse_null_threshold),
                timingExclusions = "data generation; lambda tuning; validation; animation recording; exports",
                totalTiming = "median preprocessing plus median solver, not paired end-to-end timing",
                animationRecording = "one separate recorded solve per method; all accepted iterations")
  writeLines(c(paste(names(metadata), metadata, sep = ": "),
               sprintf("Preprocessing: %d warmups; %d batches; eigen %d or trace %d repetitions per batch.",
                       preprocessing_warmups, timing_batches, preprocessing_repetitions[1],
                       preprocessing_repetitions[2]),
               sprintf("Solver: %d full warmup; %d timed complete solves per method; no coefficient recording.",
                       solver_warmups, solver_repetitions),
               "Elapsed wall times measured with system.time(gcFirst = FALSE); medians in milliseconds.",
               "Backtracking preprocessing is 0 because it needs no curvature calculation; all line-search trials are in solver time.",
               "All benchmark checks passed: finite descending objective, mapping/KKT tolerance, common support and objective agreement."),
             file.path(res_dir, "curvature-benchmark-metadata.txt"))

  json_quote <- function(value) encodeString(enc2utf8(value), quote = '"')
  json_row <- function(frame, i) {
    values <- vapply(frame, function(column) {
      if (is.numeric(column)) sprintf("%.17g", column[i]) else json_quote(column[i])
    }, character(1))
    paste0("{", paste(paste0(json_quote(names(frame)), ":", values), collapse = ","), "}")
  }
  json_rows <- function(frame) paste0("[", paste(vapply(seq_len(nrow(frame)), function(i) {
    json_row(frame, i)
  }, character(1)), collapse = ","), "]")
  metadata_json <- paste0("{", paste(paste0(json_quote(names(metadata)), ":",
                                 json_quote(metadata)), collapse = ","), "}")
  history_json <- paste(vapply(names(benchmark_fits), function(method) {
    paste0(json_quote(method), ":[", number_json(benchmark_fits[[method]]$objective), "]")
  }, character(1)), collapse = ",")
  writeLines(paste0('{"metadata":', metadata_json,
    ',"preprocessingWarmups":', preprocessing_warmups,
    ',"preprocessingBatches":', timing_batches,
    ',"preprocessingRepetitions":{"Spectral":', preprocessing_repetitions[1],
    ',"Trace":', preprocessing_repetitions[2], '},"solverWarmups":', solver_warmups,
    ',"solverRepetitions":', solver_repetitions,
    ',"timingUnit":"ms","timingStatistic":"median",',
    '"recordSelection":false,"checksPassed":true,"results":', json_rows(benchmark_results),
    ',"rawTimings":', json_rows(timing_raw), ',"loss":{', history_json, '}}'),
    file.path(res_dir, "curvature-benchmark.json"), useBytes = TRUE)

  method_labels <- c(Spectral = "谱步长 $1/L$", Trace = "迹步长 $1/M$",
                     Backtracking = "回溯（初试 $1$）")
  benchmark_rows <- with(benchmark_results, sprintf(
    "%s & %.3f & %d & %.1f & %.8f & %d & %d & %d \\\\",
    method_labels[method], preprocessing_ms, updates, solver_ms, objective, TP, FP, FN))
  writeLines(c("\\begin{center}", "\\small", "\\setlength{\\tabcolsep}{4pt}",
    "\\begin{tabular}{lrrrrrrr}", "\\toprule",
    "规则 & 预处理/ms & 更新 & 求解/ms & 目标值 & TP & FP & FN \\\\",
    "\\midrule", benchmark_rows, "\\bottomrule", "\\end{tabular}",
    "\\end{center}",
    sprintf("同一模拟样本 $n=%d,p=%d$，零初值，$\\lambda=%.8f$，映射容差 $10^{-6}$，最多 $%d$ 次更新。", sparse_n, sparse_p, sparse_lambda, benchmark_maxit),
    sprintf("计算得 $L=%.8f$、$M=%.0f$；谱计算包含形成 $\\mathbf{X}\\mathbf{X}^{\\mathsf T}/n$ 及其特征值分解。", sparse_L, sparse_M),
    sprintf("预处理先预热 $%d$ 次，再各计 $%d$ 批；谱计算每批重复 $%d$ 次，迹计算每批重复 $%d$ 次，报告每批总毫秒除以重复数后的中位数。",
            preprocessing_warmups, timing_batches, preprocessing_repetitions[1], preprocessing_repetitions[2]),
    sprintf("求解先完整预热 $%d$ 次，再计 $%d$ 次完整运行的毫秒中位数；三种方法均关闭系数轨迹记录，均保留目标值历史。回溯无需曲率预处理，试步成本计入求解。",
            solver_warmups, solver_repetitions),
    paste0("本次实际计时环境：", machine_description, "，", R.version.string,
           "。平台信息由本次运行读取；不同运行负载下耗时会变化。")),
    file.path(res_dir, "curvature-benchmark.tex"), useBytes = TRUE)

  benchmark_colors <- c("#2f6f9f", "#c45b28", "#167c72")
  sparse_labels <- c("特征值步长", "迹步长", "回溯步长")
  sparse_selection_limits <- extendrange(c(sparse_beta_true[-1],
    unlist(lapply(sparse_fits, function(fit) {
      unlist(lapply(fit$selection, function(frame) frame[, 2]))
    }))), f = 0.08)
  sparse_runs_json <- vapply(seq_along(sparse_fits), function(i) {
    # fit_json 已包含 alpha、loss 和逐次更新的全部非零斜率。
    paste0('{"name":', json_quote(sparse_labels[i]), ',"color":',
           json_quote(benchmark_colors[i]), ',', substring(fit_json(sparse_fits[[i]]), 2L))
  }, character(1))
  writeLines(enc2utf8(paste0(
    '{"runs":[', paste(sparse_runs_json, collapse = ","),
    '],"tolerance":', number_json(sparse_tolerance),
    ',"iterationScale":"log1p","lossLabel":"Lasso 目标值",',
    '"selection":{"p":', sparse_p, ',"trueSupport":[', number_json(sparse_true_support),
    '],"trueBeta":[', number_json(sparse_beta_true[sparse_true_support + 1L]),
    '],"ylim":[', number_json(sparse_selection_limits), ']}}')),
    file.path(res_dir, "curvature-step-demo.json"), useBytes = TRUE)
  max_benchmark_iteration <- max(vapply(benchmark_fits, function(fit) fit$iterations, integer(1)))
  benchmark_ticks <- c(0, 1, 10, 100, 1000, 10000, max_benchmark_iteration)
  benchmark_ticks <- unique(benchmark_ticks[benchmark_ticks <= max_benchmark_iteration])
  pdf(file.path(fig_dir, "curvature-convergence.pdf"), width = 6.5, height = 3.8)
  par(mar = c(4, 4.1, 0.8, 0.8), mgp = c(2.55, 0.65, 0))
  plot(NA, xlim = log1p(c(0, max_benchmark_iteration)),
       ylim = range(unlist(lapply(benchmark_fits, function(fit) fit$objective))),
       xaxt = "n", xlab = "Iteration (log1p scale)", ylab = "Lasso objective")
  axis(1, at = log1p(benchmark_ticks), labels = benchmark_ticks)
  for (i in seq_along(benchmark_fits)) {
    fit <- benchmark_fits[[i]]
    lines(log1p(seq.int(0, fit$iterations)), fit$objective,
          col = benchmark_colors[i], lty = i, lwd = 2)
    points(log1p(fit$iterations), tail(fit$objective, 1),
           col = benchmark_colors[i], pch = 16)
  }
  abline(h = tail(reference$objective, 1), col = "#8B949D", lty = 3)
  legend("topright", c("Spectral 1/L", "Trace 1/M", "Backtracking from 1"),
         col = benchmark_colors, lty = 1:3, lwd = 2, bty = "n")
  mtext(sprintf("Final objective %.8f; mapping tolerance 1e-6", tail(reference$objective, 1)),
        side = 3, line = 0.05, cex = 0.75, adj = 0)
  invisible(dev.off())
  cat(sprintf("Sparse design: %d x %d; nnz=%d; density=%.8f; column norms [%.12f, %.12f]; max |column sum|=%.3g\n",
              sparse_n, sparse_p + 1L, sparse_nnz, sparse_density,
              sqrt(min(sparse_column_squares)), sqrt(max(sparse_column_squares)),
              max(abs(sparse_column_sums))))
  print(benchmark_results, row.names = FALSE)
  ## ---- end c3-curvature-exports
})
