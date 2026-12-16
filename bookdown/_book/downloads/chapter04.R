# 第四章：自足位置尺度模拟；仅依赖基础 R。
# 从项目根目录或 lecture 运行 Rscript R/chapter04.R（相应调整路径）。
local({
  sources <- unlist(lapply(sys.frames(), function(f) f$ofile))
  arg <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE))
  script <- c(rev(sources), arg)[1L]
  if (!file.exists(script)) script <- gsub('~+~', ' ', script, fixed = TRUE)
  script_dir <- dirname(normalizePath(script, mustWork = TRUE))
  root <- if (basename(script_dir) == 'R') dirname(script_dir) else script_dir
  fig <- file.path(root, 'figures', 'chapter04')
  res <- file.path(root, 'results', 'chapter04')
  dir.create(fig, recursive = TRUE, showWarnings = FALSE)
  dir.create(res, recursive = TRUE, showWarnings = FALSE)
  ## ---- c4-data
  set.seed(20261217, kind = 'Mersenne-Twister', normal.kind = 'Inversion')
  n <- 240L; p <- 320L
  # eq:c4-sim-design [4.17] 有界且未作样本标准化。
  X <- cbind(1, matrix(sample(c(-1, 1), n * p, replace = TRUE), n, p))
  b <- numeric(p + 1L); b[1] <- 0.5
  b[c(1, 3, 5) + 1L] <- c(2, -1.8, 1.6)
  gamma <- numeric(p + 1L); gamma[1] <- 2
  gamma[c(7, 11) + 1L] <- 0.85
  sigma <- drop(X %*% gamma)  # >= 2 - 0.85 - 0.85 = 0.3
  y <- drop(X %*% b) + sigma * rnorm(n)
  h <- 0.5
  lambda_mean <- 0.25; lambda_quantile <- 0.045
  tolerance <- 1e-3
  beta_initial <- numeric(p + 1L)
  # eq:c4-sim-truth [4.20]
  truth <- list(Mean = b, Q10 = b + qnorm(0.1) * gamma,
                Q90 = b + qnorm(0.9) * gamma)
  ## ---- end c4-data

  ## ---- c4-loss-gradient
  mean_loss <- function(beta) mean((y - drop(X %*% beta))^2) / 2
  mean_gradient <- function(beta) drop(crossprod(X, drop(X %*% beta) - y)) / n
  # eq:c4-sim-smooth [4.6]
  quantile_loss <- function(beta, tau) {
    r <- y - drop(X %*% beta)
    mean(r * (tau - pnorm(-r / h)) + h * dnorm(r / h))
  }
  # eq:c4-sim-gradient [4.8]
  quantile_gradient <- function(beta, tau) {
    drop(crossprod(X, pnorm((drop(X %*% beta) - y) / h) - tau)) / n
  }
  ## ---- end c4-loss-gradient

  ## ---- c4-solver
  soft <- function(z, threshold) sign(z) * pmax(abs(z) - threshold, 0)
  sparse_slopes <- function(beta) {
    j <- which(beta[-1L] != 0)
    cbind(j = j, beta = beta[j + 1L])
  }
  proximal_gradient <- function(loss, gradient, lambda, alpha,
                                backtracking = FALSE, record = FALSE,
                                tol = tolerance, maxit = 100000L) {
    beta <- beta_initial
    value <- loss(beta)
    objective <- value + lambda * sum(abs(beta[-1L]))
    selection <- if (record) list(sparse_slopes(beta)) else NULL
    steps <- numeric(0); rejected <- 0L
    for (k in seq_len(maxit + 1L)) {
      g <- gradient(beta)
      # alg:c4-proximal-gradient 回溯下一轮重新放大试探步，失败则减半。
      trial <- if (backtracking && k > 1L) 2 * alpha else alpha
      repeat {
        z <- beta - trial * g
        # eq:c4-sim-update [4.10] 截距不惩罚。
        candidate <- c(z[1L], soft(z[-1L], trial * lambda))
        delta <- candidate - beta
        candidate_value <- loss(candidate)
        upper <- value + sum(g * delta) + sum(delta^2) / (2 * trial)
        rounding <- 16 * .Machine$double.eps * max(1, abs(value))
        # eq:c4-sim-backtrack [4.11]
        if (!backtracking || candidate_value <= upper + rounding) break
        trial <- trial / 2; rejected <- rejected + 1L
        if (trial < .Machine$double.eps) stop('Step underflow')
      }
      # eq:c4-sim-stop [4.12] 在旧点检验，不存未接受试步。
      mapping <- max(abs(delta)) / trial
      if (mapping <= tol) return(list(beta = beta, iterations = k - 1L,
        mapping = mapping, objective = objective, selection = selection,
        alpha = if (length(steps)) tail(steps, 1L) else trial,
        steps = steps, rejected = rejected))
      if (k > maxit) stop(sprintf(
        'Maximum iterations: mapping=%.9g, alpha=%.9g, objective=%.9g',
        mapping, trial, tail(objective, 1)))
      beta <- candidate; value <- candidate_value; alpha <- trial
      objective[k + 1L] <- value + lambda * sum(abs(beta[-1L]))
      steps[k] <- alpha
      if (record) selection[[k + 1L]] <- sparse_slopes(beta)
    }
  }
  ## ---- end c4-solver

  ## ---- c4-calls
  # eq:c4-sim-L [4.15] n x n 对偶 Gram 阵。
  gram <- tcrossprod(X) / n
  L_mean <- max(eigen(gram, symmetric = TRUE, only.values = TRUE)$values)
  L <- dnorm(0) / h * L_mean
  M <- dnorm(0) / h * sum(X^2) / n
  q10_loss <- function(beta) quantile_loss(beta, 0.1)
  q10_gradient <- function(beta) quantile_gradient(beta, 0.1)
  q90_loss <- function(beta) quantile_loss(beta, 0.9)
  q90_gradient <- function(beta) quantile_gradient(beta, 0.9)
  mean_fit <- proximal_gradient(mean_loss, mean_gradient, lambda_mean, 1 / L_mean)
  low_fit <- proximal_gradient(q10_loss, q10_gradient, lambda_quantile, 1 / L)
  # 三步长动画只比较 tau=0.9，三者共享同一个真值。
  step_fits <- list(
    Spectral = proximal_gradient(q90_loss, q90_gradient, lambda_quantile, 1 / L,
                                record = TRUE),
    Trace = proximal_gradient(q90_loss, q90_gradient, lambda_quantile, 1 / M,
                             record = TRUE),
    Backtracking = proximal_gradient(q90_loss, q90_gradient, lambda_quantile, 8,
                                    backtracking = TRUE, record = TRUE))
  fits <- list(Mean = mean_fit, Q10 = low_fit, Q90 = step_fits$Spectral)
  ## ---- end c4-calls

  # 独立检验：中心差分不用梯度公式；完整坐标及密集方向，在零点和终点检验。
  loss_list <- list(mean_loss, q10_loss, q90_loss)
  gradient_list <- list(mean_gradient, q10_gradient, q90_gradient)
  errors <- numeric(3L)
  for (i in 1:3) {
    for (at in list(beta_initial, fits[[i]]$beta)) {
      eps <- 1e-5
      fd <- vapply(seq_len(p + 1L), function(j) {
        d <- numeric(p + 1L); d[j] <- eps
        (loss_list[[i]](at + d) - loss_list[[i]](at - d)) / (2 * eps)
      }, numeric(1))
      errors[i] <- max(errors[i], abs(fd - gradient_list[[i]](at)))
      d <- cos(seq_len(p + 1L)); d <- d / sqrt(sum(d^2))
      directional <- (loss_list[[i]](at + eps*d) - loss_list[[i]](at - eps*d))/(2*eps)
      errors[i] <- max(errors[i], abs(directional - sum(d * gradient_list[[i]](at))))
    }
  }
  kkt <- function(beta, gradient, lambda) {
    g <- gradient(beta); active <- beta[-1L] != 0
    max(abs(g[1L]), abs(g[-1L][active] + lambda * sign(beta[-1L][active])),
        pmax(abs(g[-1L][!active]) - lambda, 0))
  }
  all_fits <- c(fits[1:2], step_fits)
  all_gradients <- c(gradient_list[1:2], rep(list(q90_gradient), 3L))
  penalties <- c(lambda_mean, rep(lambda_quantile, 4L))
  checks <- do.call(rbind, lapply(seq_along(all_fits), function(i) {
    f <- all_fits[[i]]
    data.frame(fit = names(all_fits)[i], iterations = f$iterations,
      mapping = f$mapping, KKT = kkt(f$beta, all_gradients[[i]], penalties[i]),
      largest_objective_increase = max(diff(f$objective)))
  }))
  stopifnot(min(sigma) >= 0.3 - 1e-12, n < p, max(errors) < 1e-8,
    all(checks$mapping <= tolerance), all(checks$KKT <= 1.1 * tolerance),
    all(checks$largest_objective_increase <= 1e-12))
  reference <- step_fits$Spectral
  objective_spread <- diff(range(vapply(step_fits, function(f) tail(f$objective, 1), numeric(1))))
  coefficient_spread <- max(vapply(step_fits, function(f) max(abs(f$beta-reference$beta)), numeric(1)))
  stopifnot(objective_spread < 1e-3, coefficient_spread < 0.1)

  # 固定独立测试设计阵；误差针对各自的未平滑真条件均值/分位函数。
  set.seed(20261218, kind = 'Mersenne-Twister', normal.kind = 'Inversion')
  Xtest <- cbind(1, matrix(sample(c(-1, 1), 4000L * p, replace = TRUE), 4000L, p))
  result <- do.call(rbind, lapply(names(fits), function(name) {
    f <- fits[[name]]; target <- truth[[name]]
    selected <- which(f$beta[-1L] != 0); support <- which(target[-1L] != 0)
    data.frame(Model = name, Lambda = if (name == 'Mean') lambda_mean else lambda_quantile,
      TP = length(intersect(selected, support)), FP = length(setdiff(selected, support)),
      FN = length(setdiff(support, selected)),
      L2 = sqrt(sum((f$beta-target)^2)),
      Function_RMSE = sqrt(mean(drop(Xtest %*% (f$beta-target))^2)),
      Iterations = f$iterations, Objective = tail(f$objective, 1L))
  }))
  steps_result <- do.call(rbind, lapply(names(step_fits), function(name) {
    f <- step_fits[[name]]
    data.frame(Method = name, Iterations = f$iterations, Final_alpha = f$alpha,
      Min_alpha = min(f$steps), Max_alpha = max(f$steps), Rejected = f$rejected,
      Objective = tail(f$objective, 1L), Mapping = f$mapping)
  }))
  write.csv(result, file.path(res, 'model-comparison.csv'), row.names = FALSE)
  write.csv(steps_result, file.path(res, 'step-comparison.csv'), row.names = FALSE)
  write.csv(checks, file.path(res, 'validation.csv'), row.names = FALSE)
  write.csv(data.frame(j = 0:p, Mean_truth = b, Q10_truth = truth$Q10,
    Q90_truth = truth$Q90, Mean_fit = mean_fit$beta, Q10_fit = low_fit$beta,
    Q90_fit = reference$beta), file.path(res, 'coefficients.csv'), row.names = FALSE)
  write.csv(data.frame(y = y, sigma = sigma, X), file.path(res, 'simulation-data.csv'), row.names = FALSE)
  saveRDS(list(X = X, y = y, sigma = sigma, truth = truth, fits = fits,
    steps = step_fits, h = h, lambda = c(lambda_mean, lambda_quantile),
    tolerance = tolerance), file.path(res, 'simulation.rds'))

  # 基础 R JSON，保留每一步的全部非零斜率；不抽帧、不截断路径。
  num <- function(x) paste(sprintf('%.17g', x), collapse = ',')
  quote_json <- function(x) encodeString(enc2utf8(x), quote = '"')
  selection_json <- function(frames) paste0('[', paste(vapply(frames, function(frame) {
    paste0('[', paste(sprintf('[%d,%.17g]', as.integer(frame[,1]), frame[,2]), collapse=','), ']')
  }, character(1)), collapse=','), ']')
  labels <- c('谱步长', '迹步长', '回溯'); colors <- c('#2f6f9f','#ba6331','#17806d')
  runs <- vapply(seq_along(step_fits), function(i) {
    f <- step_fits[[i]]
    stopifnot(length(f$objective) == length(f$selection), nrow(f$selection[[1]]) == 0L)
    paste0('{"name":', quote_json(labels[i]), ',"color":', quote_json(colors[i]),
      ',"alpha":',num(f$alpha),',"alphaHistory":[',num(f$steps),'],"loss":[',
      num(f$objective),'],"selection":',selection_json(f$selection),'}')
  }, character(1))
  support <- which(truth$Q90[-1L] != 0)
  limits <- extendrange(c(truth$Q90[-1L], unlist(lapply(step_fits, function(f)
    unlist(lapply(f$selection, function(frame) frame[,2]))))), f = 0.08)
  writeLines(paste0('{"runs":[',paste(runs,collapse=','),'],"tau":0.9,',
    '"tolerance":',num(tolerance),',"iterationScale":"log1p",',
    '"lossLabel":"平滑分位 Lasso 目标值 (tau=0.9)","selection":{"p":',p,
    ',"trueSupport":[',num(support),'],"trueBeta":[',num(truth$Q90[support+1L]),
    '],"ylim":[',num(limits),']}}'), file.path(res,'curvature-step-demo.json'), useBytes=TRUE)

  # 所有静态图与动画均读取上面同一次拟合结果。
  pdf(file.path(fig,'model-comparison.pdf'), width=8, height=4.3)
  par(mfrow=c(1,2), mar=c(4,4,2,1))
  shown <- c(1,3,5,7,11)
  matplot(shown, cbind(b[shown+1],truth$Q10[shown+1],truth$Q90[shown+1]),
    type='b', pch=c(1,2,3), col=colors, lty=2, xlab='Variable j', ylab='Coefficient',
    main='Truth (open) and fitted (solid)', ylim=c(-2.6,2.6))
  matpoints(shown, cbind(mean_fit$beta[shown+1],low_fit$beta[shown+1],reference$beta[shown+1]),
    pch=c(16,17,15), col=colors)
  abline(h=0,col='grey70'); legend('topright',c('Mean','tau=0.1','tau=0.9'),col=colors,lty=1,bty='n',cex=.8)
  barplot(t(as.matrix(result[,c('TP','FP','FN')])), beside=TRUE, col=c('#17806d','#ba6331','grey60'),
    names.arg=result$Model, ylab='Number of variables', main='Model-specific truth')
  legend('topright',c('TP','FP','FN'),fill=c('#17806d','#ba6331','grey60'),bty='n')
  dev.off()
  pdf(file.path(fig,'curvature-step-comparison.pdf'),width=8,height=5.7)
  par(mfrow=c(2,2),mar=c(4,4,2,1))
  plot(NA,xlim=c(0,log1p(max(steps_result$Iterations))),ylim=range(unlist(lapply(step_fits, function(f) f$objective))),
    xlab='log(1 + iteration)',ylab='Objective',main='Same tau=0.9 objective')
  for(i in seq_along(step_fits)) lines(log1p(seq_along(step_fits[[i]]$objective)-1L),step_fits[[i]]$objective,col=colors[i])
  legend('topright',names(step_fits),col=colors,lty=1,bty='n',cex=.8)
  for(i in seq_along(step_fits)) {
    plot(1:p, step_fits[[i]]$beta[-1],pch=16,cex=.55,col=colors[i],ylim=limits,
      xlab='Variable j',ylab='Coefficient',main=names(step_fits)[i])
    points(support,truth$Q90[support+1],pch=4,cex=1.3); abline(h=0,col='grey70')
  }
  dev.off()
  # 直接可 input 的真实数值表；不比较不同损失的 objective 大小。
  table_lines <- c('\\begin{tabular}{lrrrrrr}', '\\toprule',
    '模型 & $\\lambda$ & TP & FP & FN & 系数误差 & 函数误差\\\\', '\\midrule',
    vapply(seq_len(nrow(result)), function(i) with(result[i,],
      sprintf('%s & %.3f & %d & %d & %d & %.4f & %.4f\\\\',Model,Lambda,TP,FP,FN,L2,Function_RMSE)),character(1)),
    '\\bottomrule','\\end{tabular}')
  writeLines(table_lines,file.path(res,'model-comparison.tex'))
  writeLines(c('\\begin{tabular}{lrrrr}', '\\toprule',
    '方法 & 更新次数 & 最后步长 & 目标值 & 映射范数\\\\','\\midrule',
    vapply(seq_len(nrow(steps_result)),function(i) with(steps_result[i,],
      sprintf('%s & %d & %.6f & %.8f & %.2e\\\\',Method,Iterations,Final_alpha,Objective,Mapping)),character(1)),
    '\\bottomrule','\\end{tabular}'),file.path(res,'step-comparison.tex'))
  writeLines(c(sprintf('n=%d, p=%d; seed=20261217; test seed=20261218; test n=4000',n,p),
    sprintf('h=%.6f; tolerance=%.2e; minimum scale=%.17g',h,tolerance,min(sigma)),
    sprintf('L=%.17g; M=%.17g; M/L=%.9f',L,M,M/L),
    sprintf('coordinate/directional gradient errors: %s',num(errors)),
    sprintf('step final objective spread=%.17g; max coefficient spread=%.17g',objective_spread,coefficient_spread),
    'All gradient, descent, KKT, mapping and common-objective checks passed.',
    'No tuning on truth. One preselected seed and fixed penalties; this is not a Monte Carlo selection rate.',
    capture.output(sessionInfo())),file.path(res,'validation.txt'))
  print(result); print(steps_result); print(checks)
})
