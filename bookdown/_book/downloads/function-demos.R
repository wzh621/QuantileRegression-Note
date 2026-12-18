# 小例子调用四章脚本中原有的函数定义。运行本文件不会运行完整模拟。
# Rscript lecture/R/function-demos.R [输出目录]
entry <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
if (!file.exists(entry)) entry <- gsub("~+~", " ", entry, fixed = TRUE)
script_path <- normalizePath(entry, mustWork = TRUE)
script_dir <- dirname(script_path)
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[1L] else file.path(script_dir, "demo-output")
dir.create(output, recursive = TRUE, showWarnings = FALSE)

# 只加载命名函数定义。三、四章的定义包在各自的 local({...}) 内。
read_functions <- function(path, env) {
  definitions <- as.list(parse(path, keep.source = FALSE))
  is_call <- function(expr, name) is.call(expr) && identical(expr[[1L]], as.name(name))
  for (expr in definitions) {
    members <- if (is_call(expr, "local") && is_call(expr[[2L]], "{"))
      as.list(expr[[2L]])[-1L] else list(expr)
    for (member in members) {
      if (is_call(member, "<-") && is.symbol(member[[2L]]) &&
          is_call(member[[3L]], "function")) eval(member, envir = env)
    }
  }
}

if (FALSE) {
## demo c1-risk 01
y_small <- c(1, 2, 6)
print(c(risk_at_2 = risk_small(2), risk_at_mean = risk_small(mean(y_small))))
## end demo

## demo c1-upper 01
upper_y <- c(1, 2, 6)
M_upper <- 4
base <- 6
theta <- 4.5
print(c(risk = risk_upper(theta), gradient_at_base = grad_upper(base),
        upper_at_theta = U_upper(theta, base)))
## end demo

## demo c1-loss-models 01
# 同一个系数向量，观察各损失的标量输出。
X <- cbind(1, c(-1, 0, 1))
y <- c(0, 1, 2)
X_b <- X_p <- X
y_b <- c(0, 0, 1)
y_p <- y
beta <- c(0, 0)
print(round(c(ols = ols_loss(beta), normal = normal_loss(beta, sigma2 = 1),
              logistic = logistic_loss(beta), poisson = poisson_loss(beta)), 6))
## end demo

## demo c2-kernels 02
u <- c(-0.5, 0, 0.5)
tau <- 0.75
h <- 0.5
# 每组函数都以相同的 u、tau、h 计算损失、一阶导、二阶导。
print(rho(u, tau))
for (kernel in c("gaussian", "uniform", "triangular", "epanechnikov", "biweight", "logistic")) {
  suffix <- paste0("_", kernel)
  fun <- if (kernel == "gaussian") c("ell", "ell_prime", "ell_second") else
    paste0(c("ell", "prime", "second"), suffix)
  cat("\n", kernel, "\n", sep = "")
  print(round(cbind(u = u,
    loss = get(fun[1L])(u, tau, h),
    first = get(fun[2L])(u, tau, h),
    second = get(fun[3L])(u, h)), 6))
}
## end demo

## demo c2-empirical 02
y <- c(0, 1, 3, 4)
tau <- 0.5
# 次微分区间含 0，所以 theta=2 是最优点之一。
print(emp_subgradient(theta = 2, y = y, tau = tau))
print(emp_min_set(y = y, tau = tau))
## end demo

## demo c2-matrix 02
X <- cbind(1, c(-1, 0, 1))
y <- c(0, 1, 2)
beta <- c(0, 0)
tau <- h <- 0.5
print(round(qr_objective(beta, X, y, tau, h), 6))
print(round(qr_gradient(beta, X, y, tau, h), 6))
print(round(qr_hessian(beta, X, y, h), 6))
## end demo

## demo c2-smooth 02
X <- cbind(1, c(-1, 0, 1))
y <- c(0, 1, 2)
fit <- smooth_qr(X, y, tau = 0.5, h = 0.5)
print(fit[c("beta", "L", "alpha", "iterations", "converged", "grad_norm")])
print(round(c(initial = fit$path[1], final = tail(fit$path, 1)), 6))
stopifnot(fit$converged, length(fit$path) == fit$iterations + 1L)
## end demo

## demo c2-median 02
X_demo <- cbind(1, c(-1, 0, 1))
y <- c(0, 1, 2)
h_demo <- 0.7
tau_demo <- 0.5
tol_demo <- 1e-6
fit <- median_gd(y, alpha = 1)
print(names(fit))
print(round(tail(fit$beta, 1), 6))
print(round(c(initial = fit$loss[1], final = tail(fit$loss, 1)), 6))
## end demo

## demo c3-core 03
X <- cbind(1, c(-1, 1))
y <- c(-1, 3)
n <- nrow(X)
tau <- h <- 0.5
beta <- c(0, 0)
print(c(ls_loss = ls_loss(beta), ls_gradient(beta)))
print(c(quantile_loss = quantile_loss(beta), quantile_gradient(beta)))
print(soft(c(-2, -0.2, 0, 2), threshold = 0.5))
print(sparse_slopes(c(1, 0, -2)))
## end demo

## demo c3-proximal 03
X <- cbind(1, c(-1, 1))
y <- c(-1, 3)
n <- nrow(X)
# 初试 alpha=4 过大。回溯减半后再进行软阈值更新。
fit <- proximal_gradient(c(0, 0), ls_loss, ls_gradient,
  lambda = 0.5, alpha = 4, backtracking = TRUE, record_selection = TRUE)
print(fit)
print(kkt_residual(fit$beta, ls_gradient, lambda = 0.5))
stopifnot(fit$rejected > 0L, fit$iterations == 1L,
          all.equal(fit$beta, c(1, 1.5)), length(fit$objective) == fit$iterations + 1L)
## end demo

## demo c3-curvature 03
sparse_X <- Matrix::Matrix(cbind(1, c(-1, 1)), sparse = TRUE)
sparse_n <- nrow(sparse_X)
print(c(L = sparse_spectral_curvature(), M = sparse_trace_curvature()))
## end demo

## demo c4-core 04
X <- cbind(1, c(-1, 0, 1))
y <- c(0, 1, 2)
n <- nrow(X)
h <- 0.5
beta <- c(0, 0)
print(round(c(mean_loss = mean_loss(beta), mean_gradient(beta)), 6))
print(round(quantile_loss(beta, tau = 0.5), 6))
print(round(quantile_gradient(beta, tau = 0.5), 6))
print(soft(c(-2, 0.2, 2), threshold = 0.5))
print(sparse_slopes(c(1, 0, -2)))
## end demo

## demo c4-tau 04
# 两个斜率：第一个进入均值，第二个只影响尺度。
b <- c(0.5, 2, 0)
gamma <- c(2, 0, 0.85)
print(round(rbind(mean = b, Q10 = b + qnorm(0.1) * gamma,
                  Q90 = b + qnorm(0.9) * gamma), 6))
## end demo

## demo c4-proximal 04
X <- cbind(1, c(-1, 0, 1))
y <- c(-1, 1, 3)
n <- nrow(X)
h <- 0.5
beta_initial <- c(0, 0)
# 用实际平滑分位损失。选择较大的初试步长来观察拒绝次数。
loss <- function(beta) quantile_loss(beta, tau = 0.5)
gradient <- function(beta) quantile_gradient(beta, tau = 0.5)
fit <- proximal_gradient(loss, gradient, lambda = 0.1, alpha = 8,
  backtracking = TRUE, record = TRUE, tol = 1e-6)
print(fit[c("beta", "iterations", "mapping", "alpha", "rejected")])
print(round(c(initial = fit$objective[1], final = tail(fit$objective, 1)), 6))
print(head(fit$steps, 4))
print(c(initial_selected = nrow(fit$selection[[1]])))
print(tail(fit$selection, 1)[[1]])
print(kkt(fit$beta, gradient, lambda = 0.1))
stopifnot(fit$mapping <= 1e-6, fit$rejected > 0L,
  length(fit$objective) == fit$iterations + 1L,
  length(fit$steps) == fit$iterations, length(fit$selection) == length(fit$objective))
## end demo

}

script <- readLines(script_path, encoding = "UTF-8", warn = FALSE)
starts <- grep("^## demo ", script)
ends <- which(script == "## end demo")
stopifnot(length(starts) == length(ends), all(starts < ends))
for (i in seq_along(starts)) {
  header <- strsplit(script[starts[i]], " ", fixed = TRUE)[[1L]]
  id <- header[3L]
  chapter <- header[4L]
  env <- new.env(parent = globalenv())
  read_functions(file.path(script_dir, paste0("chapter", chapter, ".R")), env)
  code <- script[seq.int(starts[i] + 1L, ends[i] - 1L)]
  output_lines <- tryCatch(capture.output(eval(parse(text = code), envir = env)),
    error = function(e) stop(sprintf("Demo %s failed: %s", id, conditionMessage(e))))
  writeLines(output_lines, file.path(output, paste0(id, ".txt")), useBytes = TRUE)
}
