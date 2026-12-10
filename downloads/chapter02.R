# 第二章：卷积平滑分位损失。只依赖基础 R；与第一章无共享函数。
# 从项目根目录运行 Rscript lecture/R/chapter02.R；或从 lecture 运行 Rscript R/chapter02.R。
# 公式以 eq:q-* 语义标签对应；代码块 markers 用于正文摘录与长期对应。
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
if (length(script)) {
  lecture_dir <- if (basename(script[1]) == "build.R") getwd() else dirname(dirname(normalizePath(script[1])))
} else {
  lecture_dir <- if (dir.exists("lecture/R")) "lecture" else "."
  lecture_dir <- normalizePath(lecture_dir)
}
fig_dir <- file.path(lecture_dir, "figures", "chapter02")
res_dir <- file.path(lecture_dir, "results", "chapter02")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261210)

## ---- c2-loss-functions
# eq:q-check [2.1], eq:q-gaussian [2.33], eq:q-derivatives [2.30]：每个函数只处理一个数学对象。
rho <- function(u, tau) u * (tau - (u < 0))
ell <- function(u, tau, h) {
  tau * u - u * pnorm(-u / h) + h * dnorm(u / h)
}
ell_prime <- function(u, tau, h) tau - pnorm(-u / h)
ell_second <- function(u, h) dnorm(u / h) / h


## ---- c2-empirical-counts
# eq:q-empirical-subgradient [2.21]、eq:q-empirical-set [2.23]：示性函数的平均给出两个端点。
y_emp <- c(0, 1, 2, 4)
tau_emp <- c(0.5, 0.6)
emp_subgradient <- function(theta, y, tau) {
  c(left = mean(y < theta) - tau, right = mean(y <= theta) - tau)
}
emp_min_set <- function(y, tau) {
  stopifnot(length(y) > 0, all(is.finite(y)), tau > 0, tau < 1)
  knots <- sort(unique(y))
  admissible <- vapply(knots, function(theta) {
    interval <- emp_subgradient(theta, y, tau)
    interval[1] <= 0 && interval[2] >= 0
  }, logical(1))
  # 若两个折点之间斜率为零，整个区间都是最优解；重复值也可处理。
  setNames(range(knots[admissible]), c("lower", "upper"))
}
emp_sets <- t(vapply(tau_emp, function(tau) emp_min_set(y_emp, tau), numeric(2)))
print(data.frame(tau = tau_emp, lower = emp_sets[, 1], upper = emp_sets[, 2]))
stopifnot(all(emp_sets[1, ] == c(1, 2)), all(emp_sets[2, ] == c(2, 2)))

## ---- c2-empirical-tables
# 每个观测的左右斜率分别是 1(y_i < theta)-tau 与 1(y_i <= theta)-tau。
emp_detail <- do.call(rbind, lapply(tau_emp, function(tau) {
  do.call(rbind, lapply(c(0, 1, 1.5, 2, 4), function(theta) {
    data.frame(tau = tau, theta = theta, y = y_emp,
               below = as.integer(y_emp < theta), equal = as.integer(y_emp == theta),
               above = as.integer(y_emp > theta), loss = rho(y_emp - theta, tau),
               left = as.numeric(y_emp < theta) - tau,
               right = as.numeric(y_emp <= theta) - tau)
  }))
}))
emp_counts <- do.call(rbind, lapply(tau_emp, function(tau) {
  do.call(rbind, lapply(c(0, 1, 1.5, 2, 4), function(theta) {
    interval <- emp_subgradient(theta, y_emp, tau)
    data.frame(tau = tau, theta = theta, n_less = sum(y_emp < theta),
               n_equal = sum(y_emp == theta), n_greater = sum(y_emp > theta),
               risk = mean(rho(y_emp - theta, tau)),
               left = unname(interval[1]), right = unname(interval[2]))
  }))
}))
write.csv(emp_detail, file.path(res_dir, "empirical_contributions.csv"), row.names = FALSE)
write.csv(emp_counts, file.path(res_dir, "empirical_counts.csv"), row.names = FALSE)
write.csv(data.frame(tau = tau_emp, lower = emp_sets[, 1], upper = emp_sets[, 2]),
          file.path(res_dir, "empirical_minimizers.csv"), row.names = FALSE)
emp_rows <- with(emp_counts, sprintf("%.1f & %.1f & %d & %d & %.3f & %.2f & %.2f \\\\",
                                     tau, theta, n_less, n_less + n_equal, risk, left, right))
writeLines(c("\\begin{center}", "\\begin{tabular}{rrrrrrr}", "\\toprule",
             "$\\tau$ & $\\theta$ & $\\sum_i\\ind(y_i<\\theta)$ & $\\sum_i\\ind(y_i\\le\\theta)$ & $Q_n$ & $Q'_{n,-}$ & $Q'_{n,+}$ \\\\",
             "\\midrule", emp_rows, "\\bottomrule", "\\end{tabular}", "\\end{center}"),
           file.path(res_dir, "empirical_counts.tex"))
print(emp_counts, row.names = FALSE)

## ---- c2-check-loss-plot
pdf(file.path(fig_dir, "check-loss.pdf"), width = 7, height = 4.5)
par(mar = c(4.2, 4.8, 2, 1))
u_check <- seq(-3, 3, length.out = 601)
plot(u_check, rho(u_check, .25), type = "l", lwd = 2, col = "#2f6f9f",
     ylim = c(0, 2.4), xlab = expression(u == y - theta), ylab = expression(rho[tau](u)))
lines(u_check, rho(u_check, .5), col = "#167c72", lwd = 2, lty = 2)
lines(u_check, rho(u_check, .75), col = "#c45b28", lwd = 2, lty = 3)
points(0, 0, pch = 19)
legend("top", expression(tau == .25, tau == .5, tau == .75),
       col = c("#2f6f9f", "#167c72", "#c45b28"), lty = 1:3, lwd = 2, bty = "n")
dev.off()

## ---- c2-subgradient-geometry
pdf(file.path(fig_dir, "subgradient-geometry.pdf"), width = 10, height = 4.5)
par(mfrow = c(1, 2), mar = c(4.2, 4.8, 2.2, 1))
plot(u_check, abs(u_check), type = "l", lwd = 3, ylim = c(-3, 3.4),
     xlab = expression(u), ylab = expression(g(u)), main = expression(g(u) == abs(u)))
for (slope in c(-1, 0, 1)) abline(a = 0, b = slope, col = "#2f6f9f", lty = 2)
points(0, 0, pch = 19)
legend("top", expression(partialdiff * g(0) == group("[", list(-1, 1), "]")),
       bty = "n", cex = .9)
plot(u_check, rho(-u_check, .6), type = "l", lwd = 3, ylim = c(-1.8, 2.3),
     xlab = expression(theta), ylab = expression(phi[0](theta)),
     main = expression(phi[0](theta) == rho[0.6](-theta)))
for (slope in c(-.6, -.1, .4)) abline(a = 0, b = slope, col = "#c45b28", lty = 2)
points(0, 0, pch = 19)
legend("top", expression(partialdiff * phi[0](0) == group("[", list(-.6, .4), "]")),
       bty = "n", cex = .9)
dev.off()

## ---- c2-empirical-risk-plot
pdf(file.path(fig_dir, "empirical-check-loss.pdf"), width = 10, height = 4.5)
par(mfrow = c(1, 2), mar = c(4.2, 4.8, 2.2, 1))
theta_emp <- sort(unique(c(seq(-1, 5, length.out = 601), y_emp)))
for (j in seq_along(tau_emp)) {
  tau_now <- tau_emp[j]
  values <- vapply(theta_emp, function(theta) mean(rho(y_emp - theta, tau_now)), numeric(1))
  plot(theta_emp, values, type = "l", lwd = 2, col = "#2f6f9f", ylim = c(.4, 1.75),
       xlab = expression(theta), ylab = expression(Q[n](theta)),
       main = bquote(tau == .(tau_now)))
  points(y_emp, vapply(y_emp, function(theta) mean(rho(y_emp - theta, tau_now)), numeric(1)),
         pch = 19, col = "#2f6f9f")
  if (tau_now == .5) {
    segments(1, .625, 2, .625, col = "#167c72", lwd = 5)
    text(1.5, .625, expression(argmin * Q[n] == group("[", list(1, 2), "]")), pos = 1, cex = .8)
    text(1, .625, expression(0 %in% partialdiff * Q[n](1)), pos = 3, cex = .75)
    text(2, .625, expression(0 %in% partialdiff * Q[n](2)), pos = 4, cex = .75)
  } else {
    points(2, .6, pch = 19, col = "#167c72", cex = 1.3)
    text(2, .95, expression(partialdiff * Q[n](2) == group("[", list(-.1, .15), "]")),
         cex = .8)
    text(2, .6, expression(0 %in% partialdiff * Q[n](2)), pos = 1, cex = .8)
  }
}
dev.off()

## ---- c2-empirical-checks
# 差商与逐观测贡献的均值独立核对左右导数，不能在折点用中心差分替代。
emp_delta <- 1e-6
for (row in seq_len(nrow(emp_counts))) {
  record <- emp_counts[row, ]
  objective <- function(theta) mean(rho(y_emp - theta, record$tau))
  left_fd <- (objective(record$theta) - objective(record$theta - emp_delta)) / emp_delta
  right_fd <- (objective(record$theta + emp_delta) - objective(record$theta)) / emp_delta
  detail <- emp_detail[emp_detail$tau == record$tau & emp_detail$theta == record$theta, ]
  stopifnot(abs(left_fd - record$left) < 1e-8, abs(right_fd - record$right) < 1e-8,
            abs(mean(detail$left) - record$left) < 1e-12,
            abs(mean(detail$right) - record$right) < 1e-12,
            abs(mean(detail$loss) - record$risk) < 1e-12,
            record$n_less + record$n_equal + record$n_greater == length(y_emp))
}
stopifnot(abs(mean(rho(y_emp - 1.5, .5)) - .625) < 1e-12,
          abs(mean(rho(y_emp - 2, .6)) - .6) < 1e-12,
          all(emp_min_set(c(1, 1, 1, 3), .5) == c(1, 1)))
# 原子分布：tau=.5 唯一解0，tau=.75的最优集合为[0,2]。
atom_values <- c(0, 2)
atom_probs <- c(.75, .25)
atom_theta <- c(-1, 0, 1, 2, 3)
atom_checks <- do.call(rbind, lapply(c(.5, .75), function(tau) {
  do.call(rbind, lapply(atom_theta, function(theta) {
    data.frame(tau = tau, theta = theta,
               left = sum(atom_probs[atom_values < theta]) - tau,
               right = sum(atom_probs[atom_values <= theta]) - tau,
               risk = sum(atom_probs * rho(atom_values - theta, tau)))
  }))
}))
stopifnot(all(with(atom_checks, theta[left <= 0 & right >= 0 & tau == .5]) == 0),
          all(with(atom_checks, theta[left <= 0 & right >= 0 & tau == .75]) == c(0, 1, 2)))
write.csv(atom_checks, file.path(res_dir, "atomic_subgradients.csv"), row.names = FALSE)

## ---- c2-smoothed-hand
# eq:q-empirical-set [2.23]：样本最小化集合与 R 默认 type=7 插值不同。
y_small <- c(0, 1, 2, 4)
tau_small <- 0.5
sample_set <- c(lower = 1, upper = 2)
h_small <- 1
theta0 <- 1.5
u_small <- y_small - theta0
hand <- data.frame(y = y_small, residual = u_small,
                   loss = ell(u_small, tau_small, h_small),
                   score = pnorm(-u_small / h_small) - tau_small,
                   curvature = ell_second(u_small, h_small))
hand_score <- mean(hand$score)
hand_L <- dnorm(0) / h_small
hand_next <- theta0 - hand_score / hand_L
hand_root <- uniroot(function(a) mean(pnorm((a - y_small) / h_small)) -
                       tau_small, range(y_small) + c(-5, 5), tol = 1e-12)$root
write.csv(hand, file.path(res_dir, "hand_example.csv"), row.names = FALSE)

## ---- c2-scalar-checks
# eq:q-convolution [2.26]：数值积分检验闭式；非算法循环中逐次积分。
u_test <- c(-2, -0.4, 0, 0.7, 2)
tau_test <- 0.75
h_test <- 0.4
by_integral <- vapply(u_test, function(u) {
  integrate(function(z) rho(u + h_test * z, tau_test) * dnorm(z),
            -Inf, -u / h_test, rel.tol = 1e-10)$value +
    integrate(function(z) rho(u + h_test * z, tau_test) * dnorm(z),
              -u / h_test, Inf, rel.tol = 1e-10)$value
}, numeric(1))
closed_error <- max(abs(by_integral - ell(u_test, tau_test, h_test)))
delta <- 1e-5
first_fd <- (ell(u_test + delta, tau_test, h_test) -
               ell(u_test - delta, tau_test, h_test)) / (2 * delta)
second_fd <- (ell_prime(u_test + delta, tau_test, h_test) -
                ell_prime(u_test - delta, tau_test, h_test)) / (2 * delta)
first_error <- max(abs(first_fd - ell_prime(u_test, tau_test, h_test)))
second_error <- max(abs(second_fd - ell_second(u_test, h_test)))

## ---- c2-population-bias
# eq:q-normal-exact [2.47]：Y ~ N(0, sigma^2)，精确核卷积，不用 Monte Carlo 检验 O(h^2)。
sigma <- 1.5
tau_pop <- 0.75
q_pop <- sigma * qnorm(tau_pop)
h_grid <- c(0.4, 0.2, 0.1, 0.05, 0.025)
q_h <- sqrt(sigma^2 + h_grid^2) * qnorm(tau_pop)
score_q <- pnorm(q_pop / sqrt(sigma^2 + h_grid^2)) - tau_pop
root_coefficient <- q_pop / (2 * sigma^2)
score_coefficient <- -q_pop * dnorm(q_pop / sigma) / (2 * sigma^3)
population <- data.frame(h = h_grid, q = q_pop, q_h = q_h,
                         bias = q_h - q_pop,
                         bias_over_h2 = (q_h - q_pop) / h_grid^2,
                         root_limit = root_coefficient,
                         score = score_q,
                         score_over_h2 = score_q / h_grid^2,
                         score_limit = score_coefficient)
# eq:q-score-bound [2.40]：全局 |f'| 的上界 M = phi(1)/sigma^2。
M <- dnorm(1) / sigma^2
stopifnot(all(abs(score_q) <= M * h_grid^2 / 2 + 1e-14),
          abs(tail(population$bias_over_h2, 1) / root_coefficient - 1) < 1e-3,
          abs(tail(population$score_over_h2, 1) / score_coefficient - 1) < 1e-3)
pop_integral <- integrate(function(z) {
  pnorm((q_pop - 0.2 * z) / sigma) * dnorm(z)
}, -Inf, Inf, rel.tol = 1e-11)$value
pop_integral_error <- abs(pop_integral - pnorm(q_pop / sqrt(sigma^2 + 0.2^2)))
write.csv(population, file.path(res_dir, "population_bias.csv"), row.names = FALSE)

u_dense <- seq(-5, 5, length.out = 2001)
loss_gap <- ell(u_dense, tau_test, h_test) - rho(u_dense, tau_test)
loss_bound <- h_test / sqrt(2 * pi)  # eq:q-loss-sharp-bound [2.38] (Gaussian)
stopifnot(min(loss_gap) > -1e-12, max(loss_gap) <= loss_bound + 1e-12)

## ---- c2-matrix-functions
# eq:q-matrix-gradient [2.53], eq:q-matrix-hessian [2.54]：显式设计矩阵含截距。
qr_objective <- function(beta, X, y, tau, h) {
  mean(ell(y - drop(X %*% beta), tau, h))
}
qr_gradient <- function(beta, X, y, tau, h) {
  r <- y - drop(X %*% beta)
  drop(crossprod(X, pnorm(-r / h) - tau)) / nrow(X)
}
qr_hessian <- function(beta, X, y, h) {
  r <- y - drop(X %*% beta)
  crossprod(X, X * (dnorm(r / h) / h)) / nrow(X)
}
## ---- c2-smooth-gd
# eq:q-gd [2.57]：alpha=1/L；没有外部 QR 优化包，没有隐藏线搜索。
smooth_qr <- function(X, y, tau, h, maxit = 60000, tol = 1e-8) {
  lambda_max <- max(eigen(crossprod(X) / nrow(X), symmetric = TRUE,
                          only.values = TRUE)$values)
  L <- dnorm(0) * lambda_max / h
  if (L <= 0) stop("The design must have a nonzero column.")
  beta <- rep(0, ncol(X))
  path <- numeric(maxit + 1)
  path[1] <- qr_objective(beta, X, y, tau, h)
  for (iter in seq_len(maxit)) {
    g <- qr_gradient(beta, X, y, tau, h)
    if (sqrt(sum(g^2)) <= tol) break
    beta <- beta - g / L
    path[iter + 1] <- qr_objective(beta, X, y, tau, h)
  }
  used <- if (sqrt(sum(g^2)) <= tol) iter - 1 else iter
  final_g <- qr_gradient(beta, X, y, tau, h)
  list(beta = beta, L = L, alpha = 1 / L, iterations = used,
       converged = sqrt(sum(final_g^2)) <= tol,
       grad_norm = sqrt(sum(final_g^2)), path = path[seq_len(used + 1)])
}

## ---- c2-location-scale
# eq:q-location-scale [2.59]：保留原 note.R 的数据机制，仅缩小 n；使用自写算法。
n <- 600
x1 <- abs(rnorm(n))
x2 <- runif(n)
eps <- rnorm(n)
y <- 1 + x1 * eps + x2 * (eps - qnorm(0.75))
X <- cbind(intercept = 1, x1 = x1, x2 = x2)
tau_fit <- 0.75
h_fit <- 0.15
truth <- c(1, qnorm(tau_fit), qnorm(tau_fit) - qnorm(0.75))
fit <- smooth_qr(X, y, tau_fit, h_fit)
# optim 只作同目标数值基准，自写拟合不调用它。
benchmark <- optim(rep(0, ncol(X)), qr_objective, qr_gradient,
                   X = X, y = y, tau = tau_fit, h = h_fit,
                   method = "BFGS", control = list(reltol = 1e-15, maxit = 1000))
coefficients <- data.frame(term = colnames(X), population_unsmoothed = truth,
                           hand_GD = fit$beta, same_objective_BFGS = benchmark$par)
write.csv(coefficients, file.path(res_dir, "qr_coefficients.csv"), row.names = FALSE)

## ---- c2-matrix-checks
# 矩阵梯度及 Hessian 的中心差分检验，使用非最优点避免偶然抵消。
beta_test <- c(0.6, 0.2, -0.3)
p <- ncol(X)
g_fd <- numeric(p)
H_fd <- matrix(0, p, p)
for (j in seq_len(p)) {
  step <- rep(0, p)
  step[j] <- delta
  g_fd[j] <- (qr_objective(beta_test + step, X, y, tau_fit, h_fit) -
                qr_objective(beta_test - step, X, y, tau_fit, h_fit)) / (2 * delta)
  H_fd[, j] <- (qr_gradient(beta_test + step, X, y, tau_fit, h_fit) -
                  qr_gradient(beta_test - step, X, y, tau_fit, h_fit)) / (2 * delta)
}
gradient_error <- max(abs(g_fd - qr_gradient(beta_test, X, y, tau_fit, h_fit)))
hessian_error <- max(abs(H_fd - qr_hessian(beta_test, X, y, h_fit)))
H <- qr_hessian(beta_test, X, y, h_fit)
stopifnot(closed_error < 1e-7, first_error < 1e-7, second_error < 1e-7,
          gradient_error < 1e-7, hessian_error < 1e-7,
          pop_integral_error < 1e-9, fit$converged,
          max(diff(fit$path)) < 1e-10,
          min(eigen(H, symmetric = TRUE)$values) > -1e-12,
          max(eigen(H, symmetric = TRUE)$values) <= fit$L + 1e-12,
          abs(tail(fit$path, 1) - benchmark$value) < 1e-8, benchmark$convergence == 0)

## ---- c2-original-plots
# 重绘原图：严格指标在 u=0 为 0，平滑指标在 u=0 为 1/2。
pdf(file.path(fig_dir, "indicator.pdf"), width = 7, height = 4.8)
u <- seq(-1, 1, length.out = 1001)
plot(NA, xlim = c(-1, 1), ylim = c(0, 1), xlab = "Residual u",
     ylab = "Indicator / smoothed indicator")
segments(-1, 1, 0, 1, lwd = 3, col = "grey50")
segments(0, 0, 1, 0, lwd = 3, col = "grey50")
points(0, 1, pch = 1, col = "grey50")
points(0, 0, pch = 16, col = "grey50")
cols <- c("steelblue", "purple", "firebrick")
for (j in 1:3) lines(u, pnorm(-u / c(0.05, 0.1, 0.2)[j]), col = cols[j], lwd = 2)
legend("topright", c("h = 0 (strict indicator)", "h = 0.05", "h = 0.1", "h = 0.2"),
       col = c("grey50", cols), lwd = c(3, 2, 2, 2), bty = "n", cex = 0.8)
dev.off()

pdf(file.path(fig_dir, "loss_derivatives.pdf"), width = 9, height = 3.4)
par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
u <- seq(-1, 1, length.out = 1001)
plot(u, rho(u, 0.75), type = "l", lwd = 2, xlab = "u", ylab = "Loss", main = "tau = 0.75")
lines(u, ell(u, 0.75, 0.15), col = "steelblue", lwd = 2)
legend("topleft", c("Check", "Gaussian h=0.15"), col = c("black", "steelblue"),
       lty = 1, bty = "n", cex = 0.7)
plot(u, ell_prime(u, 0.75, 0.15), type = "l", col = "steelblue", lwd = 2,
     xlab = "u", ylab = "First derivative")
abline(h = 0, lty = 3)
plot(u, ell_second(u, 0.15), type = "l", col = "steelblue", lwd = 2,
     xlab = "u", ylab = "Second derivative")
dev.off()

pdf(file.path(fig_dir, "population_bias.pdf"), width = 7, height = 4.6)
plot(population$h, population$bias_over_h2, type = "b", pch = 16,
     xlab = "Bandwidth h", ylab = "(q_h - q) / h^2", col = "steelblue")
abline(h = root_coefficient, lty = 2)
legend("bottomleft", c("Exact normal convolution", "Asymptotic coefficient"),
       col = c("steelblue", "black"), lty = c(1, 2), bty = "n")
dev.off()

pdf(file.path(fig_dir, "qr_descent.pdf"), width = 7, height = 4.6)
plot(seq_along(fit$path) - 1, fit$path, type = "l", col = "steelblue", lwd = 2,
     xlab = "Gradient steps", ylab = "Mean smoothed check loss")
dev.off()

checks <- c(closed_form_max_error = closed_error, scalar_first_error = first_error,
            scalar_second_error = second_error, matrix_gradient_error = gradient_error,
            matrix_hessian_error = hessian_error, population_integral_error = pop_integral_error,
            hand_score = hand_score, hand_L = hand_L, hand_next = hand_next,
            hand_root = hand_root, gd_iterations = fit$iterations, gd_L = fit$L,
            gd_step = fit$alpha, gd_gradient_norm = fit$grad_norm,
            gd_initial_loss = fit$path[1], gd_final_loss = tail(fit$path, 1),
            max_loss_increment = max(diff(fit$path)),
            objective_gap_BFGS = tail(fit$path, 1) - benchmark$value,
            coefficient_gap_BFGS = max(abs(fit$beta - benchmark$par)))
write.csv(data.frame(check = names(checks), value = unname(checks)),
          file.path(res_dir, "checks.csv"), row.names = FALSE)
capture.output({
  cat("Seed: 20261210; base R only\n\n")
  print(checks, digits = 10)
  cat("\nHand example\n"); print(hand, digits = 8)
  cat("\nPopulation normal example\n"); print(population, digits = 8)
  cat("\nQR coefficients (truth is unsmoothed population target)\n")
  print(coefficients, digits = 9)
  cat("\nSession\n"); print(sessionInfo())
}, file = file.path(res_dir, "verification.txt"))
print(checks, digits = 8)
print(coefficients, digits = 8)
