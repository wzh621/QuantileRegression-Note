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
# eq:q-check [2.1], eq:q-gaussian [2.48], eq:q-derivatives [2.40]：每个函数只处理一个数学对象。
rho <- function(u, tau) u * (tau - (u < 0))  # eq:q-check [2.1]
ell <- function(u, tau, h) {  # eq:q-gaussian [2.48]
  tau * u - u * pnorm(-u / h) + h * dnorm(u / h)
}
ell_prime <- function(u, tau, h) tau - pnorm(-u / h)  # eq:q-gaussian-first [2.49]
ell_second <- function(u, h) dnorm(u / h) / h  # eq:q-gaussian-second [2.50]


## ---- c2-uniform-functions
# eq:q-uniform-stable [2.56], eq:q-uniform-loss [2.53], eq:q-uniform-first [2.54], eq:q-uniform-second [2.55].
# q=(1-|u/h|)_+；写成 rho 加非负修正，避免端点附近相消。
ell_uniform <- function(u, tau, h) {  # eq:q-uniform-stable [2.56]
  q <- pmax(0, 1 - abs(u / h))
  rho(u, tau) + h * q^2 / 4
}
prime_uniform <- function(u, tau, h) {  # eq:q-uniform-first [2.54]
  t <- u / h
  q <- pmax(0, 1 - abs(t))
  ifelse(t < 0, tau - 1 + q / 2, tau - q / 2)
}
second_uniform <- function(u, h) {  # eq:q-uniform-second [2.55]
  t <- abs(u / h)
  ifelse(t == 1, NA_real_, ifelse(t < 1, 1 / (2 * h), 0))
}

## ---- c2-triangular-functions
# eq:q-triangular-stable [2.62], eq:q-triangular-loss [2.59], eq:q-triangular-first [2.60], eq:q-triangular-second [2.61].
ell_triangular <- function(u, tau, h) {  # eq:q-triangular-stable [2.62]
  q <- pmax(0, 1 - abs(u / h))
  rho(u, tau) + h * q^3 / 6
}
prime_triangular <- function(u, tau, h) {  # eq:q-triangular-first [2.60]
  t <- u / h
  q <- pmax(0, 1 - abs(t))
  tail <- q^2 / 2
  ifelse(t < 0, tau - 1 + tail, tau - tail)
}
second_triangular <- function(u, h) pmax(0, 1 - abs(u / h)) / h  # eq:q-triangular-second [2.61]

## ---- c2-epanechnikov-functions
# eq:q-epanechnikov-stable [2.68], eq:q-epanechnikov-loss [2.65], eq:q-epanechnikov-first [2.66], eq:q-epanechnikov-second [2.67].
ell_epanechnikov <- function(u, tau, h) {  # eq:q-epanechnikov-stable [2.68]
  q <- pmax(0, 1 - abs(u / h))
  rho(u, tau) + h * q^3 * (4 - q) / 16
}
prime_epanechnikov <- function(u, tau, h) {  # eq:q-epanechnikov-first [2.66]
  t <- u / h
  q <- pmax(0, 1 - abs(t))
  tail <- q^2 * (3 - q) / 4
  ifelse(t < 0, tau - 1 + tail, tau - tail)
}
second_epanechnikov <- function(u, h) {  # eq:q-epanechnikov-second [2.67]
  q <- pmax(0, 1 - abs(u / h))
  3 * q * (2 - q) / (4 * h)
}

## ---- c2-biweight-functions
# eq:q-biweight-stable [2.74], eq:q-biweight-loss [2.71], eq:q-biweight-first [2.72], eq:q-biweight-second [2.73].
ell_biweight <- function(u, tau, h) {  # eq:q-biweight-stable [2.74]
  q <- pmax(0, 1 - abs(u / h))
  rho(u, tau) + h * q^4 * (10 - 6 * q + q^2) / 32
}
prime_biweight <- function(u, tau, h) {  # eq:q-biweight-first [2.72]
  t <- u / h
  q <- pmax(0, 1 - abs(t))
  tail <- q^3 * (20 - 15 * q + 3 * q^2) / 16
  ifelse(t < 0, tau - 1 + tail, tau - tail)
}
second_biweight <- function(u, h) {  # eq:q-biweight-second [2.73]
  q <- pmax(0, 1 - abs(u / h))
  15 * (q * (2 - q))^2 / (16 * h)
}

## ---- c2-logistic-functions
# eq:q-logistic-loss [2.76], eq:q-logistic-first [2.77], eq:q-logistic-second [2.78].
ell_logistic <- function(u, tau, h) {  # eq:q-logistic-loss [2.76]
  rho(u, tau) + h * log1p(exp(-abs(u / h)))
}
prime_logistic <- function(u, tau, h) tau - plogis(-u / h)  # eq:q-logistic-first [2.77]
second_logistic <- function(u, h) {  # eq:q-logistic-second [2.78]
  e <- exp(-abs(u / h))
  e / (h * (1 + e)^2)
}


## ---- c2-empirical-counts
# eq:q-empirical-subgradient [2.21]、eq:q-empirical-set [2.23]：示性函数的平均给出两个端点。
y_emp <- c(0, 1, 2, 4)
tau_emp <- c(0.5, 0.6)
emp_subgradient <- function(theta, y, tau) {  # eq:q-empirical-subgradient [2.21]
  c(left = mean(y < theta) - tau, right = mean(y <= theta) - tau)
}
emp_min_set <- function(y, tau) {  # eq:q-empirical-set [2.23]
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
    data.frame(tau = tau, theta = theta, F_left = mean(y_emp < theta),
               F_at = mean(y_emp <= theta),
               risk = mean(rho(y_emp - theta, tau)),
               left = unname(interval[1]), right = unname(interval[2]))
  }))
}))
write.csv(emp_detail, file.path(res_dir, "empirical_contributions.csv"), row.names = FALSE)
write.csv(emp_counts, file.path(res_dir, "empirical_counts.csv"), row.names = FALSE)
write.csv(data.frame(tau = tau_emp, lower = emp_sets[, 1], upper = emp_sets[, 2]),
          file.path(res_dir, "empirical_minimizers.csv"), row.names = FALSE)
emp_rows <- with(emp_counts, sprintf("%.1f & %.1f & %.2f & %.2f & %.3f & %.2f & %.2f \\\\",
                                     tau, theta, F_left, F_at, risk, left, right))
writeLines(c("\\begin{center}", "\\begin{tabular}{rrrrrrr}", "\\toprule",
             "$\\tau$ & $\\theta$ & $F_n(\\theta-)$ & $F_n(\\theta)$ & $Q_\\tau$ & $Q'_{\\tau,-}$ & $Q'_{\\tau,+}$ \\\\",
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
# eq:q-empirical-loss [2.20]、eq:q-gaussian [2.48]：两图使用同样本、分位水平与坐标轴。
h_emp <- 0.7
theta_emp <- sort(unique(c(seq(-1, 5, length.out = 601), y_emp)))
emp_risk <- function(theta, tau) mean(rho(y_emp - theta, tau))
emp_smooth_risk <- function(theta, tau) mean(ell(y_emp - theta, tau, h_emp))
emp_smooth_score <- function(theta, tau) mean(pnorm((theta - y_emp) / h_emp)) - tau
emp_smooth_roots <- vapply(tau_emp, function(tau) {
  uniroot(emp_smooth_score, range(y_emp) + c(-5, 5), tau = tau, tol = 1e-12)$root
}, numeric(1))
emp_comparison <- data.frame(
  tau = tau_emp, h = h_emp, original_left = emp_sets[, 1], original_right = emp_sets[, 2],
  original_loss = mapply(emp_risk, emp_sets[, 1], tau_emp), smoothed_root = emp_smooth_roots,
  smoothed_loss = mapply(emp_smooth_risk, emp_smooth_roots, tau_emp))
stopifnot(max(abs(mapply(emp_smooth_score, emp_smooth_roots, tau_emp))) < 1e-12)
write.csv(emp_comparison, file.path(res_dir, "empirical_smoothing_comparison.csv"), row.names = FALSE)
print(emp_comparison, digits = 12, row.names = FALSE)

plot_empirical <- function(filename, compare) {
  pdf(file.path(fig_dir, filename), width = 10, height = 4.5)
  par(mfrow = c(1, 2), mar = c(4.2, 4.8, 2.2, 1))
  for (j in seq_along(tau_emp)) {
    tau_now <- tau_emp[j]
    values <- vapply(theta_emp, emp_risk, numeric(1), tau = tau_now)
    plot(theta_emp, values, type = "l", lwd = 2, col = "#2f6f9f",
         xlim = c(-1, 5), ylim = c(.4, 1.75), xlab = expression(theta), ylab = "Average loss",
         main = bquote(tau == .(tau_now)))
    points(y_emp, vapply(y_emp, emp_risk, numeric(1), tau = tau_now),
           pch = 19, col = "#2f6f9f")
    best <- emp_sets[j, ]
    best_loss <- emp_comparison$original_loss[j]
    if (best[1] < best[2]) {
      segments(best[1], best_loss, best[2], best_loss, col = "#167c72", lwd = 4)
    }
    points(best, rep(best_loss, 2), pch = 19, col = "#167c72")
    if (compare) {
      lines(theta_emp, vapply(theta_emp, emp_smooth_risk, numeric(1), tau = tau_now),
            col = "#aa5028", lwd = 2, lty = 2)
      points(emp_smooth_roots[j], emp_comparison$smoothed_loss[j],
             pch = 18, col = "#aa5028", cex = 1.35)
      legend("top", c("Check loss", "Gaussian smoothing (h = 0.7)", "Check loss minimum",
                      "Smoothed minimum"), col = c("#2f6f9f", "#aa5028", "#167c72", "#aa5028"),
             lty = c(1, 2, NA, NA), pch = c(NA, NA, 19, 18), lwd = 2, bty = "n", cex = .8)
    } else {
      legend("top", c("Check loss", "Check loss minimum"), col = c("#2f6f9f", "#167c72"),
             lty = c(1, NA), pch = c(NA, 19), lwd = 2, bty = "n", cex = .8)
    }
  }
  invisible(dev.off())
}
plot_empirical("empirical-check-loss.pdf", compare = FALSE)
plot_empirical("empirical-smoothing-comparison.pdf", compare = TRUE)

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
            abs(record$F_left - record$tau - record$left) < 1e-12,
            abs(record$F_at - record$tau - record$right) < 1e-12)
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
y_small <- y_emp
tau_small <- tau_emp[1]
sample_set <- emp_min_set(y_small, tau_small)
h_small <- h_emp
theta0 <- 1.5
u_small <- y_small - theta0
hand <- data.frame(y = y_small, residual = u_small,
                   loss = ell(u_small, tau_small, h_small),
                   score = pnorm(-u_small / h_small) - tau_small,
                   curvature = ell_second(u_small, h_small))
hand_score <- mean(hand$score)
hand_L <- dnorm(0) / h_small
hand_next <- theta0 - hand_score / hand_L
hand_root <- emp_smooth_roots[1]
write.csv(hand, file.path(res_dir, "hand_example.csv"), row.names = FALSE)

## ---- c2-scalar-checks
# eq:q-convolution [2.36]：数值积分检验闭式；非算法循环中逐次积分。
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

## ---- c2-kernel-checks
# 独立原始密度；不使用闭式导数作积分被积函数。
kernel_names <- c("Gaussian", "Uniform", "Triangular", "Epanechnikov", "Biweight", "Logistic")
loss_functions <- list(ell, ell_uniform, ell_triangular, ell_epanechnikov, ell_biweight, ell_logistic)
first_functions <- list(ell_prime, prime_uniform, prime_triangular,
                        prime_epanechnikov, prime_biweight, prime_logistic)
second_functions <- list(ell_second, second_uniform, second_triangular,
                         second_epanechnikov, second_biweight, second_logistic)
densities <- list(dnorm, function(z) as.numeric(abs(z) < 1) / 2,
  function(z) pmax(0, 1 - abs(z)),
  function(z) 3 / 4 * pmax(0, 1 - z^2),
  function(z) 15 / 16 * pmax(0, 1 - z^2)^2,
  function(z) { e <- exp(-abs(z))
  e / (1 + e)^2 })
# 分割积分含密度折点0、支撑端点和损失折点-u/h。
# 在无穷区间也显式切出中心，避免极端残差将主要概率质量漏掉。
split_integral <- function(f, lower, upper, extra = numeric()) {
  cuts <- sort(unique(c(lower, upper, c(-40, -8, -1, 0, 1, 8, 40, extra)[
    c(-40, -8, -1, 0, 1, 8, 40, extra) > lower & c(-40, -8, -1, 0, 1, 8, 40, extra) < upper])))
  sum(vapply(seq_len(length(cuts) - 1), function(j) {
    integrate(f, cuts[j], cuts[j + 1], rel.tol = 1e-10,
              abs.tol = 1e-11, subdivisions = 1000)$value
  }, numeric(1)))
}
h_kernel <- 0.4
tau_kernel <- 0.75
# 包括精确端点、两侧邻点、三角核零点、远尾与极远尾。
t_kernel <- c(-1e4, -40, -8, -2, -1-1e-4, -1, -1+1e-4,
              -.5, -1e-4, 0, 1e-4, .5, 1-1e-4, 1, 1+1e-4, 2, 8, 40, 1e4)
expected_mu2 <- c(1, 1/3, 1/6, 1/5, 1/7, pi^2/3)
expected_max <- c(dnorm(0), .5, 1, .75, 15/16, .25)
kernel_checks <- do.call(rbind, lapply(seq_along(kernel_names), function(j) {
  density <- densities[[j]]
  loss <- loss_functions[[j]]
  first <- first_functions[[j]]
  second <- second_functions[[j]]
  bound <- if (j %in% 2:5) 1 else Inf
  mass <- split_integral(density, -bound, bound)
  mu2 <- split_integral(function(z) z^2 * density(z), -bound, bound)
  do.call(rbind, lapply(t_kernel, function(t) {
    u <- h_kernel * t
    quadrature <- split_integral(function(z) rho(u + h_kernel*z, tau_kernel) * density(z),
                                 -bound, bound, -t)
    cdf <- if (-t <= -bound) 0 else if (-t >= bound) 1 else
      split_integral(density, -bound, -t)
    # 相对局部步长在极远尾也保留有效数字，端点邻点则保持在同一光滑段。
    d <- h_kernel * 1e-7 * max(1, abs(t))
    fd1 <- (loss(u + d, tau_kernel, h_kernel) - loss(u - d, tau_kernel, h_kernel)) / (2*d)
    fd2 <- (first(u + d, tau_kernel, h_kernel) - first(u - d, tau_kernel, h_kernel)) / (2*d)
    s2 <- second(u, h_kernel)
    undefined <- j == 2 && abs(t) == 1
    stopifnot(is.na(s2) == undefined)
    data.frame(kernel = kernel_names[j], t = t, loss_error = abs(quadrature-loss(u,tau_kernel,h_kernel)),
      score_integral_error = abs(tau_kernel-cdf-first(u,tau_kernel,h_kernel)),
      first_fd_error = abs(fd1-first(u,tau_kernel,h_kernel)),
      second_fd_error = if (undefined) NA_real_ else abs(fd2-s2),
      density_second_error = if (undefined) NA_real_ else abs(density(t)/h_kernel-s2),
      mass_error = abs(mass-1), mu2_error = abs(mu2-expected_mu2[j]),
      maximum_error = abs(density(0)-expected_max[j]))
  }))
}))
# 均匀核端点只检验单侧差商；不可用中心差商定义二阶导数。
knot_checks <- do.call(rbind, lapply(c(-1, 1), function(t) {
  u <- h_kernel*t
  d <- h_kernel*1e-6
  first <- function(v) prime_uniform(v, tau_kernel, h_kernel)
  data.frame(t = t, left = (first(u)-first(u-d))/d,
             right = (first(u+d)-first(u))/d,
             expected_left = if (t < 0) 0 else 1/(2*h_kernel),
             expected_right = if (t < 0) 1/(2*h_kernel) else 0)
}))
stopifnot(max(kernel_checks$loss_error) < 1e-8,
  max(kernel_checks$score_integral_error) < 1e-8,
  max(kernel_checks$first_fd_error) < 1e-7,
  max(kernel_checks$second_fd_error, na.rm = TRUE) < 3e-6,
  max(kernel_checks$density_second_error, na.rm = TRUE) < 1e-12,
  max(kernel_checks$mass_error) < 1e-9, max(kernel_checks$mu2_error) < 1e-9,
  max(kernel_checks$maximum_error) < 1e-12,
  max(abs(knot_checks$left-knot_checks$expected_left)) < 1e-8,
  max(abs(knot_checks$right-knot_checks$expected_right)) < 1e-8)
# 保留高斯函数数值，新增核不会更改后续回归目标。
stopifnot(identical(ell(h_kernel*t_kernel, tau_kernel, h_kernel),
  tau_kernel*(h_kernel*t_kernel) - (h_kernel*t_kernel)*pnorm(-(h_kernel*t_kernel)/h_kernel) + h_kernel*dnorm((h_kernel*t_kernel)/h_kernel)))
write.csv(kernel_checks, file.path(res_dir, "kernel_closed_form_checks.csv"), row.names = FALSE)
write.csv(knot_checks, file.path(res_dir, "uniform_knot_checks.csv"), row.names = FALSE)
# NA 只表示均匀核端点二阶导数不存在；汇总时跳过这两个有意缺失的点。
kernel_summary <- do.call(rbind, lapply(split(kernel_checks, kernel_checks$kernel), function(x) {
  data.frame(kernel = x$kernel[1], lapply(x[-c(1,2)], max, na.rm = TRUE))
}))
write.csv(kernel_summary, file.path(res_dir, "kernel_check_summary.csv"), row.names = FALSE)
print(kernel_summary, digits = 5, row.names = FALSE)


## ---- c2-population-bias
# eq:q-normal-exact [2.92]：Y ~ N(0, sigma^2)，精确核卷积，不用 Monte Carlo 检验 O(h^2)。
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
# eq:q-score-bound [2.85]：全局 |f'| 的上界 M = phi(1)/sigma^2。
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
loss_bound <- h_test / sqrt(2 * pi)  # eq:q-loss-sharp-bound [2.83] (Gaussian)
stopifnot(min(loss_gap) > -1e-12, max(loss_gap) <= loss_bound + 1e-12)

## ---- c2-matrix-functions
# eq:q-matrix-gradient [2.112], eq:q-matrix-hessian [2.116]：显式设计矩阵含截距。
qr_objective <- function(beta, X, y, tau, h) {  # eq:q-regression-smoothed-objective [2.105]
  mean(ell(y - drop(X %*% beta), tau, h))
}
qr_gradient <- function(beta, X, y, tau, h) {  # eq:q-matrix-gradient [2.112]
  r <- y - drop(X %*% beta)
  drop(crossprod(X, pnorm(-r / h) - tau)) / nrow(X)
}
qr_hessian <- function(beta, X, y, h) {  # eq:q-matrix-hessian [2.116]
  r <- y - drop(X %*% beta)
  crossprod(X, X * (dnorm(r / h) / h)) / nrow(X)
}
## ---- c2-smooth-gd
# eq:q-gd [2.119]：alpha=1/L；没有外部 QR 优化包，没有隐藏线搜索。
smooth_qr <- function(X, y, tau, h, maxit = 60000, tol = 1e-8) {  # eq:q-gd [2.119]
  lambda_max <- max(eigen(crossprod(X) / nrow(X), symmetric = TRUE,
                          only.values = TRUE)$values)
  L <- dnorm(0) * lambda_max / h  # eq:q-curvature-bound [2.118]：算法 2.1 第 1 行，高斯核上界。
  if (L <= 0) stop("The design must have a nonzero column.")
  beta <- rep(0, ncol(X))
  path <- numeric(maxit + 1)
  path[1] <- qr_objective(beta, X, y, tau, h)
  for (iter in seq_len(maxit)) {  # 算法 2.1 第 2 行：path[1] 对应初值，当前已更新 iter-1 次。
    g <- qr_gradient(beta, X, y, tau, h)  # eq:q-matrix-gradient [2.112]：算法 2.1 第 3–4 行。
    if (sqrt(sum(g^2)) <= tol) break  # 算法 2.1 第 5–7 行：先判停，再提交更新。
    beta <- beta - g / L  # eq:q-gd [2.119]：算法 2.1 第 11 行。
    path[iter + 1] <- qr_objective(beta, X, y, tau, h)
  }
  used <- if (sqrt(sum(g^2)) <= tol) iter - 1 else iter
  final_g <- qr_gradient(beta, X, y, tau, h)  # 在实际返回的 beta 上重算梯度，避免拿上一个点的梯度报告。
  list(beta = beta, L = L, alpha = 1 / L, iterations = used,
       converged = sqrt(sum(final_g^2)) <= tol,
       grad_norm = sqrt(sum(final_g^2)), path = path[seq_len(used + 1)])
}

## ---- c2-location-scale
# eq:q-location-scale [2.121]：保留原 note.R 的数据机制，仅缩小 n；使用自写算法。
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
segments(0, 0, 0, 1, lty = 2, col = "grey50")
cols <- c("steelblue", "purple", "firebrick")
for (j in 1:3) lines(u, pnorm(-u / c(0.05, 0.1, 0.2)[j]), col = cols[j], lwd = 2)
points(0, 1, pch = 21, bg = "white", col = "grey50")
points(0, 0, pch = 16, col = "grey50")
legend("topright", c("h = 0 (strict indicator)", "h = 0.05", "h = 0.1", "h = 0.2"),
       col = c("grey50", cols), lwd = c(3, 2, 2, 2), bty = "n", cex = 0.8)
dev.off()

## ---- c2-kernel-comparison-plot
pdf(file.path(fig_dir, "loss_derivatives.pdf"), width = 9, height = 4.8)
layout(matrix(c(1,2,3,4,4,4), nrow = 2, byrow = TRUE), heights = c(4, .8))
par(mar = c(4.2, 4.3, 2, .8))
u <- sort(unique(c(seq(-.8, .8, length.out = 2401), -.15, 0, .15)))
plot_tau <- .75
plot_h <- .15
kernel_colors <- c("#2166AC", "#B35806", "#1B7837", "#762A83", "#D73027", "#008B8B")
for (panel in 1:3) {
  functions <- list(loss_functions, first_functions, second_functions)[[panel]]
  curves <- lapply(functions, function(f) {
    if (panel == 3) f(u, plot_h) else f(u, plot_tau, plot_h)
  })
  plot(NA, xlim = range(u), ylim = range(unlist(curves), na.rm = TRUE), xlab = "Residual u",
       ylab = c("Convolved loss", "First derivative", "Second derivative")[panel],
       main = c("tau = 0.75, h = 0.15", "Same tau and h", "Same tau and h")[panel])
  if (panel == 1) lines(u, rho(u, plot_tau), col = "grey55", lty = 2, lwd = 1.5)
  abline(v = c(-plot_h, plot_h), col = "grey85", lty = 3)
  for (j in seq_along(kernel_names)) {
    if (panel == 3 && j == 2) next
    lines(u, curves[[j]], col = kernel_colors[j], lty = j, lwd = 1.8)
  }
  if (panel == 3) {
    # 三条独立水平线；端点没有函数值，四个空心点只标单侧极限。
    segments(c(min(u), -plot_h, plot_h), c(0, 1/(2*plot_h), 0),
             c(-plot_h, plot_h, max(u)), c(0, 1/(2*plot_h), 0),
             col = kernel_colors[2], lwd = 1.8, lty = 2)
    points(rep(c(-plot_h, plot_h), each = 2), rep(c(0, 1/(2*plot_h)), 2),
           pch = 21, bg = "white", col = kernel_colors[2], cex = .9, lwd = 1.4)
  }
}
par(mar = c(0,0,0,0))
plot.new()
legend("center", c(kernel_names, "Check loss"), col = c(kernel_colors, "grey55"),
       lty = c(1:6, 2), lwd = 1.8, bty = "n", ncol = 4, cex = .9)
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
            hand_loss = mean(hand$loss), hand_score = hand_score,
            hand_curvature = mean(hand$curvature), hand_L = hand_L, hand_next = hand_next,
            hand_root = hand_root, hand_loss_next = emp_smooth_risk(hand_next, tau_small),
            gd_iterations = fit$iterations, gd_L = fit$L,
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

## ---- c2-robust-median-demo
## ---- c2-robust-median-data
set.seed(20261211)
n_demo <- 240
x_demo <- runif(n_demo, -2, 2)
X_demo <- cbind(1, x_demo)
beta_true <- c(1, 2)
y_clean <- drop(X_demo %*% beta_true) + 0.5 * rnorm(n_demo)
outlier_indices <- head(which(x_demo > 1), 24)
stopifnot(length(outlier_indices) == 24)
is_outlier <- seq_len(n_demo) %in% outlier_indices
y_demo <- y_clean + 20 * is_outlier
tau_demo <- 0.5
h_demo <- 0.7
tol_demo <- 1e-6

## ---- c2-robust-median-fit
# eq:q-curvature-bound [2.118]：最大特征值给出全局曲率上界。
lambda_demo <- max(eigen(crossprod(X_demo) / n_demo,
                         symmetric = TRUE, only.values = TRUE)$values)
L_demo <- dnorm(0) / h_demo * lambda_demo

median_gd <- function(y, alpha, maxit = 20000) {  # eq:q-gd [2.119]
  beta <- c(0, 0)
  beta_path <- matrix(0, maxit + 1, 2)
  loss_path <- numeric(maxit + 1)
  for (k in 0:maxit) {
    beta_path[k + 1, ] <- beta
    loss_path[k + 1] <- qr_objective(beta, X_demo, y, tau_demo, h_demo)
    # eq:q-matrix-gradient [2.112]、eq:q-gd [2.119]：先检查梯度，再更新。
    g <- qr_gradient(beta, X_demo, y, tau_demo, h_demo)
    grad_norm <- sqrt(sum(g^2))
    if (grad_norm <= tol_demo || k == maxit) break
    beta <- beta - alpha * g
  }
  list(alpha = alpha, beta = beta_path[seq_len(k + 1), , drop = FALSE],
       loss = loss_path[seq_len(k + 1)], iterations = k, grad_norm = grad_norm)
}

## ---- c2-robust-median-runs
median_small <- median_gd(y_demo, 0.01)
median_spectral <- median_gd(y_demo, 1 / L_demo)
median_clean <- median_gd(y_clean, 1 / L_demo)
beta_small <- drop(tail(median_small$beta, 1))
beta_spectral <- drop(tail(median_spectral$beta, 1))
beta_clean <- drop(tail(median_clean$beta, 1))
ols_demo <- unname(coef(lm(y_demo ~ x_demo)))
ols_clean <- unname(coef(lm(y_clean ~ x_demo)))
## ---- c2-robust-median-validation

# 同一无噪声网格相对真值的预测 RMSE，隔离拟合直线本身的偏差。
x_eval <- seq(-2, 2, length.out = 1001)
prediction_rmse <- function(beta) {
  error <- drop(cbind(1, x_eval) %*% (beta - beta_true))
  sqrt(mean(error^2))
}
stopifnot(
  median_small$grad_norm <= tol_demo, median_spectral$grad_norm <= tol_demo,
  median_clean$grad_norm <= tol_demo,
  all(diff(median_small$loss) <= 1e-12), all(diff(median_spectral$loss) <= 1e-12),
  all(diff(median_clean$loss) <= 1e-12),
  max(abs(beta_small - beta_spectral)) < 1e-5,
  abs(tail(median_small$loss, 1) - tail(median_spectral$loss, 1)) < 1e-10,
  prediction_rmse(beta_spectral) < prediction_rmse(ols_demo),
  median_spectral$iterations < median_small$iterations
)
## ---- c2-robust-median-output
demo_beta <- rbind(beta_small, beta_spectral, ols_demo, beta_clean, ols_clean)
demo_summary <- data.frame(
  sample = c("Contaminated", "Contaminated", "Contaminated", "Clean", "Clean"),
  fit = c("Median (small step)", "Median (spectral step)", "OLS",
          "Median (spectral step)", "OLS"),
  alpha = c(median_small$alpha, median_spectral$alpha, NA, median_clean$alpha, NA),
  updates = c(median_small$iterations, median_spectral$iterations, NA, median_clean$iterations, NA),
  intercept = demo_beta[, 1], slope = demo_beta[, 2],
  rmse = apply(demo_beta, 1, prediction_rmse),
  grad_norm = c(median_small$grad_norm, median_spectral$grad_norm, NA, median_clean$grad_norm, NA)
)
demo_rows <- with(demo_summary, sprintf("%s & %s & %s & %.4f & %.4f & %.4f \\\\",
  c("污染", "污染", "污染", "干净", "干净"),
  c("中位数（小步长）", "中位数（特征值步长）", "最小二乘",
    "中位数（特征值步长）", "最小二乘"),
  ifelse(is.na(updates), "--", as.character(updates)), intercept, slope, rmse))
writeLines(enc2utf8(c("\\begin{center}", "\\begin{tabular}{llrrrr}", "\\toprule",
  "样本 & 拟合 & 更新次数 & 截距 & 斜率 & 预测 RMSE \\\\",
  "\\midrule", demo_rows, "\\bottomrule", "\\end{tabular}", "\\end{center}")),
  file.path(res_dir, "median-robust-demo.tex"), useBytes = TRUE)
print(demo_summary, digits = 10, row.names = FALSE)
print(c(lambda_max = lambda_demo, L = L_demo, initial_loss = median_small$loss[1],
        final_loss_small = tail(median_small$loss, 1),
        final_loss_spectral = tail(median_spectral$loss, 1),
        max_coefficient_gap = max(abs(beta_small - beta_spectral)),
        max_loss_increment_small = max(diff(median_small$loss)),
        max_loss_increment_spectral = max(diff(median_spectral$loss))), digits = 12)

demo_xlim <- range(x_demo)
demo_ylim <- range(y_demo, 0,
  median_small$beta[, 1] + outer(median_small$beta[, 2], demo_xlim),
  median_spectral$beta[, 1] + outer(median_spectral$beta[, 2], demo_xlim),
  drop(cbind(1, demo_xlim) %*% t(rbind(beta_true, ols_demo))))
pdf(file.path(fig_dir, "median-robust-demo.pdf"), width = 10, height = 4.6)
par(mfrow = c(1, 2), mar = c(4.4, 4.7, 1.2, 0.8))
plot(x_demo, y_demo, pch = 16, cex = .64, col = ifelse(is_outlier, "#c45b28", "grey60"),
     xlim = demo_xlim, ylim = demo_ylim, xlab = "x", ylab = "y")
abline(beta_true, col = "#167c72", lty = 3, lwd = 2.3)
abline(ols_demo, col = "#6e597a", lty = 2, lwd = 2)
abline(beta_spectral, col = "#2f6f9f", lwd = 1.5)
legend("topleft", c("Simulated truth", "Contaminated OLS", "Smoothed median", "Contaminated points"),
       col = c("#167c72", "#6e597a", "#2f6f9f", "#c45b28"),
       lty = c(3, 2, 1, NA), pch = c(NA, NA, NA, 16), lwd = 2, bty = "n", cex = .78)
updates_small <- 0:median_small$iterations
updates_spectral <- 0:median_spectral$iterations
plot(log1p(updates_small), median_small$loss, type = "l", col = "#c45b28", lwd = 2,
     xaxt = "n", xlab = "Gradient updates (log spacing)", ylab = "Mean smoothed check loss")
update_ticks <- c(0, 1, 10, 100, 1000)
axis(1, at = log1p(update_ticks), labels = update_ticks)
lines(log1p(updates_spectral), median_spectral$loss, col = "#2f6f9f", lwd = 2)
points(log1p(c(median_small$iterations, median_spectral$iterations)),
       c(tail(median_small$loss, 1), tail(median_spectral$loss, 1)), pch = 16,
       col = c("#c45b28", "#2f6f9f"))
legend("topright", c("Small step", "Spectral step"),
       col = c("#c45b28", "#2f6f9f"), lty = 1, lwd = 2, bty = "n", cex = .85)
dev.off()

# 沿用第一章轨迹结构。轨迹每一行都与同一帧的损失对应，第一帧为 k = 0。
json_numbers <- function(z) {
  stopifnot(all(is.finite(z)))
  paste0("[", paste(sprintf("%.17g", z), collapse = ","), "]")
}
json_path <- function(run) {
  stopifnot(nrow(run$beta) == length(run$loss), all(run$beta[1, ] == 0))
  beta_rows <- apply(run$beta, 1, json_numbers)
  paste0('{"alpha":', sprintf("%.17g", run$alpha), ',"beta":[',
         paste(beta_rows, collapse = ","), '],"loss":', json_numbers(run$loss), '}')
}
demo_json <- paste0(
  '{"x":', json_numbers(x_demo), ',"y":', json_numbers(y_demo),
  ',"xlim":', json_numbers(demo_xlim), ',"ylim":', json_numbers(demo_ylim),
  ',"tolerance":', sprintf("%.17g", tol_demo),
  ',"small":', json_path(median_small), ',"spectral":', json_path(median_spectral),
  ',"lossLabel":"平滑分位损失","iterationScale":"log1p","outliers":[',
  paste(ifelse(is_outlier, "true", "false"), collapse = ","),
  '],"references":[{"name":"模拟真值","beta":', json_numbers(beta_true), ',"color":"#167c72"},',
  '{"name":"污染样本最小二乘","beta":', json_numbers(ols_demo), ',"color":"#6e597a"}]}'
)
writeLines(enc2utf8(demo_json), file.path(res_dir, "median-robust-demo.json"), useBytes = TRUE)
