# 第一章：在 lecture/ 内运行 Rscript R/chapter01.R
# 段落标签供 Bookdown 显示同一份代码；注释给出正文公式的语义标签。
# 全部数据由本文件模拟，lm/glm 仅用于核对手写结果。

# 支持从项目根目录或 lecture 内运行，避免图表写入工作区根目录。
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
if (file.exists("main.tex") && dir.exists("R")) {
  lecture_dir <- normalizePath(".")
} else if (length(script) && basename(script[1]) == "chapter01.R") {
  lecture_dir <- dirname(dirname(normalizePath(script[1])))
} else {
  lecture_dir <- normalizePath("lecture")
}
fig_dir <- file.path(lecture_dir, "figures", "chapter01")
res_dir <- file.path(lecture_dir, "results", "chapter01")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
pdf(file.path(fig_dir, "all-plots.pdf"), width = 6.5, height = 4.2,
    family = "Helvetica", onefile = TRUE)
par(mar = c(4.2, 4.2, 1.3, 1))
## ---- c1-risk
# eq:square-decomp [1.2]、eq:empirical-risk [1.5]
y_small <- c(1, 2, 6)
risk_small <- function(theta) mean((y_small - theta)^2)  # eq:empirical-risk [1.5]
theta_grid <- seq(0, 7, by = 0.01)
risk_grid <- vapply(theta_grid, risk_small, numeric(1))
theta_hat <- mean(y_small)
# 在 theta = y_i 处计算整份样本的经验风险，不是响应的风险观测。
sample_risk_values <- vapply(y_small, risk_small, numeric(1))
print(data.frame(theta = y_small, empirical_risk = sample_risk_values))
print(c(theta_hat = theta_hat, minimum_risk = risk_small(theta_hat),
        grid_minimum = theta_grid[which.min(risk_grid)]))
par(mar = c(4.2, 5.2, 3, 1))
plot(theta_grid, risk_grid, type = "l", lwd = 2, col = "#2f6f9f",
     xlab = expression(theta), ylab = expression(hat(R)[2](theta)),
     main = expression(hat(R)[2](theta) == frac(1, 3) *
                         sum((y[i] - theta)^2, i == 1, 3)), cex.main = .95)
abline(v = theta_hat, lty = 2, col = "#18a999")
points(theta_hat, risk_small(theta_hat), pch = 19, col = "#18a999")
text(theta_hat, risk_small(theta_hat), expression(hat(theta) == 3),
     pos = 3, col = "#167c72", cex = .9)
# 标记 theta = y_i 时整份样本的经验风险，不是新增的响应风险观测。
points(y_small, sample_risk_values, pch = 19, col = "#9b4b21")
text(y_small, sample_risk_values,
     expression(y[1] == 1, y[2] == 2, y[3] == 6),
     pos = c(2, 2, 2), cex = .8, col = "#9b4b21")
legend("topleft", expression(hat(R)[2](theta), hat(theta) == 3),
       col = c("#2f6f9f", "#18a999"), lty = c(1, 2), lwd = 2,
       bty = "n", cex = .85)
stopifnot(theta_hat == 3, abs(risk_small(theta_hat) - 14 / 3) < 1e-12,
          max(abs(sample_risk_values - c(26, 17, 41) / 3)) < 1e-12)
par(mar = c(4.2, 4.2, 1.3, 1))

## ---- c1-taylor
# eq:taylor-two-dimensional [1.9]：标准二阶 Taylor 展开，二次函数的展开精确成立
f2 <- function(z) z[1]^2 + z[1] * z[2] + 2 * z[2]^2
H <- matrix(c(2, 1, 1, 4), 2, 2)
x0 <- c(1, -1)
g0 <- c(1, -3)
x <- c(2, 0)
taylor_value <- f2(x0) + sum(g0 * (x - x0)) +
  drop(crossprod(x - x0, H %*% (x - x0))) / 2
print(c(f_at_base = f2(x0), taylor_value = taylor_value,
        direct_value = f2(x)))
stopifnot(abs(taylor_value - f2(x)) < 1e-12, f2(x) == 4)

# eq:quadratic-two-dimensional [1.12]、eq:rayleigh-maximum [1.11]：独立的二次型与 Rayleigh 最大值示例
A <- matrix(c(2, 1, 1, 2), 2, 2)
roots <- eigen(A, symmetric = TRUE)$values
q <- c(1, 1) / sqrt(2)
rayleigh_max <- drop(crossprod(q, A %*% q))
print(list(A = A, eigenvalues = roots, unit_max_vector = q,
           rayleigh_max = rayleigh_max))
stopifnot(max(abs(roots - c(3, 1))) < 1e-12,
          abs(sum(q^2) - 1) < 1e-12,
          max(abs(A %*% q - 3 * q)) < 1e-12,
          abs(rayleigh_max - 3) < 1e-12)

## ---- c1-upper
# eq:quadratic-upper [1.28]、eq:square-upper [1.36]：平方损失的二次上界
upper_y <- c(1, 2, 6)
risk_upper <- function(theta) mean((upper_y - theta)^2)
grad_upper <- function(theta) 2 * mean(theta - upper_y)
M_upper <- 4
alpha <- 1 / M_upper
U_upper <- function(theta, base) {
  risk_upper(base) + grad_upper(base) * (theta - base) +
    M_upper * (theta - base)^2 / 2
}
# eq:generic-gd [1.32]、eq:upper-hand-example [1.37]：最小化上界等于负梯度更新
upper_path <- numeric(13)
upper_path[1] <- 6
for (k in 1:12) {
  g <- grad_upper(upper_path[k])
  upper_path[k + 1] <- upper_path[k] - alpha * g
}
upper_risks <- vapply(upper_path, risk_upper, numeric(1))
print(data.frame(k = 0:12, theta = upper_path, risk = upper_risks))
stopifnot(abs(upper_path[2] - 4.5) < 1e-12,
          abs(upper_path[3] - 3.75) < 1e-12,
          all(diff(upper_risks) < 0))

## ---- c1-upper-plot
# eq:upper-contact [1.30]、eq:mm-chain [1.33]：数值核对接触条件与上界下降链
upper_grid <- seq(2, 6.5, length.out = 501)
upper_true <- vapply(upper_grid, risk_upper, numeric(1))
upper_proxy <- U_upper(upper_grid, upper_path[1])
stopifnot(min(upper_proxy - upper_true) >= -1e-12,
          U_upper(6, 6) == risk_upper(6),
          risk_upper(4.5) <= U_upper(4.5, 6),
          U_upper(4.5, 6) <= risk_upper(6))
pdf(file.path(fig_dir, "quadratic-upper.pdf"), width = 9, height = 4.2)
par(mfrow = c(1, 2), mar = c(4.1, 4.2, 2, 1))
plot(upper_grid, upper_proxy, type = "l", lwd = 2, lty = 2,
     col = "#2f6f9f", xlab = expression(theta), ylab = "Risk / quadratic upper bound",
     ylim = range(c(upper_true, upper_proxy)), main = "One upper-bound step")
lines(upper_grid, upper_true, col = "#167c72", lwd = 2)
points(c(6, 4.5, 4.5), c(risk_upper(6), U_upper(4.5, 6), risk_upper(4.5)),
       pch = c(16, 4, 16), col = c("black", "#2f6f9f", "#167c72"), cex = 1.2)
segments(4.5, risk_upper(4.5), 4.5, U_upper(4.5, 6), lty = 3)
text(6, risk_upper(6), expression(theta[0] == 6), pos = 2, cex = .8)
text(4.5, U_upper(4.5, 6), expression(theta[1] == 4.5), pos = 3, cex = .8)
legend("top", c("Risk", "Upper bound M=4"),
       col = c("#167c72", "#2f6f9f"), lty = c(1, 2), lwd = 2, bty = "n", cex = .8)
plot(0:12, upper_path, type = "b", pch = 16, col = "#2f6f9f",
     xlab = "Iteration k", ylab = expression(theta[k]), main = "Repeated upper-bound minimization")
abline(h = mean(upper_y), col = "#167c72", lty = 2)
legend("topright", expression(theta[k], hat(theta) == 3), lty = c(1, 2),
       col = c("#2f6f9f", "#167c72"), bty = "n", cex = .8)
dev.off() # 恢复原先打开的 all-plots.pdf，不改变既有图的页码
write.csv(data.frame(k = 0:12, theta = upper_path, risk = upper_risks),
          file.path(res_dir, "quadratic-upper-iterations.csv"), row.names = FALSE)

## ---- c1-ols-data
# eq:linear-model [1.46]、eq:ols-gradient [1.49]、eq:ols-update [1.51]
set.seed(101)
n <- 500
x <- runif(n, -2, 2)
X <- cbind(intercept = 1, x = x)      # X 为 n x 2，第一列是截距
beta_true <- c(1, 2)
sigma_true <- 0.7
y <- as.vector(X %*% beta_true + rnorm(n, sd = sigma_true))

ols_loss <- function(beta) mean((y - X %*% beta)^2) / 2  # eq:ols-objective [1.47]

## ---- c1-small-rate
# eq:ols-gradient [1.49]、eq:ols-update [1.51]：固定小步长、零初值和梯度范数容差，轨迹包含初值。
small_alpha <- 0.01
beta <- c(0, 0)
small_beta_path <- matrix(beta, nrow = 1)
small_history <- ols_loss(beta)
small_converged <- FALSE
for (k in 1:10000) {
  gradient <- as.vector(crossprod(X, X %*% beta - y)) / n
  if (sqrt(sum(gradient^2)) < 1e-8) {
    small_converged <- TRUE
    break
  }
  beta <- beta - small_alpha * gradient
  small_beta_path <- rbind(small_beta_path, beta)
  small_history <- c(small_history, ols_loss(beta))
}
small_gradient <- gradient
small_iterations <- nrow(small_beta_path) - 1L
print(c(small_alpha = small_alpha, iterations = small_iterations,
        gradient_norm = sqrt(sum(small_gradient^2))))

## ---- c1-small-rate-plot
# 先单独展示小学习率；独立设备不占用 all-plots.pdf 的页码。
small_plot_k <- min(50L, small_iterations)
pdf(file.path(fig_dir, "small-learning-rate.pdf"), width = 10, height = 4.2)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.2, 1))
plot(x, y, pch = 16, cex = .6, col = "#b9cbd6", xlab = "x", ylab = "y",
     main = sprintf("Small step: k = %d", small_plot_k))
abline(small_beta_path[small_plot_k + 1L, ], col = "#c45b28", lwd = 2)
legend("topleft", "Small step: 0.01", col = "#c45b28", lty = 1,
       lwd = 2, bty = "n", cex = .8)
plot(0:small_iterations, small_history, type = "l", col = "#c45b28", lwd = 2,
     xlab = "Iteration k", ylab = "Half mean squared error",
     main = sprintf("Small step: %d iterations", small_iterations))
points(small_plot_k, small_history[small_plot_k + 1L], pch = 19, col = "#c45b28")
text(small_plot_k, small_history[small_plot_k + 1L],
     sprintf("k = %d", small_plot_k), pos = 4, cex = .8)
dev.off()

## ---- c1-ols
beta <- c(0, 0)
# eq:ols-step [1.53]：L 为 X'X/n 的最大特征值，alpha = 1/L
L <- max(eigen(crossprod(X) / n, symmetric = TRUE)$values)
alpha <- 1 / L
ols_alpha <- alpha
ols_beta_path <- matrix(beta, nrow = 1)
history <- ols_loss(beta)
converged <- FALSE
for (k in 1:10000) {
  eta <- as.vector(X %*% beta)
  r <- y - eta
  gradient <- -as.vector(crossprod(X, r)) / n   # eq:ols-gradient [1.49]
  if (sqrt(sum(gradient^2)) < 1e-8) {
    converged <- TRUE
    break
  }
  beta <- beta - alpha * gradient               # eq:ols-update [1.51]
  ols_beta_path <- rbind(ols_beta_path, beta)
  history <- c(history, ols_loss(beta))
}
ols_beta <- beta
ols_history <- history
ols_gradient <- gradient
ols_converged <- converged
ols_iterations <- nrow(ols_beta_path) - 1L
ols_reference <- coef(lm(y ~ x))
print(round(cbind(truth = beta_true, hand_GD = beta, lm = ols_reference), 6))
print(c(iterations = k - 1, gradient_norm = sqrt(sum(gradient^2))))
# 模拟真值与样本估计不必相等；手写估计应与同一数据的 lm 接近
plot(x, y, pch = 16, col = "#b9cbd6", xlab = "x", ylab = "y")
abline(beta_true, col = "#18a999", lty = 2, lwd = 2)
abline(beta, col = "#2f6f9f", lwd = 2)
legend("topleft", c("Truth", "Hand GD"), col = c("#18a999", "#2f6f9f"),
       lty = c(2, 1), lwd = 2, bty = "n")
plot(seq_along(history) - 1, history, type = "l", lwd = 2,
     xlab = "Iteration", ylab = "Half mean squared error")

## ---- c1-rate-comparison
# 独立设备不占用 all-plots.pdf 的页码；同一 k 比较，收敛后固定在终点。
comparison_k <- 10L
small_at_k <- small_beta_path[min(comparison_k + 1L, nrow(small_beta_path)), ]
ols_at_k <- ols_beta_path[min(comparison_k + 1L, nrow(ols_beta_path)), ]
pdf(file.path(fig_dir, "learning-rate-comparison.pdf"), width = 10, height = 4.2)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.2, 1))
plot(x, y, pch = 16, cex = .6, col = "#b9cbd6", xlab = "x", ylab = "y",
     main = sprintf("Same start, iteration k = %d", comparison_k))
abline(small_at_k, col = "#c45b28", lwd = 2, lty = 2)
abline(ols_at_k, col = "#2f6f9f", lwd = 2)
legend("topleft", c("Small step: 0.01", "Spectral step: 1 / L"),
       col = c("#c45b28", "#2f6f9f"), lty = c(2, 1), lwd = 2, bty = "n", cex = .8)
max_iterations <- max(small_iterations, ols_iterations)
plot(0:small_iterations, small_history, type = "l", col = "#c45b28", lty = 2,
     lwd = 2, xlim = c(0, max_iterations), ylim = range(c(small_history, ols_history)),
     xlab = "Iteration k", ylab = "Half mean squared error", main = "Same gradient tolerance: 1e-8")
lines(0:ols_iterations, ols_history, col = "#2f6f9f", lwd = 2)
segments(ols_iterations, tail(ols_history, 1), max_iterations, tail(ols_history, 1),
         col = "#2f6f9f", lty = 3)
legend("topright", c(sprintf("Small: %d steps", small_iterations),
                     sprintf("Spectral: %d steps", ols_iterations)),
       col = c("#c45b28", "#2f6f9f"), lty = c(2, 1), lwd = 2, bty = "n", cex = .8)
dev.off()
stopifnot(small_converged, ols_converged,
          nrow(small_beta_path) == length(small_history),
          nrow(ols_beta_path) == length(ols_history),
          all(small_beta_path[1, ] == 0), all(ols_beta_path[1, ] == 0),
          max(diff(small_history)) < 1e-10,
          max(abs(tail(small_beta_path, 1) - ols_reference)) < 1e-5)
rate_rows <- sprintf("%s & %.8f & %d \\\\",
                     c("固定小步长", "特征值步长"), c(small_alpha, ols_alpha),
                     c(small_iterations, ols_iterations))
writeLines(c("\\begin{center}", "\\begin{tabular}{lrr}", "\\toprule",
             "方法 & 步长 & 实际迭代步数 \\\\", "\\midrule", rate_rows,
             "\\bottomrule", "\\end{tabular}", "\\end{center}"),
           file.path(res_dir, "learning-rate-comparison.tex"))

# 小步长的代表性迭代；自动去重并排除超出实际轨迹的行。
small_selected_k <- sort(unique(c(0L, 1L, 2L, 5L, 10L, 50L, 100L, 500L,
                                  small_iterations)))
small_selected_k <- small_selected_k[small_selected_k <= small_iterations]
small_selected_rows <- sprintf("%d & %.8f & %.8f & %.10f \\\\",
                               small_selected_k,
                               small_beta_path[small_selected_k + 1L, 1],
                               small_beta_path[small_selected_k + 1L, 2],
                               small_history[small_selected_k + 1L])
writeLines(c("\\begin{center}", "\\begin{tabular}{rrrr}", "\\toprule",
             "$k$ & $\\beta_0$ & $\\beta_1$ & $\\ell_n$ \\\\",
             "\\midrule", small_selected_rows, "\\bottomrule",
             "\\end{tabular}", "\\end{center}"),
           file.path(res_dir, "small-rate-iterates.tex"))

# 仅用基础 R 序列化有限数值；beta 按行保存，包含 k = 0 的初值。
json_numbers <- function(z) {
  stopifnot(all(is.finite(z)))
  paste0("[", paste(sprintf("%.17g", z), collapse = ","), "]")
}
json_path <- function(alpha, beta_path, loss) {
  beta_rows <- vapply(seq_len(nrow(beta_path)),
                      function(i) json_numbers(beta_path[i, ]), character(1))
  paste0('{"alpha":', sprintf("%.17g", alpha), ',"beta":[',
         paste(beta_rows, collapse = ","), '],"loss":', json_numbers(loss), '}')
}
demo_xlim <- range(x)
demo_ylim <- range(y, 0,
                   outer(small_beta_path[, 1], rep(1, 2)) +
                     outer(small_beta_path[, 2], demo_xlim),
                   outer(ols_beta_path[, 1], rep(1, 2)) +
                     outer(ols_beta_path[, 2], demo_xlim))
demo_json <- paste0('{"x":', json_numbers(x), ',"y":', json_numbers(y),
                    ',"xlim":', json_numbers(demo_xlim),
                    ',"ylim":', json_numbers(demo_ylim),
                    ',"small":', json_path(small_alpha, small_beta_path, small_history),
                    ',"spectral":', json_path(ols_alpha, ols_beta_path, ols_history),
                    ',"tolerance":1e-8}')
writeLines(demo_json, file.path(res_dir, "learning-rate-demo.json"))

## ---- c1-normal
# eq:normal-gradient [1.57]、eq:normal-update [1.58]：固定方差下的系数 GD
# 复用 set.seed(101) 生成的 OLS 数据；拟合后按 eq:normal-solution [1.59] 估计方差
normal_loss <- function(beta, sigma2) {  # eq:normal-nll [1.56]
  eta <- as.vector(X %*% beta)
  (log(2 * pi * sigma2) + mean((y - eta)^2) / sigma2) / 2
}
sigma2_fixed <- sigma_true^2
beta <- c(0, 0)
# eq:normal-update [1.58]：正态步长等于最小二乘步长乘以 sigma2_fixed。
alpha <- sigma2_fixed / max(eigen(crossprod(X) / n, symmetric = TRUE)$values)
history <- normal_loss(beta, sigma2_fixed)
converged <- FALSE
for (k in 1:10000) {
  eta <- as.vector(X %*% beta)
  gradient <- as.vector(crossprod(X, eta - y)) / (n * sigma2_fixed)
  if (sqrt(sum(gradient^2)) < 1e-8) {
    converged <- TRUE
    break
  }
  beta <- beta - alpha * gradient
  history <- c(history, normal_loss(beta, sigma2_fixed))
}
normal_beta <- beta
normal_sigma2 <- mean((y - X %*% beta)^2) # RSS/n，非 RSS/(n-p)
normal_history <- history
normal_gradient <- gradient
normal_converged <- converged
sigma2_mle <- mean((y - X %*% ols_reference)^2)
print(round(cbind(truth = beta_true, normal_GD = beta, lm = ols_reference), 6))
print(c(true_sigma2 = sigma_true^2, fitted_sigma2 = normal_sigma2,
        lm_RSS_over_n = sigma2_mle))
print(c(iterations = k - 1, gradient_norm = sqrt(sum(gradient^2))))
plot(seq_along(history) - 1, history, type = "l", lwd = 2,
     xlab = "Iteration", ylab = "Normal NLL (variance fixed)")
plot(x, y, pch = 16, col = "#b9cbd6", xlab = "x", ylab = "y")
abline(ols_beta, lwd = 3, col = "#2f6f9f")
abline(normal_beta, lwd = 2, lty = 2, col = "#18a999")
legend("topleft", c("OLS GD", "Normal MLE GD"), lty = c(1, 2),
       col = c("#2f6f9f", "#18a999"), lwd = 2, bty = "n")

## ---- c1-logistic
# eq:logistic-model [1.60]：Logistic 模型；响应取 0 或 1
set.seed(102)
n_b <- 800
x_b <- runif(n_b, -2, 2)
X_b <- cbind(intercept = 1, x = x_b)
beta_b_true <- c(-0.4, 1.2)
p_true <- plogis(as.vector(X_b %*% beta_b_true))
y_b <- rbinom(n_b, size = 1, prob = p_true)

logistic_loss <- function(beta) {  # eq:logistic-nll [1.62]
  eta <- as.vector(X_b %*% beta)
  # eq:softplus-stable [1.63]：log(1+exp(eta)) 的数值稳定恒等式
  mean(pmax(eta, 0) + log1p(exp(-abs(eta))) - y_b * eta)
}
beta <- c(0, 0)
L <- max(eigen(crossprod(X_b) / n_b, symmetric = TRUE)$values) / 4
alpha <- 1 / L                                  # eq:logistic-step [1.69]
history <- logistic_loss(beta)
converged <- FALSE
for (k in 1:10000) {
  eta <- as.vector(X_b %*% beta)
  p_hat <- plogis(eta)      # eq:logistic-model [1.60]
  gradient <- as.vector(crossprod(X_b, p_hat - y_b)) / n_b # eq:logistic-gradient [1.67]
  if (sqrt(sum(gradient^2)) < 1e-8) {
    converged <- TRUE
    break
  }
  beta <- beta - alpha * gradient               # eq:logistic-update [1.70]
  history <- c(history, logistic_loss(beta))
}
logistic_beta <- beta
logistic_history <- history
logistic_gradient <- gradient
logistic_converged <- converged
logistic_reference <- coef(glm(y_b ~ x_b, family = binomial()))
print(round(cbind(truth = beta_b_true, hand_GD = beta,
                  glm = logistic_reference), 6))
print(c(iterations = k - 1, gradient_norm = sqrt(sum(gradient^2))))
z <- seq(-2, 2, length.out = 200)
plot(x_b, y_b, pch = 16, col = "#b9cbd6", xlab = "x", ylab = "Probability / y")
lines(z, plogis(beta_b_true[1] + beta_b_true[2] * z),
      col = "#18a999", lty = 2, lwd = 2)
lines(z, plogis(beta[1] + beta[2] * z), col = "#2f6f9f", lwd = 2)
legend("topleft", c("Truth", "Hand GD"), lty = c(2, 1),
       col = c("#18a999", "#2f6f9f"), lwd = 2, bty = "n")
plot(seq_along(history) - 1, history, type = "l", lwd = 2,
     xlab = "Iteration", ylab = "Bernoulli average negative log likelihood")

## ---- c1-poisson
# eq:poisson-model [1.71]：Poisson 回归，响应是非负整数
set.seed(103)
n_p <- 800
x_p <- runif(n_p, -1.5, 1.5)
X_p <- cbind(intercept = 1, x = x_p)
beta_p_true <- c(0.3, 0.6)
lambda_true <- exp(as.vector(X_p %*% beta_p_true))
y_p <- rpois(n_p, lambda = lambda_true)

poisson_loss <- function(beta) {  # eq:poisson-objective [1.74]
  eta <- as.vector(X_p %*% beta)
  mean(exp(eta) - y_p * eta)                      # eq:poisson-objective [1.74]，去掉常数
}
beta <- c(0, 0)
history <- poisson_loss(beta)
converged <- FALSE
for (k in 1:10000) {
  eta <- as.vector(X_p %*% beta)
  lambda_hat <- exp(eta)   # eq:poisson-model [1.71]
  gradient <- as.vector(crossprod(X_p, lambda_hat - y_p)) / n_p # eq:poisson-gradient [1.76]
  g2 <- sum(gradient^2)
  if (sqrt(g2) < 1e-8) {
    converged <- TRUE
    break
  }
  # eq:armijo [1.80]、eq:poisson-update [1.81]：Poisson 曲率无全局上界，回溯选择步长
  # eq:poisson-hessian [1.78]、eq:poisson-trial [1.79]：局部曲率只决定初始试探步
  H <- crossprod(X_p, X_p * lambda_hat) / n_p
  L_local <- max(eigen(H, symmetric = TRUE)$values)
  alpha <- 1 / L_local
  old_loss <- poisson_loss(beta)
  repeat {
    beta_new <- beta - alpha * gradient
    new_loss <- poisson_loss(beta_new)
    if (is.finite(new_loss) && new_loss <= old_loss - 1e-4 * alpha * g2) break
    alpha <- alpha / 2
    if (alpha < 1e-14) stop("Poisson: step too small")
  }
  beta <- beta_new
  history <- c(history, new_loss)
}
poisson_beta <- beta
poisson_history <- history
poisson_gradient <- gradient
poisson_converged <- converged
poisson_reference <- coef(glm(y_p ~ x_p, family = poisson()))
print(round(cbind(truth = beta_p_true, hand_GD = beta,
                  glm = poisson_reference), 6))
print(c(iterations = k - 1, gradient_norm = sqrt(g2)))
z <- seq(-1.5, 1.5, length.out = 200)
plot(x_p, y_p, pch = 16, col = "#b9cbd6", xlab = "x", ylab = "Count / mean")
lines(z, exp(beta_p_true[1] + beta_p_true[2] * z),
      col = "#18a999", lty = 2, lwd = 2)
lines(z, exp(beta[1] + beta[2] * z), col = "#2f6f9f", lwd = 2)
legend("topleft", c("Truth", "Hand GD"), lty = c(2, 1),
       col = c("#18a999", "#2f6f9f"), lwd = 2, bty = "n")
plot(seq_along(history) - 1, history, type = "l", lwd = 2,
     xlab = "Iteration", ylab = "Poisson objective (constant omitted)")

## ---- c1-checks
# eq:ols-gradient [1.49]、eq:normal-gradient [1.57]、eq:logistic-gradient [1.67]、eq:poisson-gradient [1.76]
# 数值核对只比较同一数据的解，不要求估计值等于模拟真值
checks <- data.frame(
  model = c("OLS", "Normal MLE", "Logistic", "Poisson"),
  converged = c(ols_converged, normal_converged,
                logistic_converged, poisson_converged),
  gradient_norm = c(sqrt(sum(ols_gradient^2)),
                    sqrt(sum(normal_gradient^2)),
                    sqrt(sum(logistic_gradient^2)),
                    sqrt(sum(poisson_gradient^2))),
  max_coefficient_difference = c(max(abs(ols_beta - ols_reference)),
    max(abs(normal_beta - ols_reference)),
    max(abs(logistic_beta - logistic_reference)),
    max(abs(poisson_beta - poisson_reference)))
)
print(checks, row.names = FALSE)
stopifnot(all(checks$converged),
          max(checks$max_coefficient_difference) < 1e-5,
          abs(normal_sigma2 - sigma2_mle) < 1e-6,
          max(diff(ols_history)) < 1e-10,
          max(diff(normal_history)) < 1e-10,
          max(diff(logistic_history)) < 1e-10,
          max(diff(poisson_history)) < 1e-10)

## ---- c1-output
dev.off()

# 由实际拟合对象生成讲义数值表；不在正文手工填数。
coefficient_table <- function(file, truth, hand, reference) {
  row_names <- c("截距", "斜率")
  rows <- sprintf("%s & %.6f & %.6f & %.6f \\\\",
                  row_names, truth, hand, reference)
  lines <- c("\\begin{center}", "\\begin{tabular}{lrrr}", "\\toprule",
             "参数 & 模拟真值 & 手写梯度下降 & 数值基准 \\\\", "\\midrule",
             rows, "\\bottomrule", "\\end{tabular}", "\\end{center}")
  writeLines(lines, file.path(res_dir, paste0(file, ".tex")))
}
coefficient_table("ols", beta_true, ols_beta, ols_reference)
coefficient_table("normal", beta_true, normal_beta, ols_reference)
coefficient_table("logistic", beta_b_true, logistic_beta, logistic_reference)
coefficient_table("poisson", beta_p_true, poisson_beta, poisson_reference)
writeLines(sprintf("真方差为 %.6f，拟合后解析方差估计为 %.6f，残差方差 MLE 为 %.6f。",
                   sigma_true^2, normal_sigma2, sigma2_mle),
           file.path(res_dir, "normal-variance.tex"))
rows <- sprintf("%s & %.2e & %.2e \\\\", checks$model,
                checks$gradient_norm, checks$max_coefficient_difference)
writeLines(c("\\begin{center}", "\\begin{tabular}{lrr}", "\\toprule",
  "模型 & 最终梯度范数 & 与基准最大系数差 \\\\", "\\midrule",
  rows, "\\bottomrule", "\\end{tabular}", "\\end{center}"),
  file.path(res_dir, "checks.tex"))
