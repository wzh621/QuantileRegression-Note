# QuantileRegression-Note
Basic Principles and General Solution Procedure of Modern Quantile Regression

## 分位回归讲义

第一章从风险函数与平方损失出发，讲解最小二乘、正态似然、Logistic 与 Poisson 回归的梯度下降。第二章讨论分位损失、次梯度、核卷积平滑及分位回归。

- [在线讲义](https://wzh621.github.io/QuantileRegression-Note/)
- [Bookdown 源文件](bookdown/)
- [第一章 R 代码](bookdown/downloads/chapter01.R)
- [第二章 R 代码](bookdown/downloads/chapter02.R)

下载仓库后，可在本地浏览器打开 `bookdown/_book/index.html` 阅读离线网页。独立脚本只使用基础 R。

如需重新生成网页，请安装 R 的 `bookdown` 和 `rmarkdown` 包，并准备 Pandoc 与 Python 3。在仓库根目录运行：

```sh
Rscript bookdown/build.R
```
