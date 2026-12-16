# QuantileRegression-Note
Basic Principles and General Solution Procedure of Modern Quantile Regression

## 分位回归讲义

第一章从风险函数与平方损失出发，讲解最小二乘、正态似然、Logistic 与 Poisson 回归的梯度下降。第二章讨论分位损失、次梯度、六种常用核的卷积损失与两阶导数，以及分位回归。第三章《均值回归的高维变量选择》讲解 Lasso 回归、近端梯度下降算法、学习率的选择方法。第四章《光滑分位回归的变量选择》给出对应的算法与动画，并用异方差高维模型展示尾部分位的特有变量。各章提供编号伪代码和例题交叉引用。

- [在线讲义](https://wzh621.github.io/QuantileRegression-Note/)
- [Bookdown 源文件](bookdown/)
- [第一章 R 代码](bookdown/downloads/chapter01.R)
- [第二章 R 代码](bookdown/downloads/chapter02.R)
- [第三章 R 代码](bookdown/downloads/chapter03.R)
- [第四章 R 代码](bookdown/downloads/chapter04.R)
- [第四章 R 代码](bookdown/downloads/chapter04.R)

下载仓库后，可在本地浏览器打开 `bookdown/_book/index.html` 阅读离线网页。算法由 R 循环显式实现；第三章稀疏设计阵使用 R 推荐包 Matrix 存储并计算矩阵乘法。

如需重新生成网页，请安装 R 的 `bookdown` 和 `rmarkdown` 包，并准备 Pandoc 与 Python 3。在仓库根目录运行：

```sh
Rscript bookdown/build.R
```
