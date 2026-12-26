# PC-141 · YM-E10　确定性自适应采样下零能权重的最优误差阶

iceRubra · HUST IBPE

在时间窗 $[0,T]$ 内查询同一个对角关联函数至多 $n+1$ 次，每次绝对误差至多为 $\epsilon/T^2$。在 [proof.md](proof.md) 式 (1) 至 (2) 规定的正谱类中，即使下一次采样时刻由先前全部读数决定，最坏情形下估计零能权重的最优误差仍为 $\Theta(1/(m^2T^2))$。这里 $m=\min(n+1,\lceil\log_2(1/\epsilon)\rceil)$，精确读数时取 $m=n+1$。

## 证明与范围

对任意采样时刻，在同一个预先固定的指数函数空间内完成插值。两个四维局域自由场混合模型在策略访问的每个时刻都给出相同的读数，零能权重却不同。上界使用 Jinchen He 的等距多项式估计。观测量可随精度要求变化，在查询前公布。本文没有证明四维 Yang–Mills 理论的存在性或质量隙。

题目见 [YM-E10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E10/)。主要依据为 [Physics Commons #7941](https://github.com/OpenRSI-Foundation/physics-commons/issues/7941) 第 1、2、4 节与 Erdélyi 的 [arXiv:1602.02315](https://arxiv.org/abs/1602.02315) 引理 12.4。完整来源和此前工作的范围见证明第 7 节。

## 复核方法

在本目录使用带有 Matrix 与 Rational 的 Ruby 环境。作者核验时使用 Ruby 2.6.10。

```sh
ruby -c verify.rb
ruby verify.rb
```

[verify.rb](verify.rb) 用有理数核对七组条件下的矩阵、插值和读数。与 [check_output.txt](check_output.txt) 比较时，自适应例应给出时刻 $0,2/7,2/3,1$，两模型的无量纲零能权重相差 $1/1680$。这些是作者的代数检查。一般结论依赖书面证明，PC-141 由读者评阅。

[log.md](log.md) 记录研究步骤和核验结果。推导、写作和核验使用了 OpenAI Codex。正文与数据采用 CC BY 4.0，代码采用 Apache-2.0。
