# 自适应采样能更准确地分辨零能权重吗？

**Physics Commons · PC-141 · YM-E10　|　部分结果　|　2026 年 12 月 26 日**

在固定时间窗内，只读一个对角关联函数，允许依据已有读数确定下一次采样时刻。本文证明，在下述正谱类中，确定性自适应采样与等距采样的最坏绝对误差具有相同的阶。精确读数给出采样次数的负二次方。有界误差使有效采样次数受限于精度倒数的对数。

## 1　物理量和数据

设 $A$ 是严格按正欧氏时间排列的局域场乘积的有限线性组合。允许每项只含一个场。用 $\theta$ 表示时间反射、次序反转和取伴随，用 $\tau_t$ 表示向前平移 $t$。在已取连续和体积极限的混合态 $S$ 中，定义

$$
K_A(t)=S((\theta A)\tau_t A),\qquad
P_A=\int |S_\alpha(A)|^2\,d\nu(\alpha).
$$

这里 $\alpha$ 表示真空相，$\nu$ 是各相的概率分布。每个相的时间生成元非负，核由该相的真空向量张成。在各相中把 $A$ 的向量分为真空分量和正交分量，再按 $\nu$ 积分，谱定理给出

$$
K_A(t)=P_A+\int_{(0,\infty)}e^{-tE}\,d\mu_A(E). \tag{1}
$$

$P_A$ 是谱在 $E=0$ 的权重。即便 $S(A)=0$，各相的平均值也可以不同，因而 $P_A$ 仍可为正。YM-E10 需要把混合态的衰减估计传递到指定的真空相。这里研究其中一个步骤，即仅凭一列混合态读数，能把随时间保持不变的部分确定到什么精度。

### 1.1　观测条件

沿用 He [4] 第 1 节的归一化。取 $T>0$、整数 $n\ge1$ 与 $0\le\epsilon\le1/4$。允许的输入满足

$$
 P_A\ge0,\qquad \mu_A\ge0,\qquad
 \mu_A((0,u])\le \tfrac32u^2\quad(u>0),\qquad K_A(0)\le 2/T^2. \tag{2}
$$

时间与能量采用 $\hbar=1$ 的单位。式 (2) 规定观测量的尺度，$P_A$ 和 $K_A$ 以 $T^{-2}$ 为单位。$T$ 改变时比较的也是按式 (2) 归一化的类。没有假定正质量隙。

策略事先知道 $A$ 的场标签、位置和系数，以及 $n,T,\epsilon$ 和上述界。它最多在 $[0,T]$ 中查询 $n+1$ 次，每次取得 $K_A(t_i)+e_i$，其中 $|e_i|\le\epsilon/T^2$。时刻可重复，允许提前停止，下一时刻和最终估计都可以是先前读数的任意确定性函数。误差允许有相关性。输入没有提供其他关联函数或模型中未知的场协方差。

对允许的输入和读数误差取绝对误差的上确界，再对策略取下确界，记为 $\mathcal R_n(T,\epsilon)$。对抽象谱类，输入由式 (1) 至 (2) 给定。对下文的场论比较类，策略还知道观测量的上述表达式。两种情形都按最坏输入评价。

### 1.2　定理

令

$$
m=\min\{n+1,\lceil\log_2(1/\epsilon)\rceil\},\qquad
m=n+1\ \text{当 }\epsilon=0.
$$

则 $m\ge2$，且

$$
\boxed{\frac{1}{210m^2T^2}\le \mathcal R_n(T,\epsilon)
\le \frac{1}{T^2}\min\!\left\{1,\frac{5000}{m^2}\right\}.} \tag{3}
$$

常数用于给出可核查的界。结论是误差阶相同，具体误差常数仍可优化。上界只用预先指定的等距时刻。下界在四维局域无质量自由标量场的双相混合模型中已成立。对每组 $n,T,\epsilon$，下界所用的同一个 $A_m$ 可在选定策略前公布。它含 $6m+1$ 个单场项，故定理允许观测量随精度要求变化。

证明的关键是量词次序。对给定的观测量，需要有一条固定的参考曲线。对策略在这条曲线上选出的任意一组时间，再构造两个允许的模型。它们在这些时间上与参考曲线一致，但零能权重不同。若观测量本身取决于策略选出的时间，这个论证就无法用于预先知道观测量的策略。

## 2　任意采样时刻共同适用的插值空间

令 $x=TE$、$s=t/T$，记 $\mathcal H=L^2((0,\infty),x\,dx)$，$e_a(x)=e^{-ax}$。下文的函数内积对第一个变量取复共轭。取 $1\le r\le m$ 个不同的任意时刻 $s_i\in[0,1]$。定义

$$
\lambda_i=2+s_i,\qquad V=\operatorname{span}\{e_{\lambda_i}\}_{i=1}^r,
\qquad N=6m,\quad b_j=\frac94+\frac{j}{2(N+1)},\quad
W=\operatorname{span}\{e_{b_j}\}_{j=1}^N . \tag{4}
$$

**插值引理。** $W$ 只依赖于 $m$。对每一组上述时刻，存在取值于 $\mathbb R$ 的 $q\in W$，满足

$$
\int_0^\infty x e^{-(2+s_i)x} q(x)\,dx=1\quad(1\le i\le r),
\qquad \|q\|_{\mathcal H}\le7m . \tag{5}
$$

### 2.1　指数和的端点估计

设 $U$ 由互异正指数 $a_1,\ldots,a_d$ 对应的 $e_{a_j}$ 张成，$D_U=2\sum_j a_j$。记 $\|\cdot\|_0$ 为 $L^2(dx)$ 范数。对所有 $f\in U$ 和 $y\ge0$ 有

$$
 |f(y)|^2\le D_U\int_y^\infty |f(x)|^2\,dx,\qquad
 \|f\|_0^2\le D_U\|f\|_{\mathcal H}^2,\qquad
 |f(y)|\le D_U\|f\|_{\mathcal H}. \tag{6}
$$

第一式的端点情形是经典指数和估计，见 Erdélyi [5] 引理 12.4。这里给出直接证明。在 $L^2(dx)$ 中取 $U$ 的一组正交归一基 $u_j$。算子 $-d/dx$ 保持 $U$，在原指数基下的迹是 $\sum_j a_j$。在正交归一基下取迹并分部积分，得到

$$
 \sum_j |u_j(0)|^2
 =2\operatorname{Re}\sum_j\langle u_j,-u'_j\rangle_0=D_U .
$$

无穷远的边界项为零。Cauchy–Schwarz 不等式给出端点界。把它用于 $f(y+\cdot)\in U$ 得到第一式。对 $y$ 积分并交换非负积分次序得到第二式。合并两式即得第三式。

### 2.2　固定空间对任意选点空间的投影

记 $\Pi_W$ 为 $\mathcal H$ 中的正交投影。我们证明

$$
\|(I-\Pi_W)f\|_{\mathcal H}\le \tfrac12\|f\|_{\mathcal H}
\qquad (f\in V). \tag{7}
$$

取 $g\in W^\perp$ 且 $\|g\|_{\mathcal H}=1$。定义

$$
 L_g(z)=\int_0^\infty x\,\overline{g(x)}e^{-zx}\,dx .
$$

它在 $\operatorname{Re}z>0$ 解析，且 $|L_g(z)|\le(2\operatorname{Re}z)^{-1}$。正交性给出 $L_g(b_j)=0$。在 $\operatorname{Re}z\ge1/2$ 上，除去每个零点对应的半平面因子可得

$$
 |L_g(z)|\le\prod_{j=1}^N\left|\frac{z-b_j}{z+b_j-1}\right|.
$$

确切地说，除法产生的奇点均可去，直线 $\operatorname{Re}z=1/2$ 上每个因子的模为一。在半径趋于无穷的半圆弧上，有限乘积一致趋于一。对半圆盘使用最大模原理即得该式。取正向圆周 $\mathcal C$ 为 $|z-5/2|=1$。其上分子至多 $5/4$，分母至少 $11/4$，故 $|L_g|\le2^{-N}$。

对 $f=\sum_i c_i e_{\lambda_i}$，置 $R(z)=\sum_i c_i/(z-\lambda_i)$。在 $\operatorname{Re}z=-1$ 上，

$$
 R(z)=-\int_0^\infty e^{zx} f(x)\,dx,\qquad
 |R(z)|\le\|f\|_0/\sqrt2\le \sqrt{3m}\,\|f\|_{\mathcal H}.
$$

最后一步使用 $D_V\le6m$。函数 $R(z)\prod_i(z-\lambda_i)/(z+2+\lambda_i)$ 在该直线右侧解析，在无穷远趋于零，且直线上乘积的模为一。再次使用最大模原理。在 $\mathcal C$ 上 $|z-\lambda_i|\ge1/2$ 且 $|z+2+\lambda_i|\le17/2$，因此

$$
 \sup_{\mathcal C}|R|\le 17^m\sqrt{3m}\,\|f\|_{\mathcal H}.
$$

所有 $\lambda_i$ 都在圆内。由留数定理和圆周长 $2\pi$，

$$
 |\langle g,f\rangle_{\mathcal H}|
 =\left|\frac{1}{2\pi i}\oint_{\mathcal C}R(z)L_g(z)\,dz\right|
 \le\sqrt{3m}\left(\frac{17}{64}\right)^m\|f\|_{\mathcal H}.
$$

$3\cdot17^2<32^2$，且相邻系数之比至多 $\sqrt2\cdot17/64<1$。对所有这样的 $g$ 取上确界即得式 (7)。整个估计没有使用采样时刻之间的最小距离。

### 2.3　从投影得到插值函数

由式 (7)，$\|\Pi_W f\|_{\mathcal H}\ge\sqrt3\|f\|_{\mathcal H}/2$。因此 $\Pi_W f\mapsto f(0)$ 在 $\Pi_W V$ 上定义良好。由式 (6) 其范数至多 $12m/\sqrt3<7m$。用有限维 Riesz 表示定理取其代表元 $q\in\Pi_W V$。由于各指数函数均取值于 $\mathbb R$，可取同样取值的代表元。对 $f=e_{\lambda_i}$ 使用 $\langle q,\Pi_W f\rangle_{\mathcal H}=\langle q,f\rangle_{\mathcal H}$，即得式 (5)。

下面给出可直接检查的矩阵形式。令 $w(x)=(e_{b_j}(x))_{j=1}^N$ 为列向量，定义

$$
 G_{jk}=(b_j+b_k)^{-2},\qquad J_{ij}=(\lambda_i+b_j)^{-2},\qquad
 C=JG^{-1}J^\top .
$$

$G$ 是 $W$ 的 Gram 矩阵。$C$ 是投影后的 Gram 矩阵，式 (7) 保证它正定。用 $\mathbf 1$ 表示 $r$ 维全一列向量，则

$$
 c=G^{-1}J^\top C^{-1}\mathbf1,\quad
 q(x)=c^\top w(x),\quad Jc=\mathbf1,\quad
 c^\top Gc=\mathbf1^\top C^{-1}\mathbf1\le49m^2 . \tag{8}
$$

这些等式只用到 $\int_0^\infty xe^{-ax}dx=a^{-2}$。重复时刻只保留一个约束。

## 3　同一个观测量与两组局域场

### 3.1　预先指定观测量

在同一空间位置取

$$
 A_m=F(2T)+\frac{1}{5N}\sum_{j=1}^N Y_j(b_jT). \tag{9}
$$

这是单场项的线性组合，各项的欧氏时间位于 $[2T,11T/4]$。查询时间 $t$ 指整个组合与其反射之间增加的平移量。即便 $t=0$，反射前后的场也彼此分离。

记

$$
 h(x)=\frac{G^{-1/2}w(x)}{5N}.
$$

这里取正定平方根。$G^{-1/2}w$ 的各分量构成 $W$ 在 $\mathcal H$ 中的正交归一基。它们在 $x$ 处的取值向量的长度等于该点求值泛函的范数。由式 (6) 和 $D_W=2\sum_j b_j=5N$，

$$
 \|h(x)\|_2\le1,\qquad
 \int_0^\infty x\|h(x)\|_2^2\,dx=\frac{1}{25N}. \tag{10}
$$

定义一条与查询时刻无关的无量纲参考曲线

$$
 B(s)=1+\int_0^\infty xe^{-sx}
       \big(e^{-4x}+\|h(x)\|_2^2\big)\,dx .
 \tag{11}
$$

### 3.2　场的定义与正谱

取 $N+1$ 个独立的四维无质量自由标量场 $\Phi_0,\Phi_1,\ldots,\Phi_N$，记 $\Phi=(\Phi_1,\ldots,\Phi_N)^\top$。同一场在相同空间位置、正欧氏时间间隔 $d$ 的二点函数归一化为

$$
 \frac{1}{d^2}=\int_0^\infty E e^{-dE}\,dE .
$$

这由无质量壳测度 $d^3p/(2|\mathbf p|)$ 的径向积分得到，常数已吸收在场的尺度中。场的线性组合和加常数保持局域性。对单场项的反射关联，时间 $aT$ 与 $bT$ 给出因子 $e^{-(a+b+s)x}$，其中两个场的时间相加。

给定式 (4) 中任意一组查询时刻，取式 (8) 中的 $c$，令

$$
 \delta=\frac{1}{210m^2},\qquad
 v=\frac{G^{1/2}c}{14m},\qquad \|v\|_2\le\frac12.
$$

用 $\xi=\pm1$ 标记两个候选模型。每个模型内各取 $\sigma=\pm1$ 两个等概率相，在相内定义

$$
 \begin{aligned}
 Y&=G^{-1/2}\Phi,\\
 F&=\sqrt{1-\|v\|_2^2}\,\Phi_0+\xi v^\top\Phi
      +\sigma\,T^{-1}\sqrt{1-\xi\delta}\,I .
 \end{aligned} \tag{12}
$$

线性变换可逆，因为 $G$ 正定且 $\|v\|_2\le1/2$。每个相继承自由场的正能谱、反射正性和唯一的 Fock 真空。两个相可由 $F$ 的平均值区分，有限相空间上两点都有正概率。混合平均值为零，而相内平均值平方的均值为

$$
 S_\xi(A_m)=0,\qquad P_\xi=T^{-2}(1-\xi\delta). \tag{13}
$$

两模型的场标签、插入时刻和组合系数均由式 (9) 给定。模型之间可变的是未提供给策略的关联和相内平均值。令 $\mathcal K_\xi(s)=T^2 K_{A_m,\xi}(sT)$，由独立场的协方差得到

$$
 \begin{aligned}
 d_\xi(x)&=e^{-4x}+\|h(x)\|_2^2+2\xi e^{-2x}v^\top h(x)\\
   &=(1-\|v\|_2^2)e^{-4x}+\|h(x)+\xi e^{-2x}v\|_2^2,\\
 \mathcal K_\xi(s)&=1-\xi\delta+\int_0^\infty xe^{-sx}d_\xi(x)\,dx .
 \end{aligned} \tag{14}
$$

平方和给出 $d_\xi\ge0$。由式 (10) 和 $\|v\|_2\le1/2$ 得 $d_\xi(x)\le1+1+1=3$。恢复能量变量，正能测度为 $E\,d_\xi(TE)\,dE$，从 $0$ 积到 $u$ 至多为 $3u^2/2$。零时刻的总权重满足

$$
 \mathcal K_\xi(0)\le 1+\delta+\frac1{16}+\frac1{25N}
      +\int_0^\infty xe^{-2x}\,dx
 =1+\delta+\frac1{16}+\frac1{25N}+\frac14<2 .
$$

故式 (2) 全部成立。参考曲线本身也可由同一构造取 $v=0$、零能权重 $T^{-2}$ 得到。

### 3.3　零能项与正能项的精确抵消

将式 (8) 代入交叉项。因为 $N=6m$，

$$
 2v^\top h(x)=\frac{2c^\top w(x)}{14m\cdot5N}=\delta q(x).
$$

因此

$$
 \mathcal K_\xi(s)-B(s)=
 \xi\delta\left(\int_0^\infty x e^{-(2+s)x}q(x)\,dx-1\right). \tag{15}
$$

式 (5) 给出 $\mathcal K_+(s_i)=B(s_i)=\mathcal K_-(s_i)$，同时 $|P_+-P_-|=2\delta/T^2$。两模型各自的正能谱处处非负。相消发生在两模型与参考曲线的差值中。

## 4　自适应策略的下界

### 4.1　采样次数限制精度

若 $m=n+1$，固定任意确定性策略。把式 (9) 和各项预算交给它，每次在时刻 $t$ 返回 $T^{-2} B(t/T)$。收集它访问的不同时间，至多有 $m$ 个。若它没有查询，补取一个时间来定义模型即可。

对这些时刻使用第 3 节构造，得到两个固定输入。用其中任何一个输入的精确读数重新运行策略。首次采样由相同的已知信息决定。若前 $j$ 个读数相同，下一时刻或停止决定也相同，而式 (15) 保证该时刻的读数仍相同。由归纳法，两次运行得到完全相同的时间序列和最终估计。这个证明允许策略不连续，也允许重复查询。

任何一个共同估计与两个 $P_\xi$ 中至少一个的距离不小于二者差值的一半。这就给出式 (3) 左端。对于有误差预算的策略，读数误差全为零仍在预算之内。

### 4.2　读数误差限制精度

若 $m<n+1$，则 $m=\lceil\log_2(1/\epsilon)\rceil$。在构造中固定 $m$ 个不同节点

$$
 s_0=0,\qquad s_j=\frac14+\frac{j}{2m}\quad(1\le j<m).
$$

记 $D_\xi(s)=\mathcal K_\xi(s)-B(s)$。这些节点都是 $D_\xi$ 的零点。由式 (14)，其非常数项对应的密度乘子 $2\xi e^{-2x}v^\top h(x)$ 的绝对值至多为 $e^{-2x}$。故可在积分号下求导，且

$$
 \sup_{s\in[0,1]}|D_\xi^{(m)}(s)|
 \le\int_0^\infty x^{m+1}e^{-2x}\,dx=\frac{(m+1)!}{2^{m+2}} .
$$

对这 $m$ 个零点使用 Lagrange 插值余项，得到

$$
 |D_\xi(s)|\le\frac{m+1}{2^{m+2}}\prod_{j=0}^{m-1}|s-s_j|
 \le\frac{m+1}{2^{m+2}}\left(\frac34\right)^{m-1}
 \le 2^{-m}\le\epsilon . \tag{16}
$$

倒数第二步用到 $(m+1)(3/4)^{m-1}$ 在 $m=2$ 时等于 $9/4$，其后不增。因而整个时间窗都可以返回同一条参考曲线。即使提供整条带有上述绝对误差的曲线，仍有式 (3) 的下界。节点含 $0$，两个模型的零时刻读数也精确相等。

## 5　达到相同误差阶的等距方案

这里采用 He [4] 第 2 节的多项式，列出推导以核对上界与下界使用的单位和读数条件。取 $1\le k\le n$，查询 $t_j=jT/k$，$0\le j\le k$。令 $\ell=\lceil k/3\rceil$，$C_\ell(\cos z)=\cos(\ell z)$ 为第一类 Chebyshev 多项式。定义

$$
 Q_\ell(y)=\frac{1-C_\ell(2y-1)}{2\ell^2(1-y)},\qquad
 p(y)=yQ_\ell(y)^3=\sum_{j=0}^k a_jy^j .
$$

在 $y=1$ 按连续性定义。分子含因子 $1-y$，故 $\deg p\le3\ell-2\le k$。当 $2y-1=\cos z$ 时，

$$
 Q_\ell(y)=\left|\frac1\ell\sum_{r=0}^{\ell-1}e^{irz}\right|^2,\qquad
 0\le Q_\ell(y)\le\min\{1,1/[\ell^2(1-y)]\}\quad(0\le y<1).
$$

因此 $p(1)=1$。对 $u>0$，函数 $e^{u/3}-e^{-2u/3}$ 的导数为 $(e^{u/3}/2+e^{u/3}/2+2e^{-2u/3})/3$，由算术平均与几何平均不等式至少是 $2^{-1/3}$。从零积分可得

$$
 0\le p(e^{-x/k})\le
 \min\{1,(\Lambda/x)^3\},\qquad
 \Lambda=2^{1/3}k/\ell^2 .
$$

记 $\widetilde\mu(D)=T^2\mu_A(\{E:TE\in D\})$。由式 (2)，$\widetilde\mu((0,x])\le 3x^2/2$。把上述上界写成对区间示性函数的积分，得到正能部分对估计的贡献

$$
 0\le\int p(e^{-x/k})\,d\widetilde\mu(x)
 \le\int_\Lambda^\infty 3\Lambda^3 u^{-4}\,\widetilde\mu((0,u])\,du
 \le \frac92\Lambda^2 .
$$

展开平方和可知 $Q_\ell$ 是 $C_r(2y-1)$、$0\le r<\ell$ 的凸组合。对 $r\ge1$，各根均位于 $(0,1)$，系数符号交替，系数绝对值之和等于 $C_r(3)\le(3+\sqrt8)^r\le6^r$。常数项多项式 $C_0=1$ 也满足此界。多项式乘积的系数绝对值之和至多是各自绝对值之和的乘积，故 $\sum_j|a_j|\le 6^{3(\ell-1)}\le6^{k-1}$。

令 $Y_j^{\rm obs}$ 为第 $j$ 个有误差的读数。减去上述单侧区间的中点，定义

$$
 \widehat P=\sum_j a_jY_j^{\rm obs}-\frac{9\Lambda^2}{4T^2},\qquad
 T^2|\widehat P-P_A|\le\frac94\Lambda^2+6^{k-1}\epsilon . \tag{17}
$$

取 $k=\lceil m/4\rceil$，则 $k\le n$。因 $\ell\ge k/3$、$k\ge m/4$ 和 $2^{2/3}<8/5$，首项至多为 $(9/4)(8/5)3^4 4^2/m^2$。又因 $\epsilon\le2^{1-m}$ 且 $k-1<m/4$，第二项至多为 $2^{1-m/4}$。由 $e^u\ge u^2/2$ 和 $\log 2>1/2$ 得 $m^2 2^{1-m/4}\le256$。两项之和小于 $5000/m^2$。常数估计 $1/T^2$ 的误差至多为 $1/T^2$，可根据事先已知的界选取两者中较小者。式 (3) 得证。

## 6　核验与适用范围

**解析核验。** 式 (6) 到式 (8) 只依赖查询点数和各点所在区间。时刻完全相同可以合并，任意接近的时刻也满足同一界。式 (14) 同时给出正谱、低能权重和总权重。式 (15) 检查了交叉项的符号和因子二。式 (16) 控制整个时间窗。式 (17) 的查询次数在允许范围内，且误差使用确定性绝对值界。

**代数核验。** 同目录的 verify.rb 用有理数计算式 (8)，并由式 (12) 的场协方差矩阵

$$
 \begin{pmatrix}
  1&\xi c^\top/(14m)\\
  \xi c/(14m)&G^{-1}
 \end{pmatrix}
$$

直接求和，核对式 (15) 的抵消。具体做法是令 $a=(2,b_1,\ldots,b_N)$、$d=(1,1/(5N),\ldots,1/(5N))$，以上述矩阵为 $\Gamma_\xi$，计算

$$
 \mathcal K_\xi(s)=1-\xi\delta+
 \sum_{j,k=0}^N\frac{d_jd_k(\Gamma_\xi)_{jk}}{(s+a_j+a_k)^2}.
$$

举例而言，$m=4$ 时每个候选模型的零能权重与参考值相差 $1/(3360T^2)$，两者相差 $1/(1680T^2)$。核验程序检查两个模型会让同一确定性策略选出相同的时刻，并在每一步给出相同的读数。示例是对恒等式的有限次检查。任意时刻和任意次数的结论由第 2 至 5 节证明。

**对 YM-E10 的含义。** 对同一个对角观测量，仅仅把查表时刻交给确定性策略选择，无法改善式 (3) 的最坏误差阶。底层模型可以没有正能隙，零能贡献来自相内均值。式 (3) 给出的是恢复这部分贡献的精度，并未建立向指定 Yang–Mills 相传递所需的共同正指数衰减率。

以下条件决定了哪些问题仍需独立论证。

- 下界中的 $A_m$ 随 $m$ 变化，但在查询之前已固定。对跨越全部精度要求的某一个预定 Wilson 观测量，需要针对该观测量的额外谱信息。
- 自由标量模型表明正谱和式 (2) 本身允许这种不确定性。在指定的 Yang–Mills 族中得到同一下界还需满足相应的规范约束和关联恒等式。额外观测量或混合矩阵元也可能增加信息量。
- 误差可按时刻相关。随机选点的期望风险、独立随机误差和通过重复观测降低方差需要各自的概率模型。式 (3) 限定于确定性最坏误差。
- 读数取自极限关联函数。将该界用于有限格距和有限体积的数据需要把两种误差都计入读数预算。这里没有作格距与采样次数同时变化的极限。指数基的 Gram 矩阵可能条件很差，式 (8) 是精确代数构造。有限精度求逆的可靠性需要另行估计。

## 7　来源与本文的工作

研究对象是 [Physics Commons 的 YM-E10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E10/)，属于 [PC-141 的 Yang–Mills 专题](https://openrsi.foundation/openrsi-physics/yang-mills/)。相对于 [4]，这里处理任意时刻及确定性自适应选点。第 2 节给出与查询时刻无关的插值空间，第 3 至 4 节用它构造预先固定观测量的下界。第 5 节使用 [4] 的等距上界方法。本文的证明尚待独立评阅。

1. Grigory I. Rubtsov，[Physics Commons #5096](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096)。版本 ec5668bc8151bb25fd819328c6562914b4fa2aa6 的 selection.tex 第 1 节定理 1、2 和附录 A common power law before time differencing 中标记为 low 的公式。本文以正谱表示及低能界为前提。
2. Denis Titov，[Physics Commons #6429](https://github.com/OpenRSI-Foundation/physics-commons/issues/6429)。主定理处理已知任意阶局域读数时的相选择问题，说明各相均值的作用。
3. Haoyu Sun，[Physics Commons #7249](https://github.com/OpenRSI-Foundation/physics-commons/issues/7249)。定理 2 研究利用其他局域观测量的正则化投影，与这里的单列读数条件有别。
4. Jinchen He，[Physics Commons #7941](https://github.com/OpenRSI-Foundation/physics-commons/issues/7941)，[固定版本证明](https://github.com/Greyyy-HJC/PC-141-E10/blob/c513d4cadf1e05e8799fe0d1e6851cb5c262ad54/proof.md)。第 1 节式 (1) 至 (2) 给出归一化和等距采样结论，第 2 节给出多项式估计，第 4 节包含自由场构造及全窗有界误差下界。
5. Tamás Erdélyi，[Inequalities for exponential sums](https://arxiv.org/abs/1602.02315)，arXiv:1602.02315v1，PDF 第 13 页，引理 12.4。取文中的指数为 $1/2-a_j$ 即得式 (6) 的端点情形。
6. Arthur Jaffe、Edward Witten，Quantum Yang–Mills Theory，[Clay 官方问题说明页](https://www.claymath.org/millennium/yang-mills-the-maths-gap/)所列 PDF 第 6 页第 4 节。完整问题要求在同一四维理论中建立存在性和正质量隙。
