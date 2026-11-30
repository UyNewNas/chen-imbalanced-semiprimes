# 第 1–3 轮：归约及移动余数卷积

基准源码：[introduction.tex](../../paper/release-20261106/en/introduction.tex)、[argument.tex](../../paper/release-20261106/en/argument.tex)、[analytic-appendix.tex](../../paper/release-20261106/en/analytic-appendix.tex)。公式 label 为稳定定位符。以下保存会话中的推导与补证，所有“通过”均为局部数学审查，不是独立同行评议或 Lean 认证。

## 第 1 轮：最终归约

D_b(N)=D_{1,2}(N)-B_b(N)，按不同素数加项 p 计数。r=1 留在好项；平方 r=q 对 b<1 属坏项；排除 0、1。设 beta=b/(1+b)，坏半素数的极限质量为

$$J_b=\int_\beta^{1/2}\frac{dt}{t(1-t)}=\log(1/b).$$

无排序因子 2。由 liminf D_{1,2}/H_N >= c 和 limsup B_b/H_N <= K J_b 得结论。K=8452171/1250000，c=49044063/25000000。有限标量余量见 03；正文末尾使用 96 项正 atanh 级数尾界。不能由最后算术成立反推 c,K 的解析输入成立。

## 第 2 轮：主方差和谱估计

锁定 Proposition Restricted medium convolution，label prop:current-medium / eq:current-medium-ranges。x=UV，theta=7/32（此处 theta 指谱指数），c0*x<=|a|<=x^(1+kappa)，0<=kappa<=sigma/100。四个条件为：

- Q1 < U x^(-sigma)
- U^2 Q2 Q3^2 < x^(1-8sigma)
- |a|^theta U Q1 Q2^5 Q3^2 < x^(2-15sigma)
- U^(1+2theta) Q1 Q2^(5-2theta) Q3^(2+2theta) < x^(2-15sigma)

目标是三个分离有界模数系数的带符号 discrepancy 为 O_A(x log^(-A)x)，并非任意 0.599 水平的 BV。

### M-001（PATCH，S2）：零频清理

ana:clean-set、ana:gram、ana:principal-variance（约 190–294 行）。清理后零频不应无误差地等同 M+P。令 ell=qd~Y，r,s~R，z=x^(1/(loglog x)^3)，核 c_ell(r,s)=phi(ell rs)/(ell rs phi(ell r)phi(ell s))。完整 Gram 展开包含 r,s 不互素、s 与 ell 不互素、n1,n2 不互素及近邻等元组。

权重 V phi(ell)c_ell(r,s) ≪ V(log x)^C/(YR^2)。r,s 的公共粗糙因子 p>z 由 sum 1/p²≪1/z 控制，p|ell 同理用 sum_{p|ell,p>z}1/p≪log x/z；n1,n2 公因子利用固定 n1,p 后的 CRT，数量 O(U/(Yp)+1)；近邻 |n1−n2|<=U log^(-Csep)x 给 O(U/(Y log^Csep x)+1)。按固定除数矩吸收权重，故

$$Z_{\rm clean}=M+P+O_A(VU^2/(Y\log^A x)+x\log^C x).$$

Y/U 有固定幂次节省，第二项可吸收。零频补证明必须与原始同余方差清理区分；后者见第 3 轮。

### 辅助 SW 主方差（PASS-LOCAL）

d_r(b)=A_r(b)-B_r/phi(ell)，特征标正交：
sum_b^* |d_r(b)|² = phi(ell)^(-1) sum_{chi≠chi0}|sum_{(n,r)=1} alpha_n chi(n)|²。
ell=fk，保留 (n,k)=1，不能忘记诱导特征标在非单位上的零值。对 f~F，大筛的累计界 O(U(U/F+F))；大导子从 log^b x 开始，和 k 后得到 O(U² log^(2-b)x+UY)。小导子用辅助 SW，tau(k)^C0 与 tau(r)^C0 分别求平均。加权 BDH 和 Gram 正半定核给 0<=P≪_A VU²/(Y log^A x)。原稿 ana:filtered-BDH 与 ana:principal-variance。

### 精确互反相位（PASS-LOCAL）

eq:current-retained-phase 由 CRT 与互反公式给出主倒数相位乘以

$$e\left(\frac{a h}{qd w_1w_2 n_1}\right).$$

不能置为 1。H~QDR²/V log^5 x，第二相位的振幅 O((|a|/x)log^5 x)；五个坐标归一化、一次混合偏求和，代价 x^(5kappa+o(1))。公共 h 区间先冻结，不得依赖谱水平。ana:E3-bare-reduction、ana:W2-definition、ana:first-Cauchy、ana:W4-expansion：两次 Cauchy 后只能扩大非负平方的外层，保留内层的可逆性条件；交叉互素分割与乘积截断 Fourier 分离分别处理。

### 外部谱输入的边界与重推

冻结稿 references.tex：Drappeau Lemma 4.3（尖点转换），Assing–Blomer–Li arXiv:2005.13915v1 Lemmas 3.1–3.2（算术乘数及旧形式），Pascadi arXiv:2404.04239v3 / Forum Math Pi 14 e8，Lemma D、Proposition E、Lemma H、Theorems A,J；Maynard I arXiv:2006.06572v2 Lemma 13.2；Kim–Sarnak 指数 7/32。以前的会话对这些输入做了适用性核对；本分支不复制第三方文章，不视为重新证明这些定理。尤其应逐项核实 ABL packet 范数、正则/连续/全纯谱测度、公共 m 区间及各频率分块的条件。

u=nu*n，nu|a^infty，(n,a)=1，(a,z)=1；尖点相位与乘数移除后系数 beta(nu*n,z)e(-n/z)，平方代价 (|a|nu)^theta。不可假定旧形式共享同一特征值。令 L=Y/nu，T0=|a|PY/C²，Y0²~T0/Z，P0=PC²Z/(T0+Z)。正则谱两侧平方范数分别为 (T²+L/Z)B_nu² 和 P(T²+P/Z)；恢复尖点归一化并按谱参数分层求和，得

$$|\mathcal L_{P,\rm reg}|^2\ll x^\epsilon P_0\sum_{\nu|a^\infty}(|a|\nu)^\theta(L+Z+T_0)(P+Z+T_0)B_\nu^2.$$

例外谱关键是 X=1/Y0，X0=1+Z/L：
1+X^tau <=2(1+X/sqrt(X0))^tau(1+X0)^(tau/2)。
将后因子放入固定水平 n 侧的谱范数，m 侧使用公共区间水平平均。乘数平方代价与额外因子相消：
$(|a|\nu)^\theta[PX^2/(X_0(P+Z)^2)]^\theta\asymp[C^2 Z/((L+Z)(P+Z)^2)]^\theta$。
得到 ana:spectral-polynomial 的额外项 P0(C²Z)^theta(Y+Z)^(1−theta)(P+Z)^(1−2theta)B²。该尺度推导未发现多出的移动余数幂次；最终完整谱论适用性仍需按外部原文逐式验收。

ana:scale-substitution 取 D=UR,C=URS,Z=S²,Y=UR²S³/V。归一化单项式为
D0=U²R²S/x；D1=|a|^theta UQR²S^5/x²；D2=U^(1+2theta)QR^(2+2theta)S^(5−2theta)/x²。
得到 W_bare≪U²/Q x^eps [D0^(1/2)+((1+|a|/x)D1+D2)^(1/4)]。
加相位损失后节省 4sigma−5kappa 和 15sigma/4−21kappa/4，最坏分别 3.95sigma、3.6975sigma。E1、E2 的目标是 U²/(DQ)x^(-sigma/2)。该最终指数预算成立。

额外模数界：令 n=log_x U,q=log_x Q1,u=log_x Q2,v=log_x Q3，有
q+u+v=7/8(q−n)+3/8(2n+u+2v)+1/8(n+q+5u+2v)，故 q+u+v<153/256−23sigma/4+O(1/log x)。0.599 仅可作全局支撑便利界。

## 第 3 轮：乘积碰撞和原始离散方差

### ana:multiplicity-bound（独立局部证明）

b(z,y) 计 s1,s2~S,f~F,0<|h_i|<=H,z=s1s2,y=f(h1s1−h2s2)≠0。证明
$$\sum_z\sum_{u\ne0}b(z,\nu u)^2\ll x^\epsilon(1+H/S)H^2S^2F/\nu.$$
固定 z,y，分解 s1s2=z,fk=y 的数目为 tau(z)tau(|y|)，先用 Cauchy。记 M(s1,s2,k) 为频率对数；s1=ga,s2=gb,(a,b)=1，碰撞差是 (jb,ja)，故 M≤O(1+Hg/S)。取 c=(f,nu),d=nu/c，则 d|k 且 f 数≤2F/c。k=gk'≠0，d/(d,g)|k'，非零倍数只有 O(HS(d,g)/(gd)) 个。固定 a,h1,k'，由 h2*b=h1*a−k'≠0，分解 b,h2 的数≤x^eps。固定 g,d 的一次矩≤x^eps H²S²(d,g)/(g²d)。求和时使用
sum_g (g,d)/g²≪tau(d)，sum_{g≤2S}(g,d)/g≪tau(d)(1+log S)，再求 c|nu，完成 1/nu 节省。非零条件不可删。

### 退化同余元组、移动平移矩（局部补证）

始终令 v_i=mn_i−a≠0 后再用除数函数。把 mn 合并为 w，分解数≤tau(w)。固定 ell~Y 的 T_J= sum_{w~x,w≡a(ell),w≠a} tau(w)tau(|w−a|)^J 需用 ana:shifted-divisor 的非零移位除数矩；通过符号/二进分块与 Shiu 型估计，要求 ell 与长度有固定幂次余量。目标 T_J≪(x/ell)tau(ell)^C log^C x。对两个差值用 Cauchy，另一 n 的同余计数 O(U/ell+1)，总方差绝对量≪ VU²/Y log^C x。此界允许对 tau(|v_i|) 做对数截断。

r,s 共粗糙 p>z 时，ell*s|v2 蕴含 ell*p|v2，即使 p|ell 仍成立（乘积模数，不是 lcm）；固定 m,n1,r,p 后 n2 落在模 ell*p 的唯一原始余数类，个数 O(U/(Yp)+1)。s 与 ell 的公共因子同样处理。n1,n2 公因子由 CRT，近邻由短同余区间。误差总计 ≪ VU² log^C x/(Yz)+x log^C x+VU² log^(C−Csep)x/Y，适当选择 Csep 后可吸收。S2' 中 (m,s)>1 也用粗糙公因子和 sum_{p|s} 权重，得到 VU² log^C x/(Yz)。注意这些补证的全权重、Shiu 短区间边界以及截断顺序仍须在 Lean/最终稿中逐式实现，不得以本段摘要替代原始估计。

精确相等项 mn=a 先去除，最后恢复，分解数 tau(|a|)=x^o(1)。一阶成本 YR x^o(1)；清理 n1=n2 后双相等不可能，单相等恢复成本 R(U+Y)x^o(1)；乘外层 Cauchy 得 sqrt(xYR)x^o(1)≤x^(1−sigma/6+o(1))。nu|a^infty 的乘数数目 x^o(1) 由任意 eps Rankin 及 Euler 乘积（分素因子大小）得到。

### 结论及形式化提醒

前三轮对解析附录的 17 个环节做了阶段性检查，M-001 有补证，碰撞引理有独立证明。此前“17/17 通过”仅表示审查覆盖，不构成完整形式化或独立同行评议。尤其是谱输入到谱多项式、移位除数均匀性、所有退化项的完整加权合并，仍需保留明确证明义务。不得直接以本报告充当 theorem 证明。