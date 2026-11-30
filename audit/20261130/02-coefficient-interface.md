# 第 4 轮：系数分解、实际 prime-product 插入

原稿：[coefficient-appendix.tex](../../paper/release-20261106/en/coefficient-appendix.tex)，[sieve-appendix.tex](../../paper/release-20261106/en/sieve-appendix.tex)。对应工程中的 P4 / P3 signed PP 接口仅作定位，不代表工程节点已经完成。

## 选定子集三因子分解（PASS-LOCAL）

coef:full-squares、coef:selected-squares、coef:three-monomials。
局部 x=UV，令 theta_cov=log_x(N)*ell+2zeta，D=x^(theta_cov−2zeta)，A=Ux^(−zeta)，谱指数 theta=7/32。选定槽乘积 B=x^b，容量 C=D/(AB)。已分配未选槽乘积 P1,P3，下一槽 p 的补集平方给 BP1P3p²≤D，故 p²≤(A/P1)(C/P3)，至少一组可接收。整个槽分配只依赖整盒端点、U，不能依赖个别素数或 discrepancy 符号。

v0=2theta_cov−1，u0=min{[2−(2+2theta)theta_cov]/(3−4theta),[2−2theta_cov−alpha0 theta]/3}。b 在该区间时，
A²B2B3²≤D²/B≤x^(1−4zeta)；
N^theta AB1B2^5B3²≤N^theta D²B³≤x^(2−4zeta)；
A^(1+2theta)B1B2^(5−2theta)B3^(2+2theta)≤D^(2+2theta)B^(3−4theta)≤x^(2−(4+4theta)zeta)。
C<1 时用全平方贪心分配到 A,D/A，B3=1，D/A<B，第一式 AD≤x^(23/24−5zeta/2)，后两式因 B 的指数为正而改善。空组用单位质量。

## M-004（PATCH/S2）：三槽 W 备用分支的容量不变量

W(t3)=153/256−3t3/8，u2−v0=(5−theta−8theta_cov)/3（基准 alpha0=1），所以 theta_cov≤W(t3) 时宽度至少 t3。另有 1−153/256−2(25/128)=3/256 的初始化余量。必须保留 W 的初始化门槛与辅助覆盖层，不可当作任意三槽候选。

三容量首次全部拒绝 p 时，原乘积 P1,P2,P3 满足 P1P2P3p²≤D 且 P1p>A。新第二组 B=P2p，C'=D/(AB)，有 ABP3<P1P2P3p²≤D，故旧第三组无需重排且 P3≤C'。第二组原容量拒绝意味着 B>x^v0；p 不大于第三槽给 B≤x^(v0+t3)≤x^u0。以后全平方变为剩余两容量的乘积条件，继续贪心。此补证不需要加大原稿层级。
普通下界起点：A(t)=(1+t)/2 与 W(t) 交于 25/224，值 249/448；t3≤t1 给 max{A(t1),W(t3)}≥249/448。固定缓冲与整盒覆盖需在局部重标度前预留。不要把物理筛水平 lambda 和辅助分解 ell 混同。

## 实际系数、符号与支撑

coef:tensor-identity：公共半开素数标签，M=prod m_I!；N_J/M 是归一化卷积，平方自由限制仅在物理系数中保留。三组各以 M_j=prod m_{I,j}! 归一化后为 one-bounded，外部标量 M1 M2 M3/M。标记重数保留在外标量，只有残余排序槽除阶乘。小素数 beta 与粗糙因子唯一分解，按物理符号贴 beta±；平方碰撞用 p²|q,p≥N^eta0 产生 (N+D*)N^(−eta0+o(1))，精确积=N 单列，不能 tau(0)。

低秩支撑：上界 19/48、普通下界 38/125、标记 1527/3584，均低于 1/2，走广义 BV；高秩必须拥有合法 selected/W 分支。小 beta 只膨胀第三组；三个单项式附加指数 2ell_beta,2ell_beta,(39/16)ell_beta。zeta 先于 beta 支撑与细网格，sigma=zeta/2000，kappa 再受固定除数矩阶数限制，trim 令完整尺度 x≥cN^(1−kappa0)，保持 |a|=N≤x^(1+kappa)。全局 0.599 不是任意高秩系数的分布许可。此前会话中对替换 A→U 的保守余量做过重算；正式验收以原稿最小余量 7zeta/16 及每一分支的实际支撑为准。

## 三阶 HB 与 rough SW（PASS-LOCAL）

coef:HB：Z=(2R)^(1/3)，delta−1*mu_Z 支撑>Z，三重卷积支撑>2R；Lambda*1=log。展开 3mu_Z*log−3mu_Z^2*1*log+mu_Z^3*1^2*log，在原图范围精确成立。原始平滑图保留，不插入耦合尖锐边界。

每原始组≤6 槽，中等槽范围 X^(3zeta)≤U≤X^(1/3+zeta/4)，若无中槽，每个原始组必须有长槽（18zeta<a_*）；三个长槽会使乘积>X^(1+3zeta/4)，故只有单长或双长，短积分别≤x^(20zeta)、x^(40zeta)。截断 mu 槽不可能长。中槽是 rough 1 或 mu（允许对数、Mellin 扭曲），不应错误宣称任意组合卷积满足 SW。

coef:rough-SW：L=loglog x，h=2 floor(L²)。Brun gap ≤(sum_{p≤z}1/p)^(h+1)/(h+1)! = exp(−cL² log L)，支撑 z^(h+1)=x^o(1)<U^1/4。
对 squarefree ell，mu(ell*v)=mu(ell)mu(v)1_{(v,ell)=1}，并有 mu(v)1_{(v,ell)=1}=sum_{w|v,p|w=>p|ell}mu(v/w)。截断 w≤V_ell^1/4，Rankin 尾 O(V_ell^7/8 tau(ell)^2)；ell≤U^1/4 后和为 O(U^29/32 log^C U)。内层最小 U^9/16，可用经典 mu SW。辅助 (n,k)=1 只删除 p>z 的因子，成本 ≤2(U/z+1)omega(k)≤2(U/z+1)tau(k)。偏求和吸收固定对数幂变化及 Mellin 频率。

## 单长、双长（PASS-LOCAL）

coef:one-core、coef:two-Poisson：双变量的 Kloosterman 差为 S(bj,k;q)−c_q(j)c_q(k)/phi(q)。j=0 或 k=0 时严格相消。非零两轴以 Weil 界与共同因子分解，误差 ≤N2(f)N2(g)(sqrt(q)tau(q)+tau(q)^2/phi(q))。模数和为 O(MD^(3/2)log^C x)；单长为 O(MD log^C x)。Brun 支撑 y=x^o(1)，以非负 U_i,G_i 得 0≤U1U2−r1r2≤G1U2+U1G2；不能相乘两个可能为负的下界 Brun 多项式。恢复精确 coprime mean，保留 phi(q)/q。条件 20zeta+Theta_loc<1、40zeta+1.5Theta_loc<1 与 Theta_loc<3/5 相容。尖锐单个区间由窄平滑条的正质量处理，不能推广到任意耦合尖锐域。

## 尚未闭合的接口（S1 / OPEN）

通用构造并不证明每一实际数值策略已进入其许可类。必须核对实际 22 上界收益、普通下界 C3/C4/C5、恢复四层、所有标记家族和递推子孙，完整保留 full/selected squares、实际 residual level、ceiling、旧历史及分支选择。正式 Lean 连接时先锁定原稿 provider 和实际数据，不能只交一个具有自由参数的抽象定理。