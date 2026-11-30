# 第 5–6 轮：上界常数 K 的数学与证书审查

基准：[argument.tex](../../paper/release-20261106/en/argument.tex) 的正上界筛，[sieve-appendix.tex](../../paper/release-20261106/en/sieve-appendix.tex) Appendix F，[numerical-appendix.tex](../../paper/release-20261106/en/numerical-appendix.tex) Appendix I。冻结版的完整数值补充包由 Zenodo 分发，当前尚未取到完整文件并重新生成全部见证。因此下列逐项验收保留“原稿端点输入”与“本轮重算”的区别。

## 基本数学机制

sv:first-exit / sv:upper-exit：前缀闭合且首次退出为奇数层，对任意乘法 xi(p)∈[0,1]，
$$\sum_{d\in\mathcal T}\mu(d)\xi(d)=\prod_p(1-\xi(p))+\sum_{e\text{ first exit}}\xi(e)\prod_{p<p_{\rm last}(e)}(1-\xi(p)).$$
按首次退出划分全部未保留的乘积，有限恒等式给任意整数（含0、负整数）的正 majorant。偶数退出对应减号。全平方由已通过的奇立方及相邻偶层排序导出；选定槽出现完以后，补集平方与全平方相同。

g_N(p)=1_{p>2,p∤N}/(p−1)。Mertens 给 V_N(N^t)~2e^(−gamma)C_N/(t log N)，与 Fbar=F/(2e^gamma) 结合产生系数 4，无陈氏 1/4 或排序阶乘。必须使用普通 Rosser 原始密度等式 sv:literal-density，而不是两个单侧筛估计的差。固定深度删目标素因子有 o(1)，再由正 exit-series 及经典单侧界夹逼；Suzuki 2023 Proposition 11.8、Lemma 14.7 为外部输入。上界粗糙投影 V_N(w)*R_rough≤V_full，下界方向反向；beta+ / beta− 按符号拼接方向正确。finite-policy realization 的误差与原始密度误差分开，所有缓冲先于 N→∞。

## M-005：基础积分缺显式定义（PATCH/S2）

1106 Appendix I 上界密度一节给出端点但省略 I1、I3c 的完整被积函数。由冻结仓库保留的 [extended-prefix-upper.tex](../../proof-library/source/extended-prefix-upper.tex) 及首次退出恒等式重建。rho=19/96,mu=25/128,Theta=299/500,Lambda=153/256，v(t)=min((1+t)/2,57/64−3t/2)。

- I1 = 4∫_{rho}^{Theta/3} fbar((Theta−t)/t)dt/t² = 4/Theta∫_0^{51/2375}log(1+t)/(2+t)dt。第 6 轮精确交错级数积的上下界为 0.00076020940666559728508266318791477… 和 0.00076020940666559728508266318844934…，严格小于原稿 0.00076020940667。
- I3 = 4∫_{0<t3<t2<t1<rho, t1+t2+3t3≤Theta} [fbar((Theta−S3)/t3)−fbar((L3−S3)/t3)]/(t1 t2 t3²) dt。fbar 在参数≤2 零扩展；因此可写成全排序域积分，但必须声明该约定。t3=1/100 分紧区域与尾。L3=min(Theta, 原始 admissible envelope)，在 t1<mu 取六项最大，t1>mu 取 v(t1)。对实际紧区域端点 I3c=0.11960259849166 尚需从冻结数据重建。
- 第三层门槛：非领先配对 I={1,3} 或 {2,3} 的选定指数 b，额外 gate≤b+2t1。b≤mu 时 v(b)−(b+2t1)≥3/256；b>mu 且 v(b)≥v(t1) 时 b≤25/96−t1/3，仍有至少 3/256 余量。被基准支配的分支不需要许可。W 分支使用其辅助层级与初始化条件，不能无门槛地取最大。

## 第 5 轮独立有理数重算（第 6 轮再次执行）

replay_round5.py。所有数值为严格有理数端点，以下小数仅展示。

G5：mu<x<rho，a(x)=2v(x)−1<y<x，L=v(x),M=v(y)。原始第二节点保留，v(x)>3x 及 y<x 给全部初始 gate；未来第三立方改用 M。上下残余参数在 (1,3)，故
G5 = 4∫ (M−L)/(xy(L−x−y)(M−x−y)) dxdy。
h=1/384，两个图 x=mu+hu,y=mu+khuv,k∈{-3,1},0<u,v<1。L=Lambda−3hu/2,M=Lambda−3huv/2。R_o=53/256−hu(5/2+kv)，R_n=53/256−hu(1+(k+3/2)v)。图积分 6|k|h³∫u²(1−v)/(xyR_oR_n)。32×32 每图，分母角点上界，正多项式精确积分，逐盒向下舍入 Q=2^96。
实际整数和 3493225219934855139644837 / 2^96 = 0.000044090700946218846… > 4209783419/10^14。
来源 [second-prefix-upper-fallback-20261009.tex](../../proof-library/source/second-prefix-upper-fallback-20261009.tex)。

G6：同样两图，但 t=y+z，z=tw/2，5/9≤w≤1；y≤247/1728<3/16，而 G5 的 y≥3/16，故不相交。x+y+3z≤x+2t<3x<v(x)，选定 {2,3} 的 gate 2x+t<3x<v(x)<v(t)。残余在 [2,4]，fbar=log(s−1)/s。对参数上界 T，用 fbar'(s)≥[T/(T−1)−log(T−1)]/T²，两个 8×8×32 图格，严格 log 上界，得到
3097012678584321707368572 / 2^96 = 0.000039089795601743656… > 3908979560/10^14。
来源 [third-prefix-upper-fallback-independent-review-20261009.txt](../../proof-library/source/third-prefix-upper-fallback-independent-review-20261009.txt)。

第三尾项：D(s)=Fbar−fbar，w(s)=sD(s)，w'(s)=−w(s−1)/(s−1)。2≤s≤3 时 w=1−log(s−1)。在每单位区间使用 t∈[-1,1] 局部坐标，w_j'(t)=−w_{j−1}(t)/(2j−1+t)，40 项有理数几何级数逐区间传播 sup 误差，D(10) 得 [1.016248282733450642179…e−10,1.016248282742478370565…e−10]。由 D'(s)≤−2D(s)/s，D(s)≤D(10)(10/s)^2，且 L3−t1−t2≥rho，delta=.01，整尾上界
200D(10)delta/(rho−delta)^2 [log²(rho/delta)+2log(rho/delta)+2]
<9.716972259183e−8，原稿为 1.2313775e−7。注意有限缓冲激活尾还须单独以 rho/2 控制，不能混为同一数值支付。

精确账本（全部其他 G_i 的原稿端点仍作为输入）：
base=6.80932614173843，22 收益和=0.04761400066826，E14=6.76171214107017，E14+2u=6.761736703477828042…，K−E14−2u=9.652217195790177…e−8。原稿全精度 K−E−2u=9.652230197507867…e−8。替换本轮 G5/G6 与尾项后，条件性新余量=2.11535695732858…e−6。舍弃 G21+G22 的账本扣减 7.05219e−9 仍有正余量（甚至原 E14 账本亦如此）。这不是改写原稿常数，不能用余量掩盖尚未复算的其余积分。

## 第 6 轮新审查：G1 第四层和 G2/G3 第五层

### G1 原始积分与严格盒下界（PASS-LOCAL，导数表 REPLAY-PASS）

历史完整前身 [fourth-prefix-stronger-refinement.tex](../../proof-library/source/fourth-prefix-stronger-refinement.tex)、[stronger-fourth-independent-review.tex](../../proof-library/source/stronger-fourth-independent-review.tex)。这些是数学供应者的参考，不是本轮实际 1106 见证重算。

域 3/200<w<z<y<x<39/200<mu，旧第三立方 x+y+3z<L3，S=x+y+z+w，候选 M=v(s_I)>L3，I 含第四槽并满足全/补集平方。目标
4∫[Fbar((L3−S)/w)−Fbar((M−S)/w)]/(xyzw²)dt。
N(s)=−s² Fbar'(s)，1<s≤3 时 N=1；3≤s≤5 时 A(s)=1+∫_3^s log(t−2)/(t−1)dt，
N=A−s/(s−1)log(s−2)，N'=s/(s−1)²[log(s−2)−(s−1)/(s−2)]<0。证明 log3<4/3，例如正 atanh 级数尾界；A' 递增。以 m=4096，j=0..8192，112 位定点 48 项 directed log 重算 left-Darboux 表，所有 8193 下端点为正，N(5)≥0.032792743262876758701320368280749… > 历史 19821997013242695217835/604462909807314587353088 = 0.032792743262876755308719…（replay_round6.py）。这里只比对了历史公开的末端点，不声称已比对全部原始存储表项。

全盒许可需要独立的严格常量余量。写 L=max_j min_{b∈B_j}b，M=min_{a∈A}a。则
d_B=min_{j,a}max_{b∈B_j} inf_B(a−b)≤inf_B(M−L)。
不能用仅正的平均值许可整盒。任取每一旧 tent 的一个仿射上平面 b_j，U=max b_j≥L，M−U 凹；16 顶点平均为其积分下界。旧残余 R0=max_j min_b sup_B(b−S)，新残余 R1=max(R0,min_a sup_B(a−S))。四等分 cap 路径 R_theta=(1−theta)R0+theta R1，令 c_j 为 N(R_{j/4}/w_min) 的严格下界。要求 R1/w_min<5。盒增益下界
4|B|dhat/(∏u_i) * sum_{j=1}^4 c_j/(4R_{(j−1)/4}R_{j/4})。
由 Fbar 差的积分形式得到因子 w，消去原 w² 的一个 w；无排序额外因子。
若格 n=204800，D=32n，d=D*dhat,r=DR0,q=DR1,A_j=(5−j)r+(j−1)q,B_j=(4−j)r+jq，整数格边宽 h_i、上端点 b_i，导数表整数 n_j 的分项 floor = floor[16D d (∏h_i)n_j / ((∏b_i)A_j B_j)]。此公式已独立按单位换算重推，未执行 3699127 个实际盒。盒须通过排序、历史、selected/full gates、dyadic alignment、同根盒不重叠，以及每一项 floor 的独立验证。第四层完全替换旧 partial-four 与 tail，不追加旧收益。

历史第四层声称下界 10601625247768616959055/302231454903657293676544；1106 十四位 G1 端点 0.03507783546602。仍需绑定实际 archive。

### G2/G3：第五层旧父格与新增盒（PASS-LOCAL）

参考 [actual-k-density-joint-audit.tex](../../proof-library/source/actual-k-density-joint-audit.tex)、[independent-fifth-subdivision-replay-audit.tex](../../proof-library/source/independent-fifth-subdivision-replay-audit.tex)、[fifth-new-coverage-independent-audit.tex](../../proof-library/source/fifth-new-coverage-independent-audit.tex)。

第五层先选择新 cap 再测试自己的奇立方，可以恢复此前拒绝的五层节点；早期第三层必须已经保留。不能额外要求旧第五立方，否则损失已计恢复收益。旧第四 cap≤R4=max(W,所有15个四槽 tents)，任取各 tent 一个仿射上平面，U4≥R4。换平面只改变证书估计，不改变真实父策略。

设 S5=sum t_i，d=M−max(U4,S5+2t5)，d 凹。f0(s)=log(s−1)/s 在 [2,4] 递增且凹：取 x=s−1∈[1,3]，导数符号 1+1/x−log x>0；负二阶导数符号 3+4/x+1/x²−2log x>0，二者由单调性和 log3<4/3 证明。Q_b(e)=f0(b)−f0(b−e) 在 [0,b−2] 递增凸。若 b≥(M−S5)/t5 且 b≤4，旧参数截断到 2 后由凹性得实际非负节省≥Q_b(d_+/t5)≥Q_b(d_+/t5_upper)，并有 d_+/t5_upper≤b−2。32 顶点的有符号平均下界 E[d_+]≥E[d]≥dSigma/(1024n)。设单位格盒上端点 h_i/n，e=dSigma/(1024h5)，正质量下界和 Jensen 给 4n Q_b(e)/((prod h_i)h5)。非正平均盒可给零。切勿先删掉负顶点然后将剩余平均当作凹函数积分下界。

Q_b(e)=[a log((b−1)/(a−1))−e log(a−1)]/(ab)，a=b−e；第一 log 取下界，第二取上界；须验证 a≥2, b≤4。所有对数由正 atanh series 和显式余项作方向性界。

覆盖计数：原 292633 个 grid400 父格每个完整 64 子格（前四轴二分，第五轴四分），总 18728512。父格保存值取 max(旧整格 Jensen,旧整格 Taylor,完整64子格和)，不能相加。新 43236 grid400 + 1720184 grid800 = 1763420；每个新粗格 key 不在旧父集合，细格的 floor(key/2) 不在旧父或新粗父集合，同网格 key 唯一。这个结构足以排除不同层级盒内部重叠，但必须真实检查每一 key。历史公布 G2、G3 端点分别 0.01005163763573、0.00136378695993（采用 1106 保守端点）。没有取得冻结版实际坐标、mask、floor，仍为 OPEN。

## 第六及第八层策略

第六层用真正的旧第五 cap 的上界 R5=max(W,所有31 first-five tents)；U5=max各选定上平面≥R5。历史 H3,H5<lambda3 确保节点真实存在。d=M−U5；在 d>0 时且 M−S6≤3t6，旧参数>1，由 Fbar=1/s 得保守密度 4d_+/(R_o R_n prod_i t_i)，R_o,R_n 为正残余上界。凹 d 的 64 顶点有符号平均下界合法；同一积分改进取最大、替换，不重复加。原 G4 的 632104 cubes 以及 G7–G14 的后继域逐行 OPEN。

第八层：实际 lambda3≤lambda6≤R6<M，H7=S6+3t7<lambda3 给 lambda6−S8>2t7−t8>t8，另 M−S8<3t8。故真实旧、新参数均位于 (1,3)，保守密度 4(M−R6)/[(R6−S8)(M−S8)prod t_i]。H7,H5,H3<M<S8+3r 依次给 t7<2r,t5,t6<6r,t3,t4<18r，S8+3r<2t1+54r；R6≥(1+t1)/2,t1<25/128 得 r>53/13824。没有新无穷尾。

87 个区域按 30 等父、15 不等父、13 ascending、29 first-failure=12+7+10 分组。等父与不等父以 R6=L3 或 > 分离；旧 tent 分支选择 s≤e 或 s≥25/96−e/3，e<mu，间隔 4(mu−e)/3>0；不同旧模式互斥。上升/下降以 t2+t3<或>mu 分隔；首次失败按最早不同旧充分条件分隔，不是对真正首次退出的非法恢复。mask9/50 真获胜条件分离；重复 seed 排除。参见 [global-positive-upper-completion-20261010.txt](../../proof-library/source/global-positive-upper-completion-20261010.txt)、[eighth-prefix-family-20261009.tex](../../proof-library/source/eighth-prefix-family-20261009.tex)、[eighth-unequal-parent-interface-20261009.tex](../../proof-library/source/eighth-unequal-parent-interface-20261009.tex)、[eighth-unequal-analytic-union-review-20261009.tex](../../proof-library/source/eighth-unequal-analytic-union-review-20261009.tex)、[eighth-third-minorant-analytic-review-20261009.tex](../../proof-library/source/eighth-third-minorant-analytic-review-20261009.tex)、[eighth-history-first-failure-analytic-review-20261009.tex](../../proof-library/source/eighth-history-first-failure-analytic-review-20261009.tex)。
同层真实域需内部分离，跨层允许重叠，由 V3−V6=(V3−V4)+(V4−V5)+(V5−V6) 以及实际第六到第八替换 telescoping；不能把两个相同父策略差额并计。87*86/2=3741；本轮未独立读取并检查全部区域、顶点或分离证书。

高阶矩：在 simplex 上以非负仿射 gap g 加权，E_g[prod ell_j^−1]≥prod E_g[ell_j]^−1（凸性），不需独立。log Jensen、curvature、mixed moment 是同一积分的更强下界，只有新 max−旧 max 可记账。参见 [sixth-jensen-curvature-analytic-20261009.tex](../../proof-library/source/sixth-jensen-curvature-analytic-20261009.tex)、[eighth-joint-affine-curvature-20261009.tex](../../proof-library/source/eighth-joint-affine-curvature-20261009.tex)、[eighth-joint-transverse-mixed-20261009.tex](../../proof-library/source/eighth-joint-transverse-mixed-20261009.tex)。这些数学方法已审查，实际 simplex 逐项验证 OPEN。

## 第 6 轮结论

I1、G5、G6、D(10)、尾项、标量账本和 G1 导数表有本轮实跑证据。G1、G2、G3 的局部积分公式与计数逻辑已审查；I3c、全部实际 G1–4、G7–22 大规模几何及积分见证仍待核对。不以历史脚本 PASS 当成 1106 证书完整独立验收。K 仍为条件性端点，尚不能正式判定上界定理完整闭合。