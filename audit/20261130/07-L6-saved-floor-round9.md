# 第9轮：正项 L6 的完整网格、literal floor 损失与配对收益独立复算

审查基准 1106 冻结提交 3ffa2d159c9974e2ca6d5f930c0f2c16baa0135e。本轮不改变原稿、常数、筛策略或 Lean 工程。第8轮已经关闭 M-003 的局部负项父格所有权及可限制 majorant 义务。本轮解决 L-012 余下的正项实际保存估计对应、删除损失及配对标量接口。以下 PASS 是局部数学/数值验收，仍以原稿普通筛密度、实际 marked-family 分布和 h248 的解析合法性为上游依赖。

## 1. 实际冻结数据与原始程序

继续使用 1106 Zenodo 记录 23755453 的实际 numerical-supplement；在 P2 私有目录 /workspace/audit-1106-20261130/range-files/numerical-supplement 按需提取文件。未完成原始整包外部 SHA256，不宣称整个包全部重放。

原稿对应 argument.tex eq:current-root-functional, eq:current-crop-loss, eq:current-literal-loss, eq:current-floor-proxy, eq:current-extra-fibre, eq:current-refinement-delta, eq:current-refinement-net。实际 L6 基础端点由 finite-data/certificate-inputs/record-0530.json 的 /selected_lower/L6 进入 finite-construction-data.json；原始完整 512 盒生成记录是 witnesses/record-0639.json，记录 ordinary_mesh=16384、Q=2^80、L6=524288 cells、recomputed_lower_numerators.L6=chosen_lower_numerators.L6=3650774173156900914101685。采用的是完整新512下界，不是旧128端点与新端点的任意混合。第248代 h 数组与有限构造数据逐项相等。

本轮实际用到的原始算法及表：
- witnesses/generator-0040.py: pair_cell、Ordinary、Defects，原始 lower estimator；通过 public_modules 加载。
- witnesses/generator-0012.py: Q80 ordinary numerator table，mesh16384/max8。
- witnesses/generator-0008.py: Q80 interval and log arithmetic。
- witnesses/generator-0006.py: SavedDefects.lookup，含 s<2 与区间范围 guard、闭格最小值。
- witnesses/record-0452.json: h248 输入。
- finite-data/certificate-inputs/record-0064.json: 17572 个 literal floor、内纤维区间、已选择的替换账本。
- finite-data/finite-construction-data.json: 以上实际数据的正式汇总。
执行前逐个检查上述实际使用文件的长度与包内 MANIFEST SHA256；没有把历史 PASS 标志当作数学证明。所有输入均保留不变。

## 2. 正项 cellwise lower estimator 的数学方向（PASS-LOCAL）

设 a=417/5000,h=19/125,mu=25/128,d=59/250，v(t)=min((1+t)/2,57/64−3t/2)，Lambda=153/256,W(a)=Lambda−3a/8。
L6 的两个互不重叠矩形范围分别是 h<t<mu,a<u<h（增强）与 mu<t<d,a<u<h（非增强）。物理总 cap lambda 在增强区为 max(v(t),v(t+u),W(a))，非增强为 v(t)。实际 residual R(t,u)=lambda−t−u，普通核为4*fbar(R/a)/a，defect 核为4*h248(R/a)/R；共同测度 dt du/(tu)。

在 s=R/a>=2 时，根的基本 gate 有正余量：v(t)>2t 对 t<=d<57/224 成立；h<2a 导出 t+2u<t+u+2a<=lambda。若选择 t，剩余槽的平方 gate 为 t+2u<lambda；若选择 t+u，两标记槽已选全。W 分支只在 t<mu 且其超过基准 v(t) 时需许可；第三槽上界可从 a 上方取固定小缓冲 c>a，随后将实际 cap 从 W(a) 稍向下逼近并在 compact away from ties 上保留 W(c)>actual cap。这样 cutoff a 严格低于 stable ceiling（另有 u>a）；不能在未缓冲的 equality cap 上调用分布定理。这个 W 许可仍继承第4轮通用分解及原稿 marked-family 接口，并非本轮独立完成其全部解析证明。alpha=(1−t−u)/R>=2，因为 1+t+u>=1+h+a>2Lambda>=2lambda。低于2的 lower kernel 只使用零估计。实际有限策略、闭格 knot 处理和固定缓冲极限仍需同一有限正 partition；不能将 averaged marked count 当作逐元组点态估计。

在任一矩形 B=[tl,tr]x[ul,ur] 上，以 dmu=dt du/(tu)，M_B=log(tr/tl)log(ur/ul)。各 affine cap 平面逐点上下端点由仿射极值给出，min、max 组合保持正确方向。令 rl,rh 为 R 的整盒保守下、上界。因为普通 fbar 在 s>=2 递增且凹（依赖普通 sieve DDE 和标准单调性），常数 lower 4 fbar(rl/a) M_B/a 合法；对在整个矩形内等于某一 tent active min plane 的仿射 minorant P，P<=R，只有 min P>=2a 时才用 fbar(P/a) 的弦线下界。对弦线精确积分（加权 affine 一阶矩），再向下舍入；多个 lower estimates 只取 max。h248 lookup 采用 outward 参数区间遇到的所有闭格最小值；若 lower 参数区间越过2或超出表域，则返回0。用 rh 作正分母给 4 hmin M_B/rh 的有效下界，和 ordinary 项相加，不混淆不同估计。每个 cell floor 非负，所有格不交，保留格可以直接加和。整个 L6 的初始 grid 不含后续 crop；增强区不被这两个非增强掩码裁剪。

原始 ordinary table 的数学方向：L(s)=s fbar(s), H(s)=s Fbar(s)，L'=Fbar(s−1), H'=fbar(s−1)，初始 L=0 至2，H=1 至3。fbar concave/increasing on [2,infty), Fbar convex/decreasing on [1,infty)；延迟方程在整数断点的相应分段使用。Fbar''≤2（在[1,3]用1/s；3以上用 fbar'≤1/2、Fbar≤1/3 和 Fbar'=(fbar(s−1)−Fbar(s))/s），−fbar''≤1（用 −Fbar'(s−1)≤1、2fbar'≤1、s>=2）。因此单 mesh 的 trapezoid correction 2/(12 n³) 与1/(12 n³) 的方向正确；L 的 chord lower、H 的 chord upper 和 h²/8 interpolation error 同样符合导数界，整数断点对齐。这里只论证使用的原始表算法的局部数学方向；普通线性筛函数的经典定义和性质是明确的外部输入。literal full replay 本身不是全新独立实现普通表。

## 3. 17572 个 deleted literal floors 和完整524288格实跑

round9_pair_floor.py（本次实际执行字节）逐格调用原始 Q80 pair_cell，先核对两个 mask 的全部 literal saved integers，再重算完整两个512x512网格。任务 dd85b8b4597a41d085ac7e5146ee4202，exit0，112.46380344499994s。

- E0:6091 全0；E1:11481，其中227个 crossing cells 全0，其余11254正。所有17572行逐个相等。
- discarded Q80 sum=11290806845175652020270；保存值流 group,i,j,value+LF 的 SHA256 849a282f76552729b3814fac75a785208bd609a36d2c59b33c144753394bd57b。
- 增强 L6 网格262144格整数和 2305275811353156102695478。
- 非增强 L6 网格262144格整数和 1345498361803744811406207。
- 合计3650774173156900914101685，精确等于 record-0639、record-0530、finite data L6 endpoint 以及 record-0064.retained_L6_lower_before_crop。
- 保留整数和3639483366311725262081415。直接删原下界项而不从实际计数下界减一个实际计数的下界。
- 在 Chen-quarter units，实际删除估计=5645403422587826010135/2417851639229258349412352 ≈ .0023348841306025784 < .002334885。严格支付余量=821122648777747132617/944473296573929042739200000000。
- 保守 retained_L6=1421673188323272382945058469141/472236648286964521369600000000，比直接保留和低821122648777747132617/236118324143482260684800000000。因子4只出现一次，在 L6 term units 中支付4*lambda_loss。

这里复算的是 **原始完整 L6 estimator 和删除的同一批 floor**，非仅复算存储的损失数值；采用原始算法属于 literal deterministic replay，不将之夸称为全新独立下界积分算法。

## 4. 全部 paired mask 的新独立 Mercator 上界代理及 gross（REPLAY-PASS）

round9_independent_proxy.py 独立实现160位区间、224位工作整数、192项 Mercator log：
v=1−1/x, 0<=v<=1/2（所有调用逐一断言1<=x<=2）；log x=sum_{k=1}^{192} v^k/k+R，0<=R<=v^193/[193(1−v)]<=2v^193/193。每次乘、除、相加均 outward；最终判断全为有理数。没有导入原 Q80 后端、普通 sieve table 或官方 verifier。h248 array 为实际冻结输入，其解析合法性仍属于 L-010。

在非增强区 R=C−(5/2)t−u，C=57/64。s_l=r/a,s_h=Rmax/a。E0 s_h<=2；E1 2<s_h<=9/4。若 s_l<2，原常数、chord gate、defect lookup 皆给0（即227 crossing cells）。对 s_l>=2，f_l=log(s_l−1)/s_l,f_h=log(s_h−1)/s_h。精确 MR=C M−(5/2)(tr−tl)log(ur/ul)−(ur−ul)log(tr/tl)。在 [2,9/4] 上 fbar'=(1+1/(s−1)−log(s−1))/s²>0，fbar''=(2log(s−1)−3−4/(s−1)−1/(s−1)²)/s³<0。原本 used lower endpoints <= exact f_l/f_h；原 chord 的两系数积分 Rmax M−MR 与 MR−r M 均非负。因此，在 Chen-quarter units 可用
max(f_l M/a, [f_l(Rmax M−MR)+f_h(MR−r M)]/[a(Rmax−r)]) + h_exact_min*M/Rmax
作其上界代理。h_exact_min 是所有闭区间格与[s_l,s_h]相交的 min，包含 knot 两侧；实际 outward lookup 最小值不大于它。原始 floor rounding 只减小估计。该代理上界不是实际 Y6 计数上界。

逐格验证所有17572 saved/(4Q80)<=proxy upper；对11254正格最小 proxy upper−saved =
221114253288156765736997135661547/730750818665451459101842416358141509827966271488 >0。
独立代理总上界 =
853109247066954510801968805458409981846181639/365375409332725729550921208179070754913983135744
≈ .002334884136359813 < .002334885。
safe−proxy upper =
123262846407906458538945617045992638232383449/142724769270595988105828596944949513638274662400000000 >0。

同一程序对每个 rectangle 重新积分：
base=K/8*log(tr/tl)*[log(ur/ul)/a+(log(ur/a)+2)/ur−(log(ul/a)+2)/ul]；
Z=min(ul,3(1−tr−ur)/13)>a，并逐格核对与冻结 exact_Z 相等，1−tr−ur−13Z/3>=0；
extra=K/80*log(tr/tl)*log(ur/ul)*[1/a−(1+log(Z/a))/Z]。
这两项分别对应 omega>=1/2 全纤维与 omega>=11/20 的额外1/20子纤维；第8轮已验所触及的实际父 majorant，不能从 actual deleted count upper 反向扣减。

有理数区间严格得到以下 lower endpoint（小数仅显示）：
E0 base .002095161014700613 > .002095161；
E1 base .003799514896172490 > .003799514；
extra .0005585839942417448 > .000558583。
完整 exact intervals 见脚本执行输出：
E0 lower=1531040626728411019556847516024521617495733687/730750818665451459101842416358141509827966271488；
E1 lower=1388249310454812456651918591892823520911642913/365375409332725729550921208179070754913983135744；
extra lower=204092855542786407545190699855881815104430375/365375409332725729550921208179070754913983135744。
task 4104b5afd1ad444daa6997a0ae125806，exit0，6.9184117919994605s。

## 5. 配对收益和下界误差账本

总 gross safe .006453258，loss safe .002334885，总 net .004118373；上一方案 net .003522581，差 .000595792。两项增加预算各 Delta/8=.000074474，净增加3Delta/4=.000446844。进一步独立验证 record-0064：
replacement_total_net=total gross−safe；
feedback_slope_before−feedback_slope_after=.000558583/K（只扣新的额外 gross/K，不能用 net/K）；
prospective_raw_after_two_error_budgets=prospective_raw_c_lower−2*prospective_lower_budget_each>c。
注意最终 c 的余量仍条件于其他 baseline、upper K、seed/actions/marked admissibility；这里只重算这项 refinement，不把其通过等同于全下界通过。

## 6. 当前结论与后续

L-012 的本地数学及实际有限数据义务可关闭为 PASS-LOCAL + REPLAY-PASS：第8轮真实父格和限制密度，第9轮原始完整 L6 下界及 literal discarded floors，全掩码新独立 gross/loss proxy 和预算。M-003 已在第8轮局部关闭，不重复记一项成果。L-011 的 L6 子项已做 literal replay；L1/L2/L5/U3/U4 及其他 U/L integral 的实际解析和完整独立算术仍须验收。L-010 的 h248 数学有效性（seed/action/feedback 的全部解析与积分）仍为必要上游依赖，P3/P4 全接口、G1-G3/I3c 等亦 OPEN。没有证实新的 S0。未执行 Lean 编译，未完成最终主定理认证。

复现：
    python audit/20261130/round9_pair_floor.py /path/to/numerical-supplement
    python audit/20261130/round9_independent_proxy.py /path/to/numerical-supplement
首脚本需要官方 witnesses/generator-{0006,0008,0012,0040}.py、public_modules.py、record-0452.json、record-0639.json 及两份实际 finite-data JSON；第二脚本只需实际 finite-data JSON 和 MANIFEST。两份均不修改输入，不写回历史见证。

下一轮优先 L-010：从实际 seed、106 actions 的 base 与反馈积分开始，选择完整36个 two-step ordinary Gamma5 母域的原始 directed enclosures，核对 s0/phi/alpha、物理 child 状态、unit surface 与有限 recurrence 的精确连接；不要重复已验的430代整数计算或配对格算术。