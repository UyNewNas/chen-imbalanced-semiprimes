# Chen 下界与待办审查登记（第 1–12 轮）

基准：[argument.tex](../../paper/release-20261106/en/argument.tex) 410–1009 行及 [sieve-appendix.tex](../../paper/release-20261106/en/sieve-appendix.tex) Appendix G，[numerical-appendix.tex](../../paper/release-20261106/en/numerical-appendix.tex) Appendix I。此前数轮主要审查解析分布及上界；此处保留第一轮已验收的组合步骤和未解决下界义务。

## 组合与归约（PASS-LOCAL）

W=3Y1+Y2−Y3−Y4+Y5+Y6−2Y7−Y8−Y9−Y10−Y11，见 eq:current-full-weight / lem:current-full-weight。
对非粗糙 n 全部项为0；对 squarefree rough n，令 r,s,t 为低于 N^hs,N^ds,N^(1/3) 的因子数。前6项 (1,1_{r=0},t,s,binom(r,2),r(s−r))。r≥2 时 Y10=binom(r−2,2),Y11=(r−2)(s−r)，合并得 s−t≤0；其他情况按 Y7,Y8,Y9 分类。Omega(n)≤2 时直接 W≤4；单位 W(1)=4 要移除。squareful 与单位成本 o(H_N)；只对原始 p 序列求和。

lem:current-paired-injection：Y11(E) 的四元组映到最后两个素数，前两个由 quotient sift at p2 确定为最小二因子，因此单射到 Y6(E)，W_E=W−Y6(E)+Y11(E)≤W。E0=6091,E1=11481，共17572；17572 而非历史笔误 17772。配对组合合法不等于数值收益成立。

sv:twenty-one-weight / sv:band-counts：二十一项双筛权重，四个 band 的计数 A,B',C,D。原第一轮报告做过 13^4 组枚举并通过；本分支不把枚举当全称证明，使用冻结稿列出的分段非负表达式。Gamma5 母域完整，D5+ 的 ordinary feedback 与 D5− 的 positive switched cost 必须分别保留；不能只在组合不等式中删掉 D5−。Gamma20、21 的 unit surface 要另付，不能只用 Buchstab 体积。

全局 Buchstab 下界：omega≥1/2 在 [1,2] 由 1/s，递推 (s(omega−1/2))'=omega(s−1)−1/2。s∈[7/3,3] 时 omega=(1+log(s−1))/s≥(3s−4)/s²≥11/20；[3,10/3] 由 s omega≥1+log2+(s−3)/2≥s/2+1/6≥11s/20。连续一单位区间后同样延迟传播，故所有 s≥7/3 成立。配对内纤维 Z_B=min(u_l,3(1−t_r−u_r)/13) 给 omega≥11/20，从而额外 gross K/80*log(t_r/t_l)log(u_r/u_l)*[1/a_s−(1+log(Z_B/a_s))/Z_B]。还需证每个实际 cell Z_B>a_s，且局部 majorant 真实、未重复计数。

## 未决义务及问题登记

| ID | 级别 | 当前状态 | 定位 | 下一步 |
|---|---|---|---|---|
| M-001 | S2 | PATCH | analytic-appendix: ana:clean-set, ana:principal-variance | 01 中零频误差补证明；形式化补齐全权重和误差合并 |
| M-002 | S1 / 特定疑点已排除 | PASS-LOCAL | numerical-appendix: num:action-map | 第7轮真实106项均 s_alpha≤3，targets与36双步门槛通过；其余反馈来源和 ceiling 归 L-010 |
| M-003 | S1 / 局部义务关闭 | PASS-LOCAL + REPLAY-PASS | argument: current-crop-integral, current-extra-fibre；numerical: affine-majorant-slope | 第8轮真实80637受影响切换父格逐格重放，40000优先父格交集为零，全部1011131斜率实跑；可限制密度证明见06。上游正乘积定理仍待最终验收 |
| M-004 | S2 | PATCH | coefficient-appendix: 三槽 W 备用分解 | 02 的首次失败容量恢复不变量；核实完整初始化与局部余量 |
| M-005 | S2 | PATCH + OPEN | numerical-appendix: upper density | 03 中 I1,I3 公式重建及 I1/尾项实算；I3c 对应真实策略仍待验 |
| A-006 | S1 | OPEN | analytic-appendix: ana:spectral-polynomial 等 | 完整外部谱输入适用性、全权重清理、均匀误差，按原文逐式验收 |
| C-007 | S1 | OPEN | coefficient-appendix: coef:prime-product-insertion | 用实际全策略/marked states 证明许可证覆盖，不能以抽象自由参数定理代替 |
| U-008 | S1 | OPEN | numerical-appendix: G1,G2,G3,I3c | 1106 完整证书的全盒/全 key / floor 重算及同一树绑定 |
| U-009 | S1 | OPEN | G4,G7–G22，Full87 | 632104 cubes、87 域、父策略、同域增量、不重计及严格 margins |
| L-010 | S1 / 数值链已验收 | REPLAY-PASS（T1–T5）；解析供应者 OPEN | sv:finite-seed, num:table-seed, num:action-map | 第7/10/11轮完整seed、106作用基底与反馈、6648710变量核原正收益盒、430代更新；第12轮两次210格U3/U4表插入精确复算、clamp2与望远镜账本通过。仍需实际marked-family/P3/P4解析供应者 |
| L-011 | S1 | PARTIAL REPLAY-PASS | num:pair-lower-integrals, num:lower-sum | 第9轮L6完整网格literal replay、第12轮U3/U4原参考普通积分与表插入通过；L1/L2/L5、U7/U8/U9、未受影响U10/U11及priority子格、C3/C4/C5、restore slabs、其他实际策略与成本积分仍待核验 |
| L-012 | S1 / 局部义务关闭 | PASS-LOCAL + REPLAY-PASS | paired rectangles 17572 | 第8轮真实父格及限制 majorant 通过；第9轮完整 L6 524288 格与 17572 literal discarded floors 精确重放、独立 gross/loss proxy 和预算通过，详见06/07；h248 与 marked-family 解析合法性仍归上游 L-010、P3/P4 |
| N-013 | S1 | PARTIAL REPLAY-PASS | Appendix I verification-scope | 第7轮47个 finite-data 成员及2个入口通过；整包SHA256、其余5个入口与积分原始见证仍待验 |

M-003 的具体注意：若 T_B 是**同一个非负切换核** k_B 的整盒精确质量，A_B≥K0 T_B 且 slope≤A_B/K0，则 A'_B≥K T_B；当 T_B>0 时 A'_B/T_B*k_B 是点态支配 K*k_B 的分配，且积分恰为 A'_B。只有证明实际旧账本确实使用此单元同核分配、没有非对应几何、并合法限制到删除后的补集，才能扣去所证明的 deleted mass。不能简单拿任意整盒上界减掉另一种局部估计。零质量单列。这段是第1–7轮的历史疑点。第8轮已通过真实父格切换收益及斜率重算、priority无交集和同核密度分配补齐，见06；不再保持 M-003 为 OPEN。

第8轮新增：[06-paired-parent-round8.md](06-paired-parent-round8.md)；负项局部支配及父格归属已关闭 M-003。当时 L-012 的正项 literal L6 floor 与实际完整 pair lower ledger 尚待核验（第9轮已补齐），U10/U11 未受影响的旧父格、priority 子格积分仍归 L-011。N-014（复现缺口）：1106包 record-0510 引用的原始 priority gzip 不在其中央目录中，已从10月10日历史公开包取回并与当前行和两完整斜率流精确绑定；单包自包含性尚需补足，不构成已证实数学错误。

第7轮新增实跑及真实证书对应：[05-actual-certificate-round7.md](05-actual-certificate-round7.md)。此前“待获取数据”的说明是历史阶段；现在 finite-data 已取得并核对，但完整原始 ZIP 与大型见证还未全面验收。

## 形式化卡点查表（按证明供应者，不按代码行数）

| 模块参考 | 原稿证明供应者 / label | 查阅本目录 |
|---|---|---|
| P0 | eq:reduction, eq:two-estimates, eq:current-bad-mass, eq:current-log-certificate | 01, 03 标量账本 |
| P1 | sv:first-exit, sv:even-gain, sv:odd-gain, sv:sixth-lower, sv:eighth-density, sv:finite-realization | 03 |
| P2 | num:log-enclosure, num:simplex-moment, num:action-map, num:certificate-table | 03, 本表, replay scripts |
| P3 | prop:current-medium, ana:gram, ana:filtered-BDH, ana:E1-final, ana:multiplicity-bound, ana:spectral-polynomial, ana:E2-final | 01 |
| P4 | coef:full-squares, coef:selected-squares, coef:three-monomials, coef:tensor-identity, coef:rough-SW, coef:two-Poisson, coef:prime-product-insertion | 02 |
| P5 | lem:current-full-weight, lem:current-paired-injection, sv:finite-seed, sv:two-step-admissibility, eq:current-lower-derived, num:lower-sum | 本文 |

模块对应只作检索建议，以实际形式化仓库固定公式表为准；不将稿外经典输入新增为稿内任务。遇到失败先看对应数学补证，区分 S1 与 S2；不得用 arbitrary archive/row 参数代替真实 archive，或用可编译的接口伪称主定理闭合。

第9轮新增：[07-L6-saved-floor-round9.md](07-L6-saved-floor-round9.md)；完整 L6 的两个 512×512 网格及原始17572个删除格逐个精确重放通过。独立192项 Mercator 区间计算覆盖全部删除的原下界、旧 gross 和新增 fibre gross；配对局部义务 L-012 关闭。下一步优先 L-010 的种子及106 action 的解析有效性和原始 directed integral 数据，不重复已完成的430代整数递推。所有结论仍依赖 P3/P4、实际 marked-family sieve 等尚未完成最终验收的上游义务。

第10轮新增：[08-seed-actions-round10.md](08-seed-actions-round10.md)。独立初始种子、70 W1作用完整数值输入、36 W2粗基底及全部反馈权重实跑通过；保留正切换变量核增益为待验证输入。解析闭包必须保持实际Q/alpha/ceiling；Buchstab普通基线为6。下一步直接验T4变量核实际见证，而非重复已通过的积分和430代整数递推。

第11轮新增：[09-variable-kernel-round11.md](09-variable-kernel-round11.md)。T4全部变量核收益条件解除；原NPZ未在两公开包中央目录发现，N-015（复现缺口）已登记，本轮重新生成完全相同的计数、整数总和与独立逐盒合法下界补足数值端点；不称原NPZ字节核验。下一步T5两次U3/U4表插入的实际物理区间及clamp2，仍需兑现P3/P4解析供应者。

第12轮新增：[10-table-insertions-round12.md](10-table-insertions-round12.md)。T5数值义务关闭：420格完整精确重放、正测度clamp2、共同首段乘数2、望远镜差与一次性插入通过；独立DDE多项式重算U3/U4原参考普通成本。T1–T5数值链通过，仍保留marked-family/P3/P4解析义务。下一轮优先L1/L2普通起点变更、removed H248与restoration_L2，再推进C3/C4/C5真实见证。

## 后续审查优先级

1. 取得并校验 1106 Numerical Supplement 的原始 zip；优先 I3c、G1、G2、G3。保存原始文件 hash，重建公式到每个 witness 的有向舍入，不仅执行账本脚本。
2. 全部上界策略父子图、Full87、G7–22，必要时直接丢弃小到不影响 K 的末端增量以减少证明义务，但必须另立新审查记录，不更改冻结数值。
3. 下界 seed、递推作用合法性、真实 L/U 项积分及全部配对证书。
4. 在全部 K,c 依赖闭合后再作最终主定理验收。标题 1+1.75 与更极端 b 的推论分开判断；任何常数误差按 delta_c+delta_K log(1/b) 传播。

没有确证的 S0 不等于证明无误。当前结论仍是 Major Revision / Further Verification；本次没有修改冻结稿、原始数值证书或形式化工程。