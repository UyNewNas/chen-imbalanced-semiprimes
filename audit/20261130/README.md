# 1106 冻结稿数学严格审查（2026-11-30）

本目录是审查记录，不是论文改稿。唯一审查基准为 2026-11-06 冻结版，合并提交
`3ffa2d159c9974e2ca6d5f930c0f2c16baa0135e`；[英文 TeX](../../paper/release-20261106/en/main.tex)、[发布说明](../../paper/release-20261106/README.md)、[数值补充包 DOI](https://doi.org/10.5281/zenodo.23755453)。
审查分支 audit/20261130 不更改任何原论文、数值端点或既有证明源码。

## 阅读入口

| 文档 | 内容 |
| --- | --- |
| [01-analytic-distribution.md](01-analytic-distribution.md) | 第 1–3 轮：主定理归约、移动余数分布，M-001、碰撞引理、谱估计 |
| [02-coefficient-interface.md](02-coefficient-interface.md) | 第 4 轮：实际筛系数、三因子分解、M-004、Heath–Brown、粗糙 SW、长变量 |
| [03-upper-density.md](03-upper-density.md) | 第 5–6 轮：K、G1–G22、I1/I3、G5/G6、G1 导数表、五层与八层账本 |
| [04-lower-and-open-obligations.md](04-lower-and-open-obligations.md) | Chen 权重、配对删除、双筛递推、问题登记与形式化卡点检索 |
| [05-actual-certificate-round7.md](05-actual-certificate-round7.md) | 第 7 轮：真实 1106 finite-data、独立 430 代递推、I3c/G1–G3 绑定、正式验证器 |
| [replay_round7.py](replay_round7.py) | 使用正式数值补充包独立重放整数递推、47 项文件哈希与账本对应 |
| [06-paired-parent-round8.md](06-paired-parent-round8.md) | 第8轮：M-003 真实父格、优先替换、斜率所有权及局部密度支配 |
| [round8_parent_scan.py](round8_parent_scan.py) / [round8_priority.py](round8_priority.py) | 实际执行的1190700行扫描、80637受影响格复算、40000优先父格及全斜率流重放 |
| [07-L6-saved-floor-round9.md](07-L6-saved-floor-round9.md) | 第9轮：完整 L6 524288 格、17572 literal floors、独立 Mercator 损失和收益复算 |
| [round9_pair_floor.py](round9_pair_floor.py) / [round9_independent_proxy.py](round9_independent_proxy.py) | 实际原算法全网格重放与独立区间代理、纤维积分及预算复算 |
| [08-seed-actions-round10.md](08-seed-actions-round10.md) | 第10轮：独立种子、70 W1基底、36 W2粗基底及全部反馈权重，解析闭包 |
| [round10_actions.py](round10_actions.py) | 独立160位有理数区间、仿射墙排列和显式级数余项，实际全部106作用输入复算 |
| [09-variable-kernel-round11.md](09-variable-kernel-round11.md) | 第11轮：36 W2变量核完整网格重生成、逐盒独立下界及发布缺口 |
| [round11_variable_kernel.py](round11_variable_kernel.py) / [round11_results.json](round11_results.json) | 6780312候选盒，6648710原有效收益盒，396项精确计算结果 |
| [10-table-insertions-round12.md](10-table-insertions-round12.md) | 第12轮：420个表插入单元、截断、独立U3/U4普通筛成本与最终账本 |
| [round12_table_insertions.py](round12_table_insertions.py) / [round12_results.json](round12_results.json) | 两次210格精确重放、望远镜恒等式与一次性账本替换 |
| [round12_ordinary_upper.py](round12_ordinary_upper.py) / [round12_ordinary_results.json](round12_ordinary_results.json) | 独立延迟方程多项式与有理数普通筛积分 |
| [replay_round5.py](replay_round5.py) | 独立有理数复算 G5/G6、D(10)、尾项、上界账本 |
| [replay_round6.py](replay_round6.py) | 独立有理数复算 G1 导数表、I1 和网格计数 |

## 审查标准

- PASS-LOCAL：明确列出的局部推导经数学复核；不意味着所有依赖已经证毕。
- REPLAY-PASS：本次确实执行了脚本且断言通过；注明输入范围。不得用历史 PASS、文件哈希或保存的端点代替数学验证。
- PATCH：原文省略/写法不严，存在具体补推导；尚未写回冻结稿，也未获得 Lean 编译认证。
- OPEN：未完成数学或证书验证；若依赖未闭合，上游主定理也未闭合。
- S0：证实会使现有证明失效的实质错误；S1：可能阻断主定理的未决数学义务；S2：可补的省略或技术细节；S3：表达问题。

前五轮来自同一审查会话，以下记录将此前的阶段性“通过”统一降格为局部审查结论，避免把未逐式验证的谱定理、系数覆盖及数值输入视为完成的数学定理。第六轮重新执行了第 5 轮脚本，并新算第四层导数表；未声称独立复算全部 225.6 MB 补充包。历史 10 月源库只能用于寻找冻结稿推导的前身；必须检查其与 11 月 6 日实际证书的一致性。外部文献引用以冻结稿 references.tex 的版本为准。

## 累计状态（不是 Lean 状态）

| 对象 | 状态 |
| --- | --- |
| 最终计数恒等式、标量不等式 | PASS-LOCAL / 部分 REPLAY-PASS |
| 移动余数卷积命题 | 核心推导已审查；局部补证明；最终完整解析验收仍需逐式复核 |
| 实际筛系数通用编译 | 核心分解和长变量机制已审查；实际全策略覆盖 OPEN |
| K 上界 | I1、G5、G6、尾项、标量账本重算通过；G1 导数表通过；大型积分及全部策略 OPEN |
| c 下界 | 组合权重局部通过；配对局部义务、实际430代及T1–T5数值链、U3/U4普通筛参考成本实跑通过；其余根积分、lower-start实际策略、解析供应者 OPEN |
| 主定理 | 未最终验收，不宣称无条件证明已经得到认证 |

第七轮：从 Zenodo 分段提取全部 47 个 finite-data 文件，正式 reproduce-data/verify-finite-data 两个入口均实际通过；独立重放最终 400 项完全相等。I3c、G1–G3 已绑定真实证书记录，未重算大型积分。原始 ZIP 整包 SHA256 尚未比较。详见 05。

第八轮：全1190700行实际基础父格及80637个受影响切换格复算通过。通过10月10日历史公开包补取1106缺失的priority压缩见证，与1106逐父绑定、516779子格完整几何和账本、两个掩码无优先交集、1011131个保留切换斜率及两个完整流均通过。M-003 局部义务关闭；1106单包自包含缺口 N-014 记录在06。其余父格、优先子格的积分与 L6 原始正项估计仍需验收。

第九轮：原始 Q80 pair_cell 全部524288格 L6 重放与冻结端点完全相等，17572个删除格的原始 floor 逐个相等。独立160位 Mercator 代理总上界 .002334884136359813 < .002334885，全部旧/额外 gross 和预算通过；L-012 局部义务关闭，上游 h248/marked-family 的解析合法性及其他基线项仍待验收。详见07。

第十轮：独立初始普通种子 .020339356541793325、反馈 .13040708227043699 严格覆盖原稿；70 W1最终基底、1858反馈权重、200 Buchstab权重、36 W2的216基础分项/468闭式质量及9902反馈权重全数重算通过。W2最终常数覆盖以保存变量核额外收益有效为条件，559560+6089150变量核盒仍待验，P3/P4解析供应者尚未最终验收。详见08。

第十一轮：全部36个W2变量核24分网格实际重生成；6780312候选盒、6648710原正收益盒及396项账本完全匹配。独立Q160 Mercator与相关分母逐盒覆盖，T4变量收益条件解除。原NPZ未出现在两公开包中央目录（N-015），本轮用确定性重生成补足数值端点，不称原NPZ字节核验。T5实际U3/U4插入及marked-family解析供应者仍待验。详见09。

第十二轮：两次U3/U4表传递共420格、截断2、乘数与直接望远镜积分严格通过；独立延迟方程多项式重算原248参考U3/U4，两个冻结上界均严格覆盖；最终实际账本T只插入一次。T1–T5数值链通过，实际marked-family/P3/P4解析供应者与其他lower/upper积分尚未最终验收。详见10。

## 运行方式

从仓库根目录运行：

    python audit/20261130/replay_round5.py
    python audit/20261130/replay_round6.py
    python audit/20261130/replay_round7.py /path/to/numerical-supplement
    python audit/20261130/round8_parent_scan.py /path/to/numerical-supplement
    python audit/20261130/round8_priority.py /path/to/numerical-supplement /path/to/chen-numerical-evidence-20261010-renewal-v2
    python audit/20261130/round9_pair_floor.py /path/to/numerical-supplement
    python audit/20261130/round9_independent_proxy.py /path/to/numerical-supplement
    python audit/20261130/round10_actions.py /path/to/numerical-supplement
    python audit/20261130/round11_variable_kernel.py /path/to/numerical-supplement /path/outside/supplement/round11_results.json
    python audit/20261130/round12_table_insertions.py /path/to/numerical-supplement /path/outside/supplement/round12_results.json
    python audit/20261130/round12_ordinary_upper.py /path/to/numerical-supplement /path/outside/supplement/round12_ordinary_results.json

只依赖 Python 标准库；脚本不下载补充包，不修改输入。需要补充包时从正式发布说明取得并核对 SHA256SUMS.txt，然后依据 Appendix I 的证书字段追溯到具体见证。第六轮没有运行冻结版七条完整验证命令。

## 形式化工作原则

遇到 Lean 卡点先按原稿 label 查找本目录，而不是先增加防御性封装；区分原稿命题、稿外经典输入、稿内可补步骤、数值证书、未解决义务。已有证书只用在它真实覆盖的范围；不要将 OPEN 命题当成公理，不要使用 sorry/admit/native_decide/unsafe 伪造闭合。不要求在 Lean 中重证稿外定理。此审查分支只提供参考，不替代形式化工程的真实依赖验收。