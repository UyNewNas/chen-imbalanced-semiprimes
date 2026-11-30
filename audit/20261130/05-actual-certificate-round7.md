# 第 7 轮：实际 1106 数值补充包、有限递推与上界证书绑定

审查基准保持 3ffa2d159c9974e2ca6d5f930c0f2c16baa0135e，不修改正文或常数。

## 1. 真实数据获取及完整性边界

正式 [Zenodo 记录 23755453](https://doi.org/10.5281/zenodo.23755453)，原始 Numerical Supplement ZIP 长度 225601793 字节。P1 云端只剩约155MB空间，故改在 P2 云端独立目录 /workspace/audit-1106-20261130 工作，不触碰 Lean 工程。完整下载速度不足，本轮取消该下载，改用 HTTP 206 Range。中央目录末尾 EOCD 显示728个条目、中央目录长度68645字节、起点225533126。校验每个提取文件的实际范围、长度、解压 CRC32、包内 MANIFEST 的 SHA256 及长度；MANIFEST 有727个条目（不包含它自己）。

冻结仓库 SHA256SUMS.txt 中原始 ZIP 的外部校验值为
dcdd96cddfc28400995275385f75692d6ccfe594fc5b601e6df46e7f30fc5f5b。
**没有完整下载 ZIP，未执行这个整包 SHA256 比较，不能声称验证了全部727项。**
已提取所有47个 finite-data/ 成员、README、MANIFEST及指定 witnesses；所有提取的 manifest-listed 原始成员均匹配包内清单。审查辅助目录是私有云端工作目录，不是本仓库已提交的完整原始数据。

核心已核对的文件：
| 文件（相对于 numerical-supplement） | SHA256 |
|---|---|
| MANIFEST.json | f5fd0c6381feb51f3dcc10185cfadc7d97f9dd160e3d69cb32ae767b1b0fa9c7 |
| finite-data/certificate-map.json | 6597c9b48209d88e8d55c36924b1c1ede5e5604ad1b1ca898400c62157fc937f |
| finite-data/finite-construction-data.json | 45491a8bec6323dca8c6155c67debe0d436e677338a05dfa096bb8a86ee706dd |
| finite-data/verify-finite-data.py | dc9427fc085b457b28bb032b0a98a6fa1c3c9083d7c84fa9a969cdcd6229c08f |
| witnesses/generator-0587.py | 89b2019d28448d8fe2f420c99d7223cf92c8a42c097ed5e58058d2f42aa3f70d |
| witnesses/record-0588.json | 0568d37c3a4c354c1ede6053a17cd079a66a64f59d46b04e7036d2f725d191c1 |
| finite-data/certificate-inputs/record-0521.json | eb0d2e5cf76074883496073ceecffc64fc05f6287b72110d8b8022b804809f8a |
| finite-data/certificate-inputs/record-0761.json | ec121337277efff7c26f87423be7d0b62c894559c3f2bb90225707046892216f |
| finite-data/certificate-inputs/record-0532.json | ab0a58c79daa5c3d1472e251fa509d1eef7448bfceb3037b5cf85743158e4fc7 |
| finite-data/certificate-inputs/record-0475.json | a09700cf7695919c6662145fc69fedb7b9f37947c620276607829113fab48a04 |

## 2. M-002 特定疑点关闭：实际作用的目标参数

读取 finite-construction-data.json 的全部106项。70个 one_step 的目标 s ∈ [12/5,3]，36个 two_step 的目标 s ∈ [101/50,14/5]。每个 targets 精确等于所有 i∈{0,...,199} 且 1+(i+1)/50≤s 的单元；每个 point term、h/H feedback 权重非负，索引在0..199。对全部36个双步作用逐一用 Fraction 验证 sv:two-step-gates：
2<s<phi3<phi2<phi1<s0≤5，
a3+2a1<1, 3a1<1, a2+2a1<1,
a0<(1−a2)/2<1/3<a2<1/2,
s0(1−b)>2, s0−1≤4, s0(2−2a2)>2。
全部通过。所有 s≤3，故 A_+(s)=1；当目标状态在较小 s 有合法 cutoff 时，s_alpha≥s 对应较小的筛除阈值，仍低于同一 ceiling。筛计数的单调性可传递缺陷下界。这排除 M-002 中“目标 s_alpha>3”的特定风险，但不代替逐作用的实际积分权重和 marked descendant 合法性。

## 3. 独立整数递推 REPLAY-PASS

从 H_i= floor(2^80*2327/100000) (i<60)，其余0，h全0开始，独立实现式 num:action-map。每一代使用旧数组，Buchstab 后缀和与动作整数 base、point/feedback floors、divisor 同时更新。没有用冻结数组启动任何后续代。
实际输出：
ROUND 248 min differences H=6618607124443893, h=0; exact matches 50 of400.
ROUND 312 min differences H=1163908393581634, h=0; exact matches 50 of400.
ROUND 430 min differences H=0,h=0; exact matches400 of400.
差异单位 2^-80。前两代保存的是保守下界，因此不要求相等；430代全部相等。完整作用积分端点仍为输入。第7轮独立程序逻辑可用 replay_round7.py 对正式解压目录复现。

## 4. 正式验证器 REPLAY-PASS（明确范围）

在所有47个 finite-data/ 成员与包内清单匹配后，执行原样命令（非修改过的跳过校验版本）：
    python finite-data/reproduce-data.py --check
    python finite-data/verify-finite-data.py
两者均成功退出，合计任务用时28.506826439001088秒（云端任务 73e5935de5db4d4bb4ec1e37f2071313）。原始输出：
    ALL 47 FINITE-DATA MEMBERS EXTRACTED AND VERIFIED AGAINST INTERNAL MANIFEST
    Finite data and certificate-field mapping reproduced exactly.
    Certificate fields, finite seed endpoints and all 36 complete-mother Gamma5 cost decompositions checked.
    Finite defect recurrence: 106 actions, 430 generations, 400 final entries checked.
    Paired estimates: 17,572 geometries and mass intervals checked; saved-estimator loss and upper proxy checked.
    Density sums and both reserves checked; all four corollaries have strict rational margins.
该验证器自己的 docstring 明确：multidimensional quadratures 与 analytic admissibility of sieve actions 是 separate mathematical inputs。没有独立证明全部 base/slope/weight 的积分方向，没有复算整份27/430代解析推导，没有验证四前缀父格全覆盖。首次缺源文件的调用失败，补齐后完整重跑成功；失败不是证书错误。独立整数重放和三个正式函数子检查（任务178d5ac683f84077a05c23d2c925c4d4）也正常退出。

M-003 仍 OPEN：配对格的几何、质量、保存估计损失及上界代理已实跑，实际父单元 majorant、选择 switched 方法及排除 refined parents 仍需联接 record-0638 和实际覆盖数据。L-010 的整数递推已验，作用解析基底、seed适用性、feedback 数学来源仍 OPEN。N-013 的 finite-data 字段映射和有限检查已验，整包及其他5条入口未验。

## 5. I3c 真实算法及历史结果的精确绑定

map 的 enclosure_obligations U2 指向 witnesses/generator-0587.py、record-0588.json；选用端点通过 record-0521.json/selected_upper_direct_base/compact_third 进入 finite-data。实际执行精确 Fraction 比较，验证：
record-0011.json 的 third_integral_upper_exact
= record-0588.json 的 saved_upper_exact
= finite-data 的 upper_base_bounds.compact_third
= 144590669409566793572719/1208925819614629174706176。
保存的历史独立上界为
87399695979595658659131184196685521294426184555/730750818665451459101842416358141509827966271488。
前者减后者精确为
782698554423128225665444492666631021717/730750818665451459101842416358141509827966271488
>0，约1.0710881663499843e−9。
record-0588 标示 mesh16384, 160bit, 2034177 splits, 1997339 leaves_in_heap, cell_evaluations=4031516（正宽 heap insertions；不能误作所有 box 调用），counts boundary250900,outside36871,full3780616，总4068387。original_leaf_partition_replayed=false；未选新的收益。本轮**没有重跑全体2034177次分割**。历史完成记录的精确值绑定与真正再生成应严格区分。

实际源码检查：generator-0587.py 调用 generator-0593.py (160位区间与 ln) 和 generator-0582.py (112位 numerator-chord)，另读取 record-0011.json。矩形积分质量4 log(x1/x0)log(y1/y0)(1/z0−1/z1)；z下限.01保证核有界。初始 z cuts 含 h,mu,rho；x,y分别取[z0,rho]且在mu处切割。outside test y0≥x1,z0≥y1 或 x0+y0+3z0≥Theta 只删除空域或零测边界。非完整盒不取正 lower bound，而以整个矩形上界；只有 x,y 同一 bin 且 z1≤y0 的对称盒才除2，原始 ordered domain 的 symmetric extension 使用 v(max(x,y))。在 t1≤mu 下，原始 envelope 六项加入 v(y) 作对称扩展，因为有序域中 v(y)≤v(x)。一般 cap_bounds 是 whole-box 上下界；对 min-of-affine tent 用端点最小与峰值最大，min(Theta,...) 保留方向。

完整盒的归一化正测度 1/(xyz²) 是独立的 log-uniform x,y 与 z^−2：
E[x]=(x1−x0)/log(x1/x0), E[y] 同理，E[1/z]=(z0+z1)/(2 z0 z1)。
fbar 在 [2,∞) 递增凹；由 DDE fbar'=(Fbar(s−1)−fbar(s))/s≥0，fbar''=(Fbar'(s−1)−2fbar')/s≤0。零扩展在2以下不是全局凹，故只对完整新参数≥2的矩形用 Jensen upper，对旧 affine minorant 只有全范围≥2时才用弦线 lower，跨2时跳过；完全≤2的 lower 是0。above-mu symmetric square 不能直接用 v(x) 作为 pointwise minorant；代码另外计算 E[max(x,y)]=2[b log(b/a)−b+a]/log²(b/a)，以 v(max) 的真实平均求弦线。该公式来自 max 的分布函数 (log(t/a)/log(b/a))²。区间 old/new 端点及 concavity/decay bound 取 min。每次 heap 分割从总和删除父盒并加两个不交子盒；退出必须以精确上界≤saved target 而非仅 split-limit 判断。

本轮对实际源码的上述核心逻辑未发现新方向错误；基础全表 chord 权重、数值累计与真正2M分割重放仍待独立验收。该项 M-005 的公式与实际端点绑定已明确，U-008 不标最终 PASS。

## 6. G1/G2/G3 与 22 项真实账本

实际 field_map：
G1=certificate-inputs/record-0761.json /gain_lower
G2=certificate-inputs/record-0532.json /stored_gain_verified
G3=certificate-inputs/record-0475.json /gains/new_disjoint
G4=certificate-inputs/record-0729.json /gain_lower
U4 的算法 generator-0762.py，U5 的算法 generator-0533.py。
实际重新读 G1/2/3 三份记录，逐项 Fraction 等于冻结 upper_saving_bounds[i]；且 record-0521.json 的22项 selected_upper_direct_savings 与整个构造数组完全相等，4项 base 相同。
G1=10601625247768616959055/302231454903657293676544；
G2=3037921066812732539869/302231454903657293676544；
G3=1648717268323516459667/1208925819614629174706176。
record-0761: 3699127 boxes，8193 table entries，9963 root cubes；record-0532:292633 parents,18728512 children；record-0475:1763420 new boxes,43236 coarse400,1720184 fine800。保存报告的 pass 不代替本轮逐格实际重算；U-008 仍 OPEN。

## 7. 后续最小审查义务

1. 原始整包外部 SHA256 完成，以及 verify-package.py、replay-records.py、replay-ordered-cover.py、verify-sixth-domains.py、replay-sixth-rank.py（各自保留输入边界）。
2. U2 完整自适应重算、U4/U5/U6 的实际几何见证及独立积分端点重算；优先获取对应具体文件而非重复抽象证明。
3. 配对父格 method、slope 和子域 majorant（M-003）及106 actions 的实际解析积分，不再重复已验的430轮整数更新。
4. 上、下界实际策略和解析接口联合验收后才可更新主定理审查状态。本轮没有确证新的致命数学错误，也没有完成主定理认证。