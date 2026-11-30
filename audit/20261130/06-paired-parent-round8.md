# 第 8 轮：M-003 配对删除的真实父格、优先替换与可限制密度

基准仍是 1106 冻结提交 3ffa2d159c9974e2ca6d5f930c0f2c16baa0135e。审查不改动原稿、常数或 Lean 工程。第7轮已验 finite-data 的47个成员、递推与配对格质量；本轮审查实际 U10/U11 父格，而非重复430代递推。

## 1. 实际数据取得、完整性及出版包复现缺口 N-014

1106 Zenodo 记录 23755453：通过 ZIP 中央目录及 HTTP Range 取得 witnesses/record-0638.json（1190700 行），文件长度43434339，SHA256 93bd7215e120cf7f3611249ab65830234d9ea570307d2514ab0b60fd8f612e6e；所有新提取的 1106 manifest-listed 成员均比对包内清单。关键算法 generator-0041.py（实际基础网格方法选择）、generator-0539.py（独立区间/omega引擎）、generator-0632.py（斜率所有权）及记录 0510/0631/0637、0600/0613 与实际数据配合。该回合未下载完整原 ZIP，外部 SHA256 未完整验证。

**N-014（复现缺口，非确证数学反例）：** 1106 ZIP 的中央目录共728项，包含记录0510但没有它所指名的 four-min-priority40000-20261009.witness.json.gz，也没有旧 generator-0509.py；不能仅凭记录0510里的40000/516779统计替代原始列表。通过公开[10月10日历史发布](https://github.com/UyNewNas/chen-imbalanced-semiprimes/releases/tag/v2026.10.10) 的 chen-numerical-evidence-20261010.zip（323605374 bytes，1172 members），实际提取到缺失的原始压缩见证、历史摘要及历史 slope 审计。旧 ZIP 完整外部 SHA256 也未比较；提取字节均与旧 public-full-manifest.json 的大小和 SHA256 匹配，压缩见证同时匹配历史摘要的 witness_sha256。当前实际全部旧行、选中收益和完整斜率流再与1106交叉校验，不能把旧版本其他数学结论直接当成本稿输入。

| 关键成员 | SHA256 |
|---|---|
| 1106 witnesses/record-0638.json | 93bd7215e120cf7f3611249ab65830234d9ea570307d2514ab0b60fd8f612e6e |
| 1106 witnesses/generator-0539.py | 980f1df8a5e12f71b690df92ad17a84ef9d1bf7bc26f7762e0c88a1ee54bd07f |
| 1106 witnesses/generator-0041.py | 8a425535652151be08687d0e0c4ae047fcfd18059d6708335f5c77d81acb2bf3 |
| 1106 witnesses/generator-0632.py | 100338b2f32441297d27035b325735a99388309fb97a267690b75350c87b382b |
| 1106 witnesses/record-0510.json | e518fcc2b3fb003b463e815865220e02a1c1345e66107828dee5160978c24beb |
| 旧 public-full-manifest.json | c111f1cb44cdb707959979ac639ce73285104f8defc05527af14817f1bd8caa1 |
| 旧 goldbach-research/four-min-priority40000-20261009.json | 4bf8ffbc5c9dad96e0c5ada265f8a2ad1275f8638e6fd09b668172ce3912f0db |
| 旧 goldbach-research/four-min-priority40000-20261009.witness.json.gz (8139098 bytes) | feed08120834005b73501be9947de7fec63a1da9a7b34b2c75da703e09520530 |
| 旧 goldbach-research/selected-sieve-budget-feedback-audit-20261010.json | a33ce6cc36c1e48dab05c684e35556e19e3c7666356f8e7feb2f88db21586def |

建议日后将旧优先见证及对应历史哈希显式列为1106复现依赖，或补入新版自包含数值包；不得静默改写冻结输入。N-014 的本轮局部复现已通过跨版本绑定弥补，1106 单包自包含性仍 OPEN。

## 2. 全部基础父格及删除掩码（实跑通过）

原序用 combinations_with_replacement(range(48),4) 反转坐标得 U10 C(51,4)=249900；U11 的 x 独立48，另三个弱序索引得48*C(50,3)=940800。重新逐行与真实 record-0638.json 匹配，全部1190700行唯一、齐全；保存 g_B 非负。全原始收益 sum g_B/Q80=5008990161747276788863/75557863725914323419136 与 record-0637 精确相同。行流（逗号拼接所有7列+LF）SHA256 16e119b67306906b7b0d033c7df5c6e739238c22aa2742a21c196d98870ebf17。

E0、E1 直接来自 finite-construction-data.json 的 paired_rectangles.rows（6091/11481，不相交）。x=t 轴 [mu,d]512 等分，y=u 轴 [a,h]512等分；基础网格 x 轴 [h,d]48，y,z,w 轴 [a,h]48。用 max(lo1,lo2)<min(hi1,hi2) 判断正面积投影交集，遍历全部行。每个 (ix,iy) 投影的 ordered z,w 选择数为(iy+1)(iy+2)/2，包括重复 bin。

| 掩码 | 投影数 | 实际父格数 | 父格零基索引流 SHA256（每行十进制+LF） |
|---|---:|---:|---|
| E0 | 35 | 34405 | 9568ceccfc09fe89d6acf84c1b802840f9ca87ee864d18996267bb3d50bc88c6 |
| E1 | 70 | 61956 | 850d7c2b48a3fb022307cda55ad1f508adcbbca90b8fcbe60f0d3610179d6567 |

两者的投影并集88，受影响父格去重后80637；两组父格可以重叠，不代表两个细删除域重叠。所有匹配父格 method=0（切换），两个实际流 hash 与 record-0064 的 unchanged_parent_cover 精确相同。

更强几何义务：普通分支必须满足全平方 t+u+z+2w<lambda≤Lambda=153/256，而 z,w>a 给 t+u+z+2w>t+u+3a。所有真实 E0/E1 矩形的 min(t+u+3a−Lambda) 分别为36881/1638400、609209/40960000，严格正。故普通分支（含 selected/W）不能许可删除域内任何点。max smax=(57/64−(5/2)t_l−u_l)/a 分别853997/427008<2 和2535581/1138688<9/4。不要仅凭 max smax 声称所有正格的真实算术 floor 已验证。

## 3. 优先替换见证跨版绑定及逐格几何验证（实跑通过）

历史 gzip 见证的摘要所有 1106 record-0510 保留字段逐项相等；实际 gzip hash 匹配旧摘要。逐一检查40000唯一父 index，子区间无缺口；每个旧 floor 恰等于1106真实行的保存值。每个子格键由父格96网格的16个 Cartesian 半格候选过滤弱序得到（U10四坐标、U11后三坐标）。独立枚举，所有516779子格与预期集合精确相等、无重复、每子格 floor 非负。每父逐项核对 sum(child floors) 和 max(old,children)，40000个实际均严格改善。U10/U11分别22639、17361个优先父格。新旧收益差及全账本复算：
P = (sum_parent (max(old,sumchildren)−old))/(4 Q80)
=106520738437439293219/604462909807314587353088。
与1106有限数据 priority_subdivision_gain_lower 完全一致。
E0/E1实际投影匹配父格分别与这40000索引集合取交，两个交集均空。**这里验证子格几何覆盖、保存整数和父子替换，并未重新积分每个516779子格。**

## 4. 全保留斜率所有权（实跑通过）

先排除全部优先父格，再区分 method0 和普通。实际 ownership counts：
U10 retained_switch140265 / ordinary86996 / priority22639；
U11 retained_switch870866 / ordinary52573 / priority17361。
对每个保留 method0（共1011131），设 Ngrid=240000，lo_i=417*48+343*id，hi_i=lo_i+343；U11首槽 lo=760*48+420*ix,hi=lo+420。等区间组因子 fac=prod(m!)。正质量
Z_B=∫_B dmu4/z，dmu4=dt du dz dw/(tuzw)，
下界 z_B=Ngrid prod(hi−lo)/(fac prod(hi)*hi_3)。
注意 tied-bin 时这是常数点态下界乘有序体积，不是错把 1/z 对称化。若保存 g_B=g/Q80，K0=67619/10000,C=70893/125000，则 A_lower=K0*C*z_B−g_B。逐行重算
num=67619*70893*zn*Q80−1250000000*zd*g,
den=1250000000*zd,
(d_B,r_B)=divmod(num,den*67619)，
故 Q80*A_lower=67619*d_B+r_B/den。全部 d_B>0，r_B>0。
s_B=10000*d_B/Q80≤A_lower/K0≤A_B/K0。
实际两个 sum d_B = 1277985388931956822,7976183963523684871，等于1106 record-0631及 five_cost_slope_certificate。两流 hash 也精确匹配历史实际证书：
index,d_B + LF: 63930c49561d5c5279784c3eceff69cfa7cd915109ed73eaed1c58dd909306d5
index,d_B,r_B,den + LF: ad454063f90939acd35ef7b0211bb57018548d10076c51099b87e723c10cd529。
故保留斜率对象、优先排除、父格所有权及全账本已跨版实证连接，而非依靠历史 PASS 标志。

## 5. 80637 个受影响基础父格重新积分（局部实跑通过）

使用1106随包的独立区间引擎 generator-0539.py 的 Omega(8192), weights(lo,hi,N)（不是本轮全新实现该引擎），对全部80637个匹配基础格实际计算 omega_B 上界、ordered/tied Z_B 区间和 K0*C*Z_B−K0*omega_B*Z_B 的有向下界，逐格比较保存的 g。无 shortfalls，最小 scaled_floor_slack =3504972965275143821343264915711141257150464（单位是原程序比较的 P*Q80 缩放；非真实 c 余量）。局部 sum d_B=537835450646452306。重新计算每格斜率及余数皆严格合法。该程序复用了已发表独立数值引擎，不能宣称另一个独立算法全部重写；完整 U10/U11 其他基础父格以及全部 priority child floor 仍要重算。Omega 的区间证书以已声明的 Buchstab DDE、正性和有界导数为数学前提，单位断点对齐，整个查询区间取 cell upper 的最大。重复 bin 的 1/z 权重用 ordered logarithmic moments，而非对四元非对称核简单除阶乘。

## 6. M-003 的可限制密度引理（PASS-LOCAL）

对固定未替换 switched 父格 B，实际方法特定保存收益 g_B 满足
A_B=K0*C*Z_B−g_B≥K0*omega_B*Z_B，其中 omega_B≥omega((1−S4)/z) 逐点，Z_B>0，K0>K>0。
旧正项基线使用 exact total mass 的向上端点并扣除逐格向下的 g_B；任何基线向上舍入盈余可保留。第4节保证每一实际 s_B∈[0,A_B/K0]，因而
A'_B=A_B−(K0−K)s_B≥(K/K0)A_B≥K*omega_B*Z_B。
定义 M_B=A'_B/(Z_B*z) 为相对于 dmu4 的密度，即逐点≥K*omega((1−S4)/z)/z，积分恰为 A'_B。对任意删去的几何子域 E⊂B，在同一有限正 partition/refinement 直接应用原正乘积上界定理到补域，所得 retained cost ≤∫_(B\E) M_B dmu4=A'_B−∫_E M_B dmu4。该扣除不是将 actual deleted count 的 upper bound 当作 lower bound。第2/3节证明实际删域只触及上述 unrefined switched B；第5节实际逐格验证保存 g_B，不再需要任意上界整盒是否能限制的错误推论。

S4≤d+3h<1，unit quotient 无主尺度贡献；(1−S4)/z≥(1−d−3h)/h=77/38>2。由 omega≥1/2 得旧 gross lower K/8*∫_E dmu4/z（已含陈氏 quarter）。另每格 inner fibre a<w<z<Z_B^*=min(u_l,3(1−t_r−u_r)/13) 保证 (1−S4)/z≥7/3，omega≥11/20，额外1/20的积分是 K/80*log(t_r/t_l)log(u_r/u_l)*[1/a−(1+log(Z_B^*/a))/Z_B^*]。这里 Z_B^* 是内纤维的上端点，不同于前文父格质量 Z_B。旧 gross 与额外 gross 可同时成立，后者只取增量，不重复累计。两细掩码 disjoint，父格重复不造成子域的重复扣减。有限边界的正平滑依赖前文正乘积定理，按固定参数先于N→∞。
因此 M-003 所登记的**负项局部密度支配/真实父格所有权/优先排除/斜率条件**可以关闭为 PASS-LOCAL + REPLAY-PASS。不是宣称 U11 全部积分、正乘积定理或下界 c 已最终通过。

L-012 保留：第7轮官方 paired estimates 已检查所有几何、质量区间及 loss proxy；本轮解决其负项父格接口。正项 L6 的 literal saved-floor 与实际完整 pair lower ledger 之间的绑定尚未单独完整重放；未将整个 L012 标记完成。L-011 中未受删除影响的 U10/U11 floors、优先子格积分重算仍 OPEN。

## 7. 复现命令、实际执行记录

从审查仓库根目录（另取官方1106包及历史数值包解压目录）：
    python audit/20261130/round8_parent_scan.py /path/to/numerical-supplement
    python audit/20261130/round8_priority.py /path/to/numerical-supplement /path/to/chen-numerical-evidence-20261010-renewal-v2
两份脚本保留本轮实际执行的原字节。第一份依赖官方 generator-0539.py 和 public_modules.py；第二份标准库。当前 P2 私有目录 /workspace/audit-1106-20261130 下分别为 range-files/numerical-supplement 与 old-range-files/chen-numerical-evidence-20261010-renewal-v2，仅按需提取。第一份任务 43f029070a724813a2ef0d0f59d34f99，正常退出，16.0413s；第二份任务 d9380fbe451e4fc6be5680a55e544a48，正常退出，14.6915s。两份脚本与各输入的范围、哈希、输出结果见以上记录。本轮未更改历史和1106论文，未编译 Lean；审查结果不等同于机器认证或独立同行评议。

下一轮建议：优先验 L6 实际 pair floor 与已删除估计的对应；按实际 archive 而不是自由参数复核106 action 的基底及反馈。随后利用现有完整 n48 父格与 n96 priority 见证重算其余 U10/U11 floors；继续 G1-G3/I3c、Full87 等原始积分义务。