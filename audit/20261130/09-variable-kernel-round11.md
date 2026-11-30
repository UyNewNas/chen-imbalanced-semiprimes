# 第11轮：36个W2变量核收益的完整重新生成和独立下界

基准仍为1106冻结提交 3ffa2d159c9974e2ca6d5f930c0f2c16baa0135e。本轮只增加审查证据，不改原稿、K、c、缺陷表或Lean工程。接续08中尚未完成的 T4 variable-kernel 义务。第7轮430代整数更新、第10轮种子、W1及W2粗基底和全部反馈权重已经实跑，不重复。

## 1. 复现边界：N-015

实际检查1106 Zenodo Numerical Supplement ZIP的728项中央目录及10月10日公开历史ZIP的1172项中央目录，没有发现 record-0052 和 record-0451 指名的36个变量核 .npz 见证（两个目录中均无名称含kernel的npz）。不能从历史 record-0793/0458 的PASS标志推出逐行验证。两包的完整外部SHA256仍未比较；这里只说已读取目录中的具体命名成员未发现，不否认其他未查明的存储位置或形式。

本轮选择**从公开确定性24分网格规则重新枚举全部盒**，而非等待或伪造缺失的NPZ。实际原算法 Q80 日志后端和顺序舍入逐项重新生成接受计数及整数总和；另用独立 Mercator 对数和更紧的相关分母重新计算每个枚举盒的下界。所有36个动作的参数、坐标分母、11个切换项的旧majorant、visited/accepted counts、整数收益、总质量和 K/20 gain 均与1106真实账本比较通过。原NPZ的逐行字节及原文件SHA不在本轮验收范围，重新生成合法积分及同值账本足以验证本轮所需的数学数值端点。

N-015 属发布复现缺口，建议新版补入原始NPZ或公布可运行且不依赖缺失历史文件的确定性生成器。原稿数学端点已用本轮独立生成弥补，不因原NPZ缺失而推定数学错误。

## 2. 变量核局部数学证明

原稿 [sieve-appendix.tex](../../paper/release-20261106/en/sieve-appendix.tex) sv:switch-domains、sv:full-switched-mass、sv:switch-mass-bounds、sv:two-step-base。固定原作用 par=(s,s0,phi1,phi2,phi3)，a0=1/s0,a1=1/phi1,a2=1/phi2,a3=1/phi3,b=1/s；保持原有标记族、总Q、alpha>=2与既有解析供应者。正乘积估计与原稿粗糙数质量公式仍是上游依赖。

对于 Gamma9..19，r=3或4，所有实际作用的domain高端点之和严格小于2。因此没有 S_r=alpha 的单位商曲面。若非单位商粗糙参数 (alpha-S_r)/w<1，其体积积分的指示为0；不能在这种点调用未定义的实际Buchstab值。将原体积上界延拓至整个正域：
  Kcal <= max(Comega/w, 1/max(w,2-S_r))
其中 Comega=70893/125000，w=u_(r-1)。若实际参数>=1，由第10轮的omega envelope及 alpha>=2 得；否则右侧非负故仍合法。该上界不移除任何仅在alpha=2为空的区域，适用于所有alpha>=2。

Rank3: 原上界是C_i/w，C_i=max(Comega, w_global_hi/max(w_global_hi,2-S_global_hi))。整盒端点给 C_B=max(Comega,w_hi/max(w_hi,2-S_hi))<=C_i。对同一标记域 measure dmu=prod du_j/u_j，旧minus新majorant 的可取积分下界为
 (C_i-C_B)*(1/w_lo-1/w_hi)*prod_{j!=r-1} log(hi_j/lo_j)。
指定槽用精确 inverse-square mass，其他槽用log mass；不应再乘阶乘或将1/w重复计入。

Rank4: 原majorant=1/w_global_lo；在盒上令 A=2-sum_{j!=r-1} hi_j。w和2-S_r相关，
 max(w,2-S_r)>=max(w,A-w)。
m_B=min_{w_lo<=w<=w_hi} max(w,A-w) =
 w_lo if A<=2*w_lo;
 A-w_hi if A>=2*w_hi;
 A/2 otherwise。
这是V形函数的精确区间最小值，且 m_B>=max(w_lo,2-S_hi)（全盒同一个相关分母）。新统一上界 E_B=max(Comega/w_lo,1/m_B) 不大于原算法的 decoupled E_B^old=max(Comega/w_lo,1/max(w_lo,2-S_hi))，二者都不超过1/w_global_lo。用 (old-E_B)*prod log(hi/lo) 作严格非负盒收益。这里核差已含 distinguished reciprocal，不可再用逆平方质量。

严格有序域采用每个band的24等分网格，从同一有序band选取严格递增bin index，跨band使用本来不重叠的端点区间。每一候选盒内部不交，边界零测；脚本对每一候选检查hi_j<=lo_(j+1)和2-sum hi_j>0。若同band两素数落同bin，保留原upper majorant即可；未覆盖区的节省下界0，不必证明所有有序域被严格盒穷尽。Rank3当整个旧majorant=Comega时，变量envelope不会获得正差，安全跳过该项。不同Gamma term沿用原21项的标记及权重；不把不同Gamma的域重叠误认为同一项重复扣减。Gamma5-、Gamma20/21及单位商项完全不改。

将旧正切换质量上界替换为旧majorant减去所证非负差的积分，按parent normalization K/4，再除W2不等式的5，故 gain=K*sum(G_B)/20，正号、归一化及对K的线性依赖正确。不是从实际计数的上界中扣掉另一个未证明下界。原作用粗基底及反馈已在08重算；本节只证明当前局部新增gain。

## 3. 实际数据与实跑

使用1106 numerical-supplement。逐文件核对包内MANIFEST的字节数及SHA256，输入未改动：

| 文件 | SHA256 |
|---|---|
| witnesses/generator-0008.py | beb7ef2e2aee42651d1be5149374fa6dd9626e03090278192804dfd2b668b89a |
| witnesses/public_modules.py | 2ecb58851bf29b92a2893347474ebd184912c13d1529ad04e2a00a01e6e5e887 |
| finite-data/finite-construction-data.json | 45491a8bec6323dca8c6155c67debe0d436e677338a05dfa096bb8a86ee706dd |
| witnesses/record-0052.json | 8de9a96c80caf68ff5534cade6a330ea6b168c0b54ad9c813e8cd2f5ccc80b57 |
| finite-data/certificate-inputs/record-0451.json | 398a08129c97e86cc9a21a1e995c7274b9bf12d8b560479126823d5f1cc61916 |
| finite-data/certificate-inputs/record-0026.json | c22eb9d1de6e8f9ab57a4f6c5b75ded8ec0fc8ec607f78e89866a223248fda89 |
| witnesses/record-0049.json | c3d1bfe27780904e728ba5210ca638ddbcb1ecc4f664ff04f4725cf9eb9ce3d3 |
| witnesses/record-0793.json | 6d31cbef3985a1fbd46742808d734cfe614b0bfcfe25e3bb15a6574110324c54 |
| witnesses/record-0458.json | adfbd1627f4f925ff5cf227b728197445b81655fde4cc5954284d25ea7d94837 |

原始规则来源 witnesses/generator-0053.py，历史独立算法 generator-0794.py/0459.py 供比较。原始作者规则依赖原历史 module 名称且NPZ缺失；本轮没有直接执行那些要求缺失文件的完整旧入口。程序 round11_variable_kernel.py 对Q80原数值后端的log调用做literal replay，但网格及整数积自行实现。逐个原始乘因子向下舍入、整数积及gain floor重算，原始计数与收益总和完全一致。第二支独立计算log：v=1-1/x>=0，log x>=sum_{k=1}^64 v^k/k，Fraction精确有限求和再向下舍入Q160。所有x<11/10逐项断言。逆平方质量有理数精确，相关分母用第2节精确三分支。独立支只在最终取Q80 floor，逐一比较每个重生成的盒下界>=literal原算法下界。没有用浮点决定任何接受、比较、舍入。

实际云端任务 ea8ea0cce3e74ac5a2f26030b398149b 正常退出0，耗时59.713782147999154秒。结果：

| 对象 | 数量 |
|---|---:|
| 访问候选盒 | 6780312 |
| 原始3动作候选盒 | 576358 |
| 原始3动作正收益盒 | 559560 |
| 扩展33动作正收益盒 | 6089150 |
| 原始正收益总盒 | 6648710 |
| 独立正收益总盒 | 6649355 |
| 独立新增正收益盒 | 645 |
| 相关rank4上界严格改善的候选盒 | 67047 |
| 独立下界未覆盖重生成原下界的盒 | 0 |
| 精确通过的action/term账本 | 36/396 |

全部36个literal总质量/原seed gain与record-0052/0451和对应record-0793/0458精确相等。全部36个实际写入的 variable_kernel_seed_floor 或 record-0049.box_gain 正好是 Q80*(K/20)*mass 的向下舍入，验证了第10轮条件输入与真实构造的绑定。独立 gain 减实际采用 Q80 端点的最小严格余量（第35个动作）：
1344313/241785163922925834941235200000 ≈5.5599482540149915e-24 >0。
此处gain为W2 defect units，尚未换成全局Chen系数。独立改进未用于修改1106账本。

## 4. 保存及复现

    python audit/20261130/round11_variable_kernel.py /path/to/numerical-supplement /path/outside/supplement/round11_results.json

已保存本轮实际执行程序与完整396项结果。输出文件不写入补充包。两文件SHA256：
round11_variable_kernel.py (9067 bytes) cca59113301a1789b96ee6b7c5adc8b866ee1ceec93700d0dd3cd143b4f5a2d3
round11_results.json (160122 bytes) 6319e0783fcb7f42f9b9e5e50e232a66be4a0381c25f20361194e70898126c82
结果中每项包含visited、accepted、独立正格数、两个整数收益总和、相关改善数量和重生成literal逐格流SHA256。流的格式为逗号连接bin indices+冒号+Q80 floor+分号。它是本轮新生成的可比较流，不宣称等于原NPZ二进制hash。

## 5. 结论

T4中全部36个变量核额外收益的数学方向与数值端点均获本轮验证。第10轮36个最终W2 base对保留variable gain的条件现已在局部数值层面解除；第7轮已复现430代同步map及其数组。于是L-010的seed、作用整数base和feedback weights、有限整数递推等局部数值义务有完整实跑链。T5中U3/U4的248到312及312到430的实际物理积分插入尚待独立核查，实际marked-family的分析供应者、正乘积上界K、实际所有筛策略的许可证仍未最终联合验收。不能由这条局部数值链推出整篇论文已经证明。

下一轮优先T5的两个table insertion（尤其210 inverse cells、clamp2、shared first multiplicity以及一次性替换，避免两次计入旧表收益）；随后回到U-008 I3c/G1/G2/G3、实际Full87与lower-start C3/C4/C5等大积分，以及P3/P4的真实解析接口。N-015的包内原NPZ缺失继续登记为发布问题，数值端点本轮已补足。未修改任何冻结稿文件，未执行Lean编译，未宣布主定理认证。