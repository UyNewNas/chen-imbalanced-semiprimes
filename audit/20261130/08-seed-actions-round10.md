# 第10轮：双筛种子、106作用的基础积分与全反馈权重

审查基准仍为 1106 冻结提交 3ffa2d159c9974e2ca6d5f930c0f2c16baa0135e；目标 L-010。第7轮已实际验证430代整数递推，本轮不重复递推。原稿定位 [sieve-appendix.tex](../../paper/release-20261106/en/sieve-appendix.tex) sv:finite-feedback、sv:child-state、sv:one-step-mass、sv:one-step-operator、sv:two-step-gates、sv:complete-fifth-region、sv:two-step-feedback、sv:pair-base、sv:full-switched-mass、sv:switch-mass-bounds、sv:two-step-base、sv:finite-seed、sv:seed-base-certificate、sv:seed-feedback-integral；[numerical-appendix.tex](../../paper/release-20261106/en/numerical-appendix.tex) num:table-seed、num:action-map。

本轮的实跑范围：初始种子完整普通/反馈积分，70个W1最终锚点基底和全部反馈权重，36个W2的216基础分项、468闭式粗质量、全部反馈权重以及在保留变量核收益输入条件下的最终锚点常数。未重放W2变量核的数百万原始盒（T4中的该部分仍OPEN），也未最终验收P3/P4所需的所有真实 marked-family 分布接口。不得由本轮有限积分验证直接宣称整个缺陷表的数论有效性或主定理已证。

## 1. 实际输入及独立算法

使用 1106 [Zenodo 记录23755453](https://doi.org/10.5281/zenodo.23755453) 的已按需提取目录 /workspace/audit-1106-20261130/range-files/numerical-supplement。运行前对实际读取的 finite-data/finite-construction-data.json、finite-data/certificate-inputs/record-{0024,0026,0451}.json、witnesses/record-0049.json 逐一核对内部 MANIFEST 的长度和 SHA256。第7轮已验所有47个 finite-data 成员。仍未完成原始ZIP的整体外部SHA256，不等同完整包验收。

实际程序 round10_actions.py（SHA256 79853b8939d7779c17abc249ef60503ae366dd4ef6335da6ab9d2bbfd72fc581），无原数值程序 imports，标准库 Fraction/整数，160位定点区间。实际云端任务 493daec1771548a1ba38824b048a2735，exit0，71.48225492299935秒，峰值68497408字节。使用的普通数学公式仍是冻结稿的公开公式；算法重新实现而非证明原稿所有外部经典输入。

对任意正 x，二进制 range reduction 后 x∈[1,2]，z=(x−1)/(x+1)∈[0,1/3]。log x=2 sum_{j=0}^{95} z^(2j+1)/(2j+1)+E，0≤E≤2 z^193/[193(1−z²)]≤3 z^193/193。每次幂乘及定点除法分别向下、向上舍入。区间四则运算取所有端点乘积极值，除以正有理数精确向外舍入。

对 affine log 积分，子区间 [l,r] 的中点 m、半宽 h，u=m+h x, |x|≤1。将 log(a+bu) 写为 log(a+bm)+sum_{j=1}^{32}(-1)^(j+1)r0^j x^j/j，其中 r0=bh/(a+bm)；reciprocal affine 写为 (c+dm)^(-1) sum_{j=0}^{32}(-r1 x)^j，r1=dh/(c+dm)。逐区间验证所有仿射因子在端点正，递归二分直到所有 |r0|,|r1|≤1/8。log余项绝对值≤|r0|^33/[33(1−|r0|)]，reciprocal余项≤|r1|^33/(1−|r1|)。若 log 多项式 P0 的 sup norm≤M、误差≤e，则乘积误差（含 Jacobian）≤2h/(c+dm) * [e/(1−|r1|)+M|r1|^33/(1−|r1|)]；M由常项区间绝对值加 |r0|/(1−|r0|) 加权取得。对两个32次多项式相乘的完整64次积，只积分偶次项 2/(i+j+1)；不丢掉高阶交叉项。所有系数及积分有向舍入。1/[u(1−u)]=1/u+1/(1−u)。

pair domain 由若干 affine lower/upper walls 表示。枚举所有墙对交点和两端点，区间中点仅用于确定在完整排列小区间上哪条墙 active。每个非空条带的内积分精确为
log(v_hi(1−u−v_lo)/(v_lo(1−u−v_hi)))/(u(1−u))。
对每个非空条带检查两端 v_lo≤v_hi<1−u、v_lo>0。将 rho cell preimage 加入两条 affine wall；各格仅共享零测边界，所有有面积反馈格的集合与真实记录相等，面积和精确等于完整许可域。不是用 sampled midpoint 判断整盒许可。

## 2. 初始种子（REPLAY-PASS，条件于标记族输入）

par=(S,s0,phi1,phi2,phi3)=(11/5,227/50,353/100,29/10,61/25)，Kseed=681/100。
A_+(S)=1，A_+(t)−1=∫_2^(t−1) log(x−1)/x dx（3≤t≤5；低于3为零）。
对D5完整母域的普通质量按许可区域D5+、非法角D5−精确切分；非法角不进入feedback且保留正切换成本 Kseed*Cω*s0/4*∫D5− du dv/(uv)。三 singleton、D6/D7/D8、Γ9..21全部闭式质量，包括Γ20/21单位商曲面，按sv:two-step-base构成普通基底。
独立下界：
Jseed >= 7431500722021988334443822281722382761303526181/365375409332725729550921208179070754913983135744
= .020339356541793325... > 11672890052052913/576460752303423488 > .020249 > .02。
seed反馈：三 singleton 支持 u>=1−(S+1)/s0=67/227，integrand log(S/(s0(1−u)−1))/(u(1−u))，其余四 pair 用 rho∈[1,S] 截取许可域。直接积分得 lambda_seed 下界
95295082128894717161241716141359567325722948115/730750818665451459101842416358141509827966271488
= .13040708227043699... > 75057365825327405/576460752303423488 > .13。
四次 J_{n+1}=.020249+.13J_n 从1/50出发，实际验证 J4=23273777353/10^12>.02327；没有使用固定点或预先假设待证明的种子。

## 3. W1：全部70最终基底及1858权重（REPLAY-PASS）

实际范围 s∈[12/5,3]，s0∈[16/5,5]。由 alpha>=2，triple argument >=2s−3>=9/5，逐项有 Cω(2s−3)>1。Cω=70893/125000。证明 omega≤Cω (s≥2)：2≤s≤3 时 s omega=1+log(s−1)，函数 1+log(s−1)−Cω s 的最大值 −log Cω−Cω<0，因为 Cω sum_{j=0}^8 Cω^j/j!>1；延迟式向s>=3传播。1≤s≤2用1/s。因此整个 triple 可用 Cω 且 unit quotient 有固定幂次余量 alpha−3/s>=3/4。内层有序积分
Ibar=Cω∫_{1/s0}^{1/s} log(s0 u)log(1/(su))/u² du
=Cω[(s0+s)log(s0/s)−2(s0−s)]，
无额外阶乘。具体 one-step pointwise inequality 见 [generalized-one-step-double-sieve.tex](../../proof-library/source/generalized-one-step-double-sieve.tex)：粗糙无平方 quotient 有 k 个 [R^(1/s0),R^(1/s)) 素因子，则右边的单素数项为k，三元组项为(k−2)_+（前两个由 quotient cutoff 强制为最小两因子），所以 2−k+(k−2)_+≥2*1_{k=0}。非粗糙项均0，squareful collision另作固定幂次误差。正乘积估计的parent units中质量 I/4，再除2得 K I/8。

本轮直接在最终作用锚点 K*=6761767/1000000 而非历史旧K增量链重算 W1 base:
−∫_2^(s0−1) log(t−1)/t dt
+ (1/2)∫_{1/s0}^{min(1/s,1−2/s0)} log(s0(1−u)−1)/(u(1−u))du
−K* Ibar/8。
所有70个实际 integer_base/Q80 被独立下界严格覆盖，最小 base slack
952334945528137970149376240326505560916327/182687704666362864775460604089535377456991567872
≈5.21291209645093e−6。
反馈第j格 preimage l=max(1/s0,1−grid[j+1]/s0), r=min(1/s,1−grid[j]/s0)，j>=50, l<r 时 weight=(log(r/l)+log((1−l)/(1−r)))/2。实际1858个全部逐项通过；所有实际H(s0) point index由含s0的左闭格（左端严格小于s0，右端不小于s0）确定；该格本身是全闭格下界，不需插值。200个 Buchstab log cell weights 也逐个验证。

## 4. W2：36个基础分项/闭式质量、9902反馈权重（REPLAY-PASS）

三原始动作来自record-0026、33 expanded actions来自record-0451。与实际 finite-data actions 的参数、点项及逐项反馈权重顺序精确对应。原始Ksrc=6.81，expanded Ksrc=6.7619。

D5+保留 v+2u<1，D5−正成本 Ksrc*Cω*s0/4∫du dv/(uv) 单独处理，计算母域 ordinary 和被删角 ordinary 的各自区间。D6=(a0,a1)x(a2,a3)，D7=a0<u<v<a1，D8=(a0,a1)x(a1,a2)，其平方条件由原稿实际 gates 保证。singleton、pair feedback 区间由第1节的新独立墙排列积分重建：
- D5+/D6 的 rho=s0(1−u−v)，格墙 v>=1−u−right/s0, v<=1−u−left/s0；
- D7/D8 的 rho=(1−u−v)/u，格墙 v>=1−(1+right)u, v<=1−(1+left)u。
全部正格集合与原记录逐项一致；面积和等于整个域。只使用非负的前代反馈，不使用 D5− 的任何普通反馈。

粗切换质量的解析检查（sv:switch-mass-bounds）：9..15是rank3，alpha>=2 且 u_i<1/s<1/2。omega argument (alpha−sum u_i)/u_2 在三坐标内递减（对u_2用 alpha−u_1−u_3>0），故以各自 band 的右端点替换得到原稿 m_i 下界；omega upper=max(Cω,1/max(1,m_i))。对第二素因子的 reciprocal weight 先积有序前后槽，使用
∫_a^b log(u/a)/u² du=1/a−(1+log(b/a))/b；
∫_a^b log(b/u)/u² du=(log(b/a)−1)/a+1/b；
及W1 triple identity，独立得到7个闭式 mass。16..21使用 omega≤1、第二末槽的 reciprocal≤phi2或phi3；各有序同band块的 log mass 是 log-ratio^k/k!。不将 distinguished slot 的精确1/u 权重错误地对称化；这里仅用常数上界后才可除阶乘。
i<=19 的 unit surface 不可能，因为sum<=4/s<2<=alpha。i=20的单位曲面消去第一坐标，剩余四个有序D band，1/u1<=phi2，额外 phi2*log(phi3/s)^4/24；i=21消去最后坐标，五个有序D band，1/u6<=phi3，额外 phi3*log(phi3/s)^5/120。其余普通体积和这两项曲面在原闭式中各出现一次。此处单位曲面的归一化沿用正乘积定理和稿内rough-number mass接口，不声称重新证明外部粗糙数渐近式。

实际独立重放：
- 36*6=216个基底分项（baseline_excess, negative_ordinary, all_pair_ordinary, removed_bad5_ordinary, bad5_positive_replacement, switched_cost）全部新有理数区间被旧端点覆盖。
- 36*13=468个闭式粗质量区间全部被旧端点覆盖；“闭式质量”是数学majorant表达式的数值区间，不是实际粗糙商质量的下界。
- 三原始作用424个 singleton 和628个 pair feedback；33 expanded作用3626个 singleton 和5224个 pair feedback；总4050+5852=9902个实际权重。全数新积分区间包含于各原双向保存区间；最终 actions 的 h_weights,H_weights 与其保存下端点精确匹配。
- K*的基础部分直接通过线性换算 J2(K*)=J2(Ksrc)+(1−K*/Ksrc)*(bad5_positive_replacement+switched_cost)/5，随后加上以6.7619为原锚点的已保存 variable-kernel 增益乘K*/6.7619。3个旧作用的增益用record-0049 的 box_gain/Q80；33个 expanded 用 variable_kernel_seed_floor/Q80。全部最终 action base 得到覆盖，最小 slack
394596831344457252853211868989045883007/1461501637330902918203684832716283019655932542976
≈2.699941082961068e−10。
**该最后一步以保存的 variable-kernel 额外收益有效为条件。** 不声称本轮已重算原始559560+6089150个variable kernel盒；这部分需要验证旧majorant与新正上界的点态差、分母、rank4体积/单位曲面、相互不交以及每个实际floor，才可最终关闭T4中的变量核义务。

## 5. 解析闭包：种子、两类作用、两类Buchstab（PASS-LOCAL，依赖原稿正乘积及实际标记系数接口）

第1轮已验21项点态带计数；本轮重新核对W1 pointwise与物理 cutoff。对于 prefix B，T=log_N B，L=lambda−T，alpha=(1−T)/L>=2。保持总Q和旧selected branch。若新prime指数 Lu、Lv，按从大到小 append：singleton新square 2u<1；pair新square 2v<1, v+2u<1（先v再u）。旧full gates不改变；旧selected slots都在新slot之前，故新selected-complement gate 与 full gate 相同。剩余rough atoms在新residual level，先前coefficient构造的完整平方/选定平方乘以旧 prefix 保持。新ceiling=min(old chi,least new exponent)。W branch future third bound必须 chi<=c，不能只检查最小已指定prime；固定strict margins与structural equalities需分别处理（child cutoff=q是结构等式，sifting primes strictly below q，不能丢弃整个状态）。参阅 [finite-step-typed-closure-audit.tex](../../proof-library/source/finite-step-typed-closure-audit.tex)，其历史范围仅W1，本轮把同一机制明确扩到W2的四个普通pair域和三个singleton，不把历史W1-only结论直接替代W2。

新 residual L'=L(1-u) 或 L(1-u-v)，alpha'=1+(alpha−1)/(1-u) 或相应pair分母，因此 alpha'≥alpha≥2。W1 singleton cutoff L/s0 <= Lu，新argument rho=s0(1-u)；rho<2时仅用零lower bound。W2 singleton同理，pair D5+/D6 cutoff L/s0<=Lu，D7/D8 cutoff Lu（least newly appended prime），相应 rho=(1-u-v)/u。rho<2的普通上界可以降到s=2的cutoff再用A_+=1的比较，且所有实际上界作用 s_alpha<=3；第7轮已核验106作用的参数门槛与targets。粗糙正切换域不要求signed branch admissible，而走独立positive product theorem。不能对 individual fixed tuple 直接使用 averaged result。

Buchstab two operators 的真正普通基线是 argument6，不是5。对 parent 2<=s<=5，从更小cutoff R^(1/6) 通过least-prime恒等式：
Phi_s=Phi_6−sum_{R^(1/6)<=q<R^(1/s)}Phi_{child(q)}。
令 x=log_N q=L/(w+1)，w∈[s−1,5]，L'=Lw/(w+1)，alpha'=alpha+(alpha−1)/w，子节点physical cutoff=q、argument=w，新square 2x<L 在开区间w>1成立。归一化 measure L dx/[x(L−x)] 的绝对值恰为dw/w。上界parent使用lower children、下界parent使用upper children。DDE：
A_+(6)−∫_{s−1}^5 A_-(w)dw/w=A_+(s)，
A_-(6)−∫_{s−1}^5 A_+(w)dw/w=A_-(s)。
A_-(w)=0 for w<=2；1<=w<2的upper child靠比较许可，不插入lower node。两式故给H_new(s)=∫_{max(2,s−1)}^5 h(w)dw/w、h_new(s)=∫_{s−1}^5 H(w)dw/w。闭目标格用其右端点的lower integration limit，非负feedback保证统一下界。纯ordinary at6不假定任何defect at6。
Seed的h_J式来自同一恒等式只保留w∈[s−1,S]内H>=J，积分J log(S/(s−1))。比较seed cutoff L'/S≤x（当w≤S），不强行要求lower parent本身可用seed。Upper w<=S或w<=s_alpha<=3使用同一prefix、同一Q的较小cutoff，A_+=1无shift；不得把这一推广用于s_alpha>3。对所有finite generation 只读旧数组，取max而非相加。附加prime的最小指数≥L/6；ordinary singleton/Buchstab L'≥L/2，pair许可区 L'≥uL≥L/5；W2 switched cost为叶，不作为反馈孩子。4次seed feedback至多固定个位数/十次append后再有限430代，故稿内保守101^(-440) residual bound有充裕余量（以状态转移而非单独prime数量计深度）。所有选定精度与最小指数固定在N→∞前；仍需兑现实际 marked-family ordinary density and distribution theorem，非仅给typed abstract statement。

## 6. 状态、复现和后续

执行：
    python audit/20261130/round10_actions.py /path/to/numerical-supplement
程序标准库，原输入不写回。第7轮整数map独立 replay已有；此次L-010新增 T1、T2、T3数值基础及T4全部反馈权重的独立实跑证据，不重复430代。M-002目标区间风险已在第7轮排除；本轮明确下界种子与 upper/ lower typed transition 的归纳机制，仍依赖 P3/P4 positive/signed product theorem 的真正解析供应者。
剩余重点：T4的559560+6089150变量核实际见证（特别是33 expanded原npz是否在1106包中）；若缺则像N-014一样追溯旧发布、逐项与1106实际收益绑定。再核验210 inverse cells与clamp2的 U3/U4 插入，以及剩余 G1/G2/G3/I3c、U10/U11、C3/C4/C5等。没有确证新的S0；未编译Lean；主定理尚未最终验收。