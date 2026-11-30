# 第12轮：U3/U4 两次表传递与普通筛参考成本

基准：1106 冻结提交 3ffa2d159c9974e2ca6d5f930c0f2c16baa0135e。本轮不修改正文、常数、缺陷表或 Lean 工程。承接第11轮已验的作用数值输入，审查 T5 的两次实际表插入及 L-011 的 U3/U4 原始普通筛积分。原稿定位 [numerical-appendix.tex](../../paper/release-20261106/en/numerical-appendix.tex) num:one-prefix-upper-integrals、num:table-change-integral、num:successive-table-gains、num:cost-slope；[argument.tex](../../paper/release-20261106/en/argument.tex) 十一项根功能与表变更。局部数值验证仍依赖实际标记筛族、正乘积定理、普通线性筛函数定义和密度定理等解析供应者，不是全稿认证。

## 1. 实际表与参考端点绑定

从真实 finite-construction-data.json 取 H/h 的248、312、430代，每张表两列各200项。逐项比较 record-0452.json、record-0766.json、record-0504.json arms[1]，验证实际数组完全相同、全部非负以及三代单调 H248<=H312<=H430、h248<=h312<=h430；不是只比较最终哈希。H为Q80整数，本轮不重新做已验430代递推。

witnesses/record-0635.json 的 bank=record-0452.json，U3/U4上端点与实际 lower_root_bounds 中的两项精确相等，且 record-0521.direct_lower_terms 与当前根账本一致。因此两个参考成本明确属于 H248，不是已经使用430代的成本。第4节另独立积分覆盖其数值方向，避免仅靠源记录的 bank 名称证明数值正确。

## 2. 完整物理几何和解析传递（PASS-LOCAL）

a=417/5000, mu=25/128, d=59/250, e=57/224。原稿的 U_j^(m)=4∫(A_+(s_j(t))-H_m(s_j(t)))/(t L_j(t))dt。令 L=A-Bt、s=max(2,L/a)，缺陷表在参数>5时零扩展。

| piece | physical interval | A | B | multiplicity | actual nonzero-support cells |
|---|---|---|---|---:|---:|
| shared_first | (a,mu) | 1/2 | 1/2 | 2 | 9 |
| U3_middle | (mu,e) | 57/64 | 5/2 | 1 | 90 |
| U3_classical | (e,1/3) | 1/2 | 1 | 1 | 49（含clamp2） |
| U4_middle | (mu,d) | 57/64 | 5/2 | 1 | 62 |

共同首段在两个负成本各出现一次，故multiplicity=2；每项4与Chen factor 1/4相消。对增强首段、两中段，v(t)≤(1+t)/2，因而 alpha=(1-t)/(v(t)-t)≥2；在t<e时2t<v(t)，唯一旧slot的full/selected gate保留，实际cutoff=min(a,L/2)≤a<t。各开域可先选紧子域及固定缓冲，再取端点极限。U3经典尾在总水平1/2从下逼近，使用经典below-half完整模数接口而非强制增强full-square条件。后者必须由P3/P4的实际supplier兑现。不能把单个prime标记tuple的点态估计代替平均估计。

对affine piece，所有 inverse-cell cutpoint 由 (A-a*s_j)/B 精确生成；再用子区间中点只确定其已由精确端点分割的格。构造包含每一物理piece两端及域内全部2至5的逆节点；检查连续子区间长度和=整个区间长度。每一stage的210个真实row key与新生成geometry双射，每个row的A,B,multiplicity、left/right及log_argument均相等。

在共享首段 t∈(a,83/500) 时，L/a∈(5,4583/834)，H_m=0，所以表增益0，但普通A_+质量仍必须计入参考成本。经典尾t∈(833/2500,1/3) 满足L/a<2，采用s=2的比较：降低筛除阈值至N^(L/2)只增加上计数，仍为合法upper bound。此clamp为正测度区间，不能当作单点略过；其ratio恰为834/833。对真实三代数组，H(2)应分别取min(H49,H50)/Q80，再做差，而不是先逐cell差再取min。实际三个min整数：
248:37051106177624312459104；
312:37052227344189334502850；
430:37052565421922458792801。
本数据恰好各代H49=H50，不因本次相等而删掉一般的min规则。

∫_l^r dt/[t(A-Bt)]=(1/A)log[r(A-Bl)/(l(A-Br))]。未clamp时也可在s坐标积分 ds/[s(A-a*s)]，两种ratio精确一致。对于任何两有效表，原稿 T(H_m,H_n)=(U3^m-U3^n+U4^m-U4^n)/4，属于同一个上界函数的恒等差。若旧保存上界≥实际参考integral，新 upper 可以减去已证的非负T下界；不从任意两个独立上界中减去差值。闭格处零测壁无影响，clamp则始终使用三代分别取min的值。望远镜恒等式在整个域成立。

## 3. 两次420行独立重算（REPLAY-PASS）

输入 witnesses/record-0771.json、0772.json（248->312），0500.json、0501.json（312->430），0635.json及真实finite-data。脚本对每个所读文件校验内部MANIFEST长度、SHA256。仍未比较完整ZIP外部SHA256。

round12_table_insertions.py 独立生成物理区间。原48项正atanh的floor用精确Fraction重算，独立支对log使用192项Mercator，W=2^192，逐次有向舍入；令v=1-1/x，在二进制range reduction后1≤x≤2，0≤v≤1/2，尾≤2v^193/193。对每一row验证原floor重建精确相等，且独立log下端点给出的Q112 floor≥原floor。结果420行全部相等（各stage210，stronger=0，不意味着没有严格的未舍入余量）。

248->312:
1332969598935451086936362257/1298074214633706907132624082305024
≈1.0268824262190517e-6；
312->430:
282218209595396890358020075/1298074214633706907132624082305024
≈2.174130002844512e-7。
两次clamp贡献分别约2.225332590937731e-9、6.710291059892951e-10。逐stage各piece整数和与保存报告及实际 lower_auxiliary_bounds 精确一致。
总保存T=403796952132711994323595583/324518553658426726783156020576256
≈1.2442954265035029e-6。
在每个物理interval上，delta248->430=delta248->312+delta312->430，包括clamp。使用同一精确log区间，直接增量区间的上下端点恰等于两次分别计算的未舍入端点之和；直接Q112逐行floor总和≥分两次floor的总和≥所选T。这不是宣称不同floor操作一般可交换。

## 4. U3/U4 原参考普通筛积分独立复算（REPLAY-PASS）

round12_ordinary_upper.py 未调用原有数值表或其积分模块；以标准线性筛DDE生成独立有理数多项式：
A_+=1 on [1,3]，A_-=0 on [1,2]，
A_+'(s)=A_-(s-1)/(s-1), s>3；
A_-'(s)=A_+(s-1)/(s-1), s>2。
在[j,j+1]取x=2s-2j-1∈[-1,1]。前一段相应polynomial P(x)近似旧 numerator，导数为 P(x)/(2j-1+x)。用40项几何展开 1/(k+x), k=2j-1≥3，统一尾≤1/[k^40(k-1)]，积分从-1出发保持边界连续。若前一same-type段的uniform误差为 e_o，前一other-type段误差 e_p，P的系数绝对值和为 M，则新段误差≤e_o+2[e_p/(k-1)+M/(k^40(k-1))]。系数、积分与误差全为Fraction，无浮点决策。
A_+ 在[3,4]、[4,5]、[5,6]误差分别≤4.113e-20、6.855e-20、9.254e-20。最大实际参数4583/834<6。

把真实ordinary integral映至s=L/a坐标，分割整数壁，权重=1/[s(A-a*s)]=(1/s+a/(A-a*s))/A。每段poly通过Horner仿射代换至[-1,1]；每个reciprocal affine采用56项几何展开，整段严格正且|ratio|<1。对乘积全次数的偶次项使用精确矩2/(j+1)，尾的sup norm乘以区间长度；DDE误差另乘正权重的显式上界。s≤3的A_+=1，用严格log primitive。H_m部分用独立192项Mercator区间及原物理cell常量，>5为0，<2使用min clamp。于是原参考成本upper≤实际冻结上端点的差严格为正。

H248实际U3独立区间约20.31242235195677，宽2.413974503493786e-18，原上界−新上界约1.412972641810671e-7；
H248实际U4独立区间约14.058682905810928，宽2.2950745329468935e-18，原上界−新上界约1.0446980894127443e-7。
同时重新计算H312及H430完整两项成本：
312 U3≈20.312418344095683, U4≈14.05868280614231；
430 U3≈20.3124174946611, U4≈14.058682785924892。
保存的160位有理数向外区间见round12_ordinary_results.json。两个独立cost interval做差时会损失约1.18e-18的宽度，所以不要用该较粗差替代第3节直接表积分的严格端点；后者已完整通过。原稿保存上界已有严格余量，本轮未采用较强端点改变K或c。

## 5. 实际最终下界账本：T只加入一次

根11项按冻结weight有理数求和/4得到 R0=record-0521.direct_lower_initial_eleven。
定义 base=R0+priority_subdivision_gain_lower+(ordinary_start_change_lower-removed_H248_upper+∑I_{j,w}m_w+restoration_L2_lower)/4，m_a=3,m_h=1。
实际精确等于record-0521.direct_raw_at_K0≈1.9586410636151275。
直接current lower=base+(K0-K)*feedback_original_slope+T+(.002095161+.003799514-.002372094)，K0=6.7619。T只出现一次，其他根、L1/L2 starts及旧H248 removal、L5/L6及四前缀ordinary estimate不切换为H430。本轮实际精确assert direct等于record-0521.direct_current_raw，减去retained_rounding_surplus等于selected_current_raw，再加paired_raw_increment=.000595792得到冻结lower_raw_endpoint。
最终raw≈1.9628246306472719，扣两个冻结reserve及c，精确剩余
13457260926863633771775678584711245753/2742952509978644604793778369418231808000000000
≈4.906122463989873e-9>0。这里只验证实际账本，其他根和C3/C4/C5积分仍为待独立验证的输入。

## 6. 实跑记录与复现

最终两次表插入及账本验证任务65ece2c5ca2542cbbce6aee5d85dae38，exit0，0.4996382170011202秒。初次局部脚本有Fraction字符串分子类型错误（任务1e81216340214563935956739217f82e），已改为int并完整重跑；不是证书失败。普通积分独立任务5c7188f573194c47aa9e37a9801304c8，exit0，1.4971890569995594秒。
    python audit/20261130/round12_table_insertions.py /path/to/numerical-supplement /path/outside/supplement/round12_results.json
    python audit/20261130/round12_ordinary_upper.py /path/to/numerical-supplement /path/outside/supplement/round12_ordinary_results.json

四个实际文件SHA256：
round12_table_insertions.py 4d0deebabbde38206bf8dfa8a323f5004d5826bf2a8bd5de31de63ff7a7b8a89
round12_results.json 5c978775be09031eba625ff7e92622afa757981a4d8dcfe316312550d99394d2
round12_ordinary_upper.py 84511dd654685f2cc75f6e3dad678b9ec10487b50e12fe078f5415be2344da59
round12_ordinary_results.json e3a2e274a344569e0f7a3b912b12e1049bf6c0f50d4f84f02d1197bc8e556918

## 7. 结论和下一步

T1–T5的实际数值输入、430代整数更新、两次真实表插入均有独立实跑链；L-010的数值义务可关闭，解析供应者仍依赖实际marked-family/P3/P4（不要把其余未验义务伪装成完成）。L-011中U3/U4参考普通筛数值和表插入通过；其余L1/L2/L5、U7/U8/U9、剩余U10/U11/priority floors及C3/C4/C5、restore slabs仍待验。建议下一轮优先审查 L1/L2普通起点变更和removed H248/restoration_L2（避免将L1误用缺陷种子），然后完成C3/C4/C5实际见证；亦保留上界大型积分及解析P3/P4全接口待验。未发现新的确证S0，未执行Lean编译，未最终认证主定理。