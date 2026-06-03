# 光学正负温耦合验证项目 Codex 上下文说明（PDF 提取文本）

- 来源文件: 光学正负温耦合验证项目_Codex上下文说明.pdf
- 页数: 4
- 提取工具: pypdf 6.10.0
- 说明: 该文件用于 Codex/全文搜索快速读取上下文；版式、图表和分页以原 PDF 为准。

## Page 1

Codex context brief | optical positive/negative-temperature coupling
光学正/负温度耦合验证项目
Codex 上下文说明
用途：供 Codex 快速理解本项目的物理目标、变量约定、仿真任务与注意事项
一句话目标：在有限谱的非线性多模/时域晶格中，构造正温度子系统与负温度子系统并建立热接触；优
先验证纯热接触下能量从负温系统流向正温系统。若四波混频导致光功率也交换，则改用巨正则描述，
同时跟踪温度 T 与化学势 μ 对能量流和功率流的共同驱动。
1. 项目主线
 研究对象：弱非线性、多模、有限谱的光学系统，重点放在时域合成晶格/mesh lattice，也可用离散 Kerr 
波导阵列作为等效模型。
 热化机制：非线性四波混频（FWM）导致模式占据数随机重分配；它不是需要完全消除的“噪声”，而是 
Rayleigh-Jeans 热化的微观机制。
 热力学语言：总光功率 P 对应粒子数；线性哈密顿量对应内能 U；非线性哈密顿量 H_NL 在弱非线性下
小，但总哈密顿量 H_tot = H_L + H_NL 才是严格守恒量。
 验证目标：在 A、B 两个子系统热接触时，若 A 为负温、B 为正温，负温系统应表现为“比任意正温更
热”，纯热流应从 A 指向 B。
 关键分歧：若接触过程同时交换 P，则不能只看 U 的变化来声称“热流方向”；必须使用 T、μ、P、U 的
完整熵产生或广义输运分析。
2. 统一符号与正负温判据
为了避免传播常数、准能量和热力学能级的符号混乱，建议在代码中统一使用热力学能级 E_i。若从 2019 
Nature Photonics 的波导记号出发，可令 E_i = -ε_i，其中 ε_i 是线性传播本征值；也可以直接用 β_i 作为
能级，但必须全局保持一致。
P        = sum_i n_i,                       n_i = |c_i|^2
U        = sum_i E_i n_i,                   u = U / P
E_bar    = (1/M) sum_i E_i                  # 无限温/等占据阈值
T > 0    if u < E_bar                       # 低能级占据更高
T < 0    if u > E_bar                       # 高能级占据更高
T = ±    at u = E_bar                       # Rayleigh-Jeans ∞ 等占据极限
平衡态模式占据使用 Rayleigh-Jeans 分布。推荐的 Codex 实现形式如下：
n_i = T / (E_i - mu)
P   = sum_i T / (E_i - mu)
U   = sum_i E_i * T / (E_i - mu)
T > 0 requires mu < min(E_i);   T < 0 requires mu > max(E_i);
all n_i must be positive.
若沿用文献中的 ε_i 记号，可写成 n_i = -T/(ε_i + μ)。不要在同一程序中混用这两套符号。
3. 基础动力学模型
连续传播近似下，优先使用离散非线性薛定谔型耦合模方程。一个方便与文献对齐的写法是：
i d a_n/dz + Δ_n a_n + κ(a_{n+1}+a_{n-1}) + γ|a_n|^2 a_n = 0
L_{nn}=Δ_n,  L_{n,n±1}=κ,  L φ_i = ε_i φ_i,  E_i=-ε_i
a(z) = sum_i c_i(z) φ_i,    n_i(z)=|c_i(z)|^2

## Page 2

Codex context brief | optical positive/negative-temperature coupling
对时域合成 mesh lattice，可先使用离散轮次映射模拟 u_n^m、v_n^m 的演化；在弱调制/连续极限下再
映射到等效耦合模方程。无论采用哪种形式，后处理必须统一为“线性本征模投影 - 模式占据 - 
P/U/T/μ”的流程。
4. 两类接触问题必须区分
情形 约束 项目中的处理原则
正则热接触 每个子系统的 P_A、P_B 近似不变，
只允许 U 交换。
最适合验证“热量从负温流向正
温”。判断量是 U_A、U_B 的反向变
化与 T_A、T_B 的趋同。
巨正则接触 U 与 P 都可交换，常由跨子系统线性
耦合/FWM 混合引起。
不能单独用 U 流向解释热流。必须同
时计算功率流 J_P、能量流 J_U、化
学势 μ 和总熵产生。
JT/非弱非线性过程 H_NL 不再可忽略，U 不是严格守恒；
线性能量与非线性能量可相互转换。
应跟踪 H_tot、H_L、H_NL。此时可
讨论 Joule-Thomson-like 交换，但不
要直接套用弱非线性 RJ 判据。
若使用 A 子系统的变化量 dU_A、dP_A 表示瞬时交换，在固定模式数 M_A、M_B 且总 U、P 守恒时，总
熵变的一阶形式可写成：
dS_total = (1/T_A - 1/T_B) dU_A + (mu_B/T_B - mu_A/T_A) dP_A
For pure heat contact: dP_A  0, so the sign is controlled only by 1/T_A - 1/T_B.≈
注意：T_A < 0 且 T_B > 0 时，1/T_A < 0 < 1/T_B。若能量从 A 流向 B，则 dU_A < 0，这会使 dS_total > 
0，符合第二定律。
5. 推荐的数值验证流程
 1) 构造两个有限谱子系统 A、B：分别给定 L_A、L_B、模式数 M_A、M_B 与能级 E_i。谱必须有上下界，
负温才有定义。
 2) 初始化：A 选取 u_A=U_A/P_A > mean(E_A) 形成 T_A<0；B 选取 u_B<mean(E_B) 形成 T_B>0。可用目
标 RJ 分布加随机相位生成初态。
 3) 孤立演化预热化：分别运行 A、B，确认 P 和 H_tot 守恒，模式占据趋近 RJ 分布，退相干后再接触。
 4) 建立弱接触：用小耦合 η 连接边界或指定耦合矩阵 V_c。先做 η 扫描，避免接触过强导致非热化的相干
振荡。
 5) 记录诊断量：P_A/P_B、U_A/U_B、H_NL,A/H_NL,B、H_tot、n_i、T_A/T_B、μ_A/μ_B、S_A/S_B、
J_U、J_P。
 6) 判据：若 J_P≈0，则检查能量是否由负温侧流向正温侧；若 J_P 不可忽略，则报告巨正则输运和 
dS_total，不把 U 的单独变化解释为纯热流。
6. Codex 需要实现/维护的核心模块
模块名 功能
build_lattice(params) 生成 L、站点数、边界条件、势能/失谐 Δ_n、耦合 κ。
calc_modes(L) 求本征值 ε_i、本征模 φ_i，并转换为热力学能级 E_i=-
ε_i。
solve_RJ(E,P,U) 由 P、U、E_i 求 T、μ；必须检查 n_i>0 和数值唯一性。
init_RJ_state(E,P,T,mu,seed) 按 RJ 占据与随机相位生成初始场，并归一化到目标 P、
U。
rhs_dnls(z,a,params) 耦合模方程右端；优先 MATLAB 实现，使用复向量。
calc_observables(a,L,gamma,modes) 输出 P、H_L、H_NL、H_tot、U、n_i、entropy、RJ fit 
error。
run_contact_scan(config) 扫描 η、γ、初始 T_A/T_B、P_A/P_B，保存可复现实验数

## Page 3

Codex context brief | optical positive/negative-temperature coupling
据。
plot_thermo_diagnostics(result) 绘制 U/P/T/μ/S/J_U/J_P 与模占据 RJ 拟合图。
语言要求：优先 MATLAB。除非明确要求，不要把主仿真改成 Python。
7. 输出量与验收标准
检查项 量 标准/解释
守恒检查 relerr(P_total), relerr(H_tot) 通常应 < 1e-6 到 1e-4；若更差，先修
正积分器或步长。
弱非线性条件 max(|H_NL|/|H_L|) 若不小，不能把 U=H_L 近似当作严格
内能。
温度符号 u=U/P 与 mean(E_i) 比较 A 必须稳定处于 u>mean(E) 的负温
区，B 处于 u<mean(E) 的正温区。
RJ 热化 n_i 与 T/(E_i-μ) 的拟合残差 退相干/时间平均后应减小；简并模应
看组平均占据。
纯热接触 |dP_A| << |dU_A|/energy_scale 满足时才能直接说热流方向。
巨正则接触 dS_total、J_U、J_P、T、μ 用完整熵产生判断第二定律；不要只
看 U。
8. 当前研究判断与风险点
 核心可验证命题：负温系统不是“低温”，而是比任意正温系统更热；与正温系统纯热接触时，热量应从
负温侧流向正温侧。
 最大实验/数值风险：实际时域晶格中 FWM 或边界耦合可能同时交换光功率 P，使问题从正则系综变成巨正
则系综。此时能量流可能被粒子流/化学势项拖拽，必须分解分析。
 H_L 与 H_tot 的风险：文献中常在弱非线性下以线性哈密顿量定义 U，但严格守恒的是 H_tot。程序必须持
续输出 H_NL 占比，作为近似有效性的证据。
 准能量/传播常数风险：Floquet 或 mesh lattice 的本征相位可能具有 2π 周期。热力学计算不能随意把谱
折叠/平移；必须固定同一有效哈密顿量分支并保持排序一致。
 退相干与平均：单次相干演化可能有振荡。热化判据应基于足够长距离/轮次后的时间平均、相位随机平均
或多初态平均。
9. 给 Codex 的最小任务提示
可直接把下面这段作为后续代码任务的系统上下文：
本项目研究有限谱弱非线性光学多模/时域晶格中的正温度与负温度耦合。
 请用 MATLAB  实现离散 Kerr 耦合模方程和光学热力学后处理。
 统一使用热力学能级 E_i，P=sum(n_i)，U=sum(E_i*n_i)，RJ: n_i=T/(E_i-mu)。
T>0  对应 u=U/P<mean(E_i)，T<0  对应 u>mean(E_i)。
 构造 A(T<0)  与 B(T>0) 两个子系统，先分别热化，再弱耦合。
 每一步输出 P、U、H_NL、H_tot、T、mu、S、J_U、J_P  和 RJ 拟合误差。
 若 P_A/P_B 不守恒，不要按正则系综解释；必须使用巨正则熵产生公式分析。
优先保证数值守恒与符号约定一致，再做物理结论。
10. 参考依据（项目内材料）
 Wu, Hassan & Christodoulides, Nature Photonics 2019：建立多模非线性光学系统的热力学框架，给出 
RJ 分布、状态方程、U/P/M 变量与负温可能性。
 Parto et al., Optics Letters 2019：给出温度 T 与化学势 μ 的存在性、唯一性与正/负温判据。

## Page 4

Codex context brief | optical positive/negative-temperature coupling
 Marques Muniz et al., Science 2023：在 time-synthetic mesh lattice 中观测负光学温度下的等熵/Joule 
热力学过程。
 Baudin et al., PRL 2023：在多模光纤中观测负温 RJ 平衡态。
 Dinani et al., Nature Photonics 2025：展示光热力学用于光路由；强调 H_L、H_NL 与 JT-like 交换。
 Lian et al., PRL 2024：讨论光学波导阵列中的热/功率耦合输运，提示巨正则情形下要同时处理热流与粒子
流。
 Agrawal, Nonlinear Fiber Optics：FWM、SPM、XPM、光纤非线性与色散等基础。
 Pathria & Beale, Statistical Mechanics：系综、温度、化学势、熵与约束的统计物理基础。
