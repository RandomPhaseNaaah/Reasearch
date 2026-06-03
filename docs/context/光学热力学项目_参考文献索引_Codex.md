# 光学热力学项目参考文献索引（Codex 版）

用途：为 Codex 提供本项目的参考文献地图。它不是正式论文参考文献表；正式写作时仍应以 EndNote/BibTeX/出版社页面核对作者、卷期、页码和 DOI。

## 使用约定
- `citation_key` 用于代码注释、LaTeX 草稿和项目说明中的内部引用。
- `P0` 为本项目正温/负温耦合验证、Rayleigh-Jeans 分布、温度/化学势求解和时域晶格建模的核心引用。
- 截图中被截断或缺失的条目已尽量补全；标为 `P4` 的条目必须先核查元数据。

## 优先级说明
- `P0`: 当前正/负温耦合验证与代码实现的核心引用
- `P1`: 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- `P2`: 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- `P3`: 基础背景；用于统计力学、负温、有限系统、凝聚等概念来源
- `P4`: 元数据不完整；暂不建议作为正式引用

## P0 核心文献
- `Dinani2025_NatPhoton_UniversalRouting` - Dinani, H. M. et al. (2025). Universal routing of light via optical thermodynamics. Nature Photonics. DOI: 10.1038/s41566-025-01756-4
  - 作用：本项目关于时域晶格、JT-like expansion、模式热化和近零温路由的直接参考；代码中应关注 H_tot、H_L=-U、H_NL、P 与模占据的计算。
- `Lian2024_PRL_CoupledTransport` - Lian, M. et al. (2024). Coupled Thermal and Power Transport of Optical Waveguide Arrays: Photonic Wiedemann-Franz Law and Rectification Effect. Physical Review Letters. DOI: 10.1103/PhysRevLett.133.116303
  - 作用：与本项目正温/负温系统耦合验证最接近：同时跟踪 optical power 与 internal energy transport，提供热流/粒子流耦合、整流和负温输运框架。
- `MarquesMuniz2023_Science_SM` - Marques Muniz, A. L. et al. (2023). Supplementary Materials for: Observation of photon-photon thermodynamic processes under negative optical temperature conditions. Science supplementary materials. DOI: 10.1126/science.ade6523
  - 作用：实验细节、耦合光纤环、时域合成 mesh lattice、演化方程和数据处理的主要技术来源；代码实现时优先核对补充材料。
- `Baudin2023_PRL_NegativeRJ` - Baudin, K. et al. (2023). Observation of Light Thermalization to Negative-Temperature Rayleigh-Jeans Equilibrium States in Multimode Optical Fibers. Physical Review Letters. DOI: 10.1103/PhysRevLett.130.063801
  - 作用：负温 RJ 平衡的直接实验验证；说明有上、下界能谱时高阶能级可被热力学优先占据。
- `MarquesMuniz2023_Science_NegativeTempProcesses` - Marques Muniz, A. L. et al. (2023). Observation of photon-photon thermodynamic processes under negative optical temperature conditions. Science. DOI: 10.1126/science.ade6523
  - 作用：本项目关于负温时域晶格实验的核心参考；包含负温等熵膨胀/压缩、Joule expansion 和光子-光子热力学过程。
- `Pourbeyram2022_NatPhys_RJObservation` - Pourbeyram, H. et al. (2022). Direct observations of thermalization to a Rayleigh-Jeans distribution in multimode optical fibres. Nature Physics. DOI: 10.1038/s41567-022-01579-y
  - 作用：模式分解直接观察 RJ 分布；支持“非线性只负责混合/热化，P 与线性 Hamiltonian 近似守恒”的实验论据。
- `Wu2019_NatPhoton_OpticalThermodynamics` - Wu, F. O.; Hassan, A. U.; Christodoulides, D. N. (2019). Thermodynamic theory of highly multimoded nonlinear optical systems. Nature Photonics. DOI: 10.1038/s41566-019-0501-8
  - 作用：本项目理论根基：定义 optical entropy、internal energy U、optical power P、Rayleigh-Jeans 分布、温度 T 与化学势 mu，并讨论正/负温。
- `Parto2019_OptLett_TMuConditions` - Parto, M. et al. (2019). Thermodynamic conditions governing the optical temperature and chemical potential in nonlinear highly multimoded photonic systems. Optics Letters. DOI: 10.1364/OL.44.003936
  - 作用：给定能谱、输入 P 和 U 时求解 T 与 mu 的关键文献；适合直接指导 MATLAB 数值求解和正/负温判据。
- `Ramsey1956_PR_NegativeTemperature` - Ramsey, N. F. (1956). Thermodynamics and Statistical Mechanics at Negative Absolute Temperatures. Physical Review. DOI: 10.1103/PhysRev.103.20
  - 作用：负绝对温度的经典理论源头；用于解释负温比任意正温更“热”、需有上界能谱。

## 全部参考文献条目
### Pyrialakos2025_NatCommun_Funneling
- 年份：2025
- 作者：Pyrialakos, G. G. et al.
- 标题：Conservative port-to-port funneling of light in nonlinear photonic lattices
- 期刊/来源：Nature Communications
- DOI：10.1038/s41467-025-64691-6
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：与2025路由工作相邻；证明非线性保守阵列中端口到端口汇聚/漏斗化可由热力学过程实现。

### Kirsch2025_NatPhys_JTExpansion
- 年份：2025
- 作者：Kirsch, M. S. et al.
- 标题：Observation of Joule-Thomson photon-gas expansion
- 期刊/来源：Nature Physics
- DOI：10.1038/s41567-024-02736-1
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：用于理解 photon gas 的 JT expansion；与2025 Nature Photonics 中 kinetic/nonlinear Hamiltonian 交换的解释相互印证。

### Dinani2025_NatPhoton_UniversalRouting
- 年份：2025
- 作者：Dinani, H. M. et al.
- 标题：Universal routing of light via optical thermodynamics
- 期刊/来源：Nature Photonics
- DOI：10.1038/s41566-025-01756-4
- 优先级：P0 - 当前正/负温耦合验证与代码实现的核心引用
- 项目用途：本项目关于时域晶格、JT-like expansion、模式热化和近零温路由的直接参考；代码中应关注 H_tot、H_L=-U、H_NL、P 与模占据的计算。

### Ren2024_OptLett_DaltonPressure
- 年份：2024
- 作者：Ren, H. et al.
- 标题：Dalton's law of partial optical thermodynamic pressures in highly multimoded nonlinear photonic systems
- 期刊/来源：Optics Letters
- DOI：N/A
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：光热力学压力的扩展；可作为多组分/多子系统压力类比的参考。

### Lian2024_PRL_CoupledTransport
- 年份：2024
- 作者：Lian, M. et al.
- 标题：Coupled Thermal and Power Transport of Optical Waveguide Arrays: Photonic Wiedemann-Franz Law and Rectification Effect
- 期刊/来源：Physical Review Letters
- DOI：10.1103/PhysRevLett.133.116303
- 优先级：P0 - 当前正/负温耦合验证与代码实现的核心引用
- 项目用途：与本项目正温/负温系统耦合验证最接近：同时跟踪 optical power 与 internal energy transport，提供热流/粒子流耦合、整流和负温输运框架。

### Ferraro2024_PRX_Calorimetry
- 年份：2024
- 作者：Ferraro, M. et al.
- 标题：Calorimetry of Photon Gases in Nonlinear Multimode Optical Fibers
- 期刊/来源：Physical Review X
- DOI：10.1103/PhysRevX.14.021020
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：以量热学方式验证 photon gas 热力学变量；可用于温度、热容、能量交换的实验解释。

### Zhong2023_NatCommun_Universality
- 年份：2023
- 作者：Zhong, Q. et al.
- 标题：Universality of light thermalization in multimoded nonlinear optical systems
- 期刊/来源：Nature Communications
- DOI：10.1038/s41467-023-35891-9
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：支持“热化到 RJ 分布具有普适性”的论点；用于跨平台解释。

### Wu2023_CommPhys_AuthorCorrection
- 年份：2023
- 作者：Wu, F. O. et al.
- 标题：Author Correction: Entropic thermodynamics of nonlinear photonic chain networks
- 期刊/来源：Communications Physics
- DOI：N/A
- 优先级：P3 - 基础背景；用于统计力学、负温、有限系统、凝聚等概念来源
- 项目用途：2020 Communications Physics 主文的勘误；正式引用时应与 Wu2020 主文同时核查。

### Ren2023_PRL_OpticalPressure
- 年份：2023
- 作者：Ren, H. et al.
- 标题：Nature of Optical Thermodynamic Pressure Exerted in Highly Multimoded Nonlinear Systems
- 期刊/来源：Physical Review Letters
- DOI：10.1103/PhysRevLett.131.193802
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：解释 optical thermodynamic pressure 与电磁辐射压力/熵项之间的关系；不是本项目主线，但有助于理解 M 的共轭量。

### Price2023_PRA_HydrodynamicsMesh
- 年份：2023
- 作者：Price, H. et al.
- 标题：Theory of hydrodynamic phenomena in optical mesh lattices
- 期刊/来源：Physical Review A
- DOI：N/A
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：时域/mesh lattice 中的流体动力学类比背景；可辅助理解合成维度中的传播方程。

### Onorato2023_PhysRep_WaveTurbulence1D
- 年份：2023
- 作者：Onorato, M. et al.
- 标题：Wave turbulence and thermalization in one-dimensional chains
- 期刊/来源：Physics Reports
- DOI：N/A
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：波湍流与一维链热化的综述；用于与光热力学的平衡统计语言区分。

### MarquesMuniz2023_Science_SM
- 年份：2023
- 作者：Marques Muniz, A. L. et al.
- 标题：Supplementary Materials for: Observation of photon-photon thermodynamic processes under negative optical temperature conditions
- 期刊/来源：Science supplementary materials
- DOI：10.1126/science.ade6523
- 优先级：P0 - 当前正/负温耦合验证与代码实现的核心引用
- 项目用途：实验细节、耦合光纤环、时域合成 mesh lattice、演化方程和数据处理的主要技术来源；代码实现时优先核对补充材料。

### Baudin2023_PRL_NegativeRJ
- 年份：2023
- 作者：Baudin, K. et al.
- 标题：Observation of Light Thermalization to Negative-Temperature Rayleigh-Jeans Equilibrium States in Multimode Optical Fibers
- 期刊/来源：Physical Review Letters
- DOI：10.1103/PhysRevLett.130.063801
- 优先级：P0 - 当前正/负温耦合验证与代码实现的核心引用
- 项目用途：负温 RJ 平衡的直接实验验证；说明有上、下界能谱时高阶能级可被热力学优先占据。

### MarquesMuniz2023_Science_NegativeTempProcesses
- 年份：2023
- 作者：Marques Muniz, A. L. et al.
- 标题：Observation of photon-photon thermodynamic processes under negative optical temperature conditions
- 期刊/来源：Science
- DOI：10.1126/science.ade6523
- 优先级：P0 - 当前正/负温耦合验证与代码实现的核心引用
- 项目用途：本项目关于负温时域晶格实验的核心参考；包含负温等熵膨胀/压缩、Joule expansion 和光子-光子热力学过程。

### Xiong2022_PRA_KSpaceFunneling
- 年份：2022
- 作者：Xiong, Z. et al.
- 标题：K-space thermodynamic funneling of light via heat exchange
- 期刊/来源：Physical Review A
- DOI：10.1103/PhysRevA.105.033529
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：动量空间/模式空间中的热交换漏斗化；可作为正负温耦合后能量重分布的类比。

### Wu2022_PRL_OAMThermalization
- 年份：2022
- 作者：Wu, F. O. et al.
- 标题：Thermalization of Light's Orbital Angular Momentum in Nonlinear Multimode Waveguide Systems
- 期刊/来源：Physical Review Letters
- DOI：10.1103/PhysRevLett.128.123901
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：将光的 OAM 模态纳入热化框架；说明热力学语言不局限于空间导模。

### Wright2022_NatPhys_ReviewMMNLO
- 年份：2022
- 作者：Wright, L. G. et al.
- 标题：Physics of highly multimode nonlinear optical systems
- 期刊/来源：Nature Physics
- DOI：10.1038/s41567-022-01691-z
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：多模非线性光学系统综述；用于建立 MMNLO 背景、术语和实验平台。

### Pyrialakos2022_PRL_NonHermitianThermalization
- 年份：2022
- 作者：Pyrialakos, G. G. et al.
- 标题：Thermalization Dynamics of Nonlinear Non-Hermitian Optical Lattices
- 期刊/来源：Physical Review Letters
- DOI：10.1103/PhysRevLett.128.213901
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：非厄米情况下热化的扩展；本项目若暂不考虑增益/损耗，可作为边界参考。

### Pourbeyram2022_NatPhys_RJObservation
- 年份：2022
- 作者：Pourbeyram, H. et al.
- 标题：Direct observations of thermalization to a Rayleigh-Jeans distribution in multimode optical fibres
- 期刊/来源：Nature Physics
- DOI：10.1038/s41567-022-01579-y
- 优先级：P0 - 当前正/负温耦合验证与代码实现的核心引用
- 项目用途：模式分解直接观察 RJ 分布；支持“非线性只负责混合/热化，P 与线性 Hamiltonian 近似守恒”的实验论据。

### Jung2022_NatCommun_TopologicalEdgeThermal
- 年份：2022
- 作者：Jung, P. S. et al.
- 标题：Thermal control of the topological edge flow in nonlinear photonic lattices
- 期刊/来源：Nature Communications
- DOI：10.1038/s41467-022-32069-7
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：拓扑边缘流的热控制；用于理解热化对拓扑/边缘态输运的影响。

### Chen2022_Nature_ContinuousBEC
- 年份：2022
- 作者：Chen, C. et al.
- 标题：Continuous Bose-Einstein condensation
- 期刊/来源：Nature
- DOI：N/A
- 优先级：P3 - 基础背景；用于统计力学、负温、有限系统、凝聚等概念来源
- 项目用途：光子/准粒子凝聚背景；与 RJ condensation、光子气体热化有概念关联，但不是本项目主线。

### Bloch2022_NatRevPhys_NonEqBECPhotonics
- 年份：2022
- 作者：Bloch, J. et al.
- 标题：Non-equilibrium Bose-Einstein condensation in photonic systems
- 期刊/来源：Nature Reviews Physics
- DOI：N/A
- 优先级：P3 - 基础背景；用于统计力学、负温、有限系统、凝聚等概念来源
- 项目用途：光子系统非平衡 BEC 综述；用于区分 bath-driven photon BEC 与本项目的 conservative RJ thermalization。

### Berti2022_PRL_DisorderThermalization
- 年份：2022
- 作者：Berti, N. et al.
- 标题：Interplay of Thermalization and Strong Disorder: Wave Turbulence Theory, Numerical Simulations, and Experiments in Multimode Optical Fibers
- 期刊/来源：Physical Review Letters
- DOI：N/A
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：热化与强无序相互作用；可作为无序/模式混合对热化影响的背景。

### Shi2021_PRResearch_BandGapEngineering
- 年份：2021
- 作者：Shi, C.; Kottos, T.; Shapiro, B.
- 标题：Controlling optical beam thermalization via band-gap engineering
- 期刊/来源：Physical Review Research
- DOI：10.1103/PhysRevResearch.3.033219
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：能带工程调控热化；可辅助设计时域晶格能谱以获得目标温度区间。

### Efremidis2021_PRA_EntropicProcesses
- 年份：2021
- 作者：Efremidis, N. K.; Christodoulides, D. N.
- 标题：Fundamental entropic processes in the theory of optical thermodynamics
- 期刊/来源：Physical Review A
- DOI：10.1103/PhysRevA.103.043517
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：光热力学第一定律、功、Gibbs-Duhem 类关系和等熵/Joule 类过程的理论背景。

### Wu2020_CommPhys_EntropicChainNetworks
- 年份：2020
- 作者：Wu, F. O. et al.
- 标题：Entropic thermodynamics of nonlinear photonic chain networks
- 期刊/来源：Communications Physics
- DOI：N/A
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：非线性光子链网络中的熵热力学；2019理论向离散链网络的扩展。

### Makris2020_OptLett_WeaklyNonlinearGases
- 年份：2020
- 作者：Makris, K. G. et al.
- 标题：Statistical mechanics of weakly nonlinear optical multimode gases
- 期刊/来源：Optics Letters
- DOI：10.1364/OL.387863
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：弱非线性多模光学气体的统计力学表达；适合用于代码中温度/化学势求解的理论核对。

### Baudin2020_PRL_RJCondensation
- 年份：2020
- 作者：Baudin, K. et al.
- 标题：Classical Rayleigh-Jeans Condensation of Light Waves: Observation and Thermodynamic Characterization
- 期刊/来源：Physical Review Letters
- DOI：10.1103/PhysRevLett.125.244101
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：经典光波 RJ condensation 的实验和热力学表征；帮助区分正温凝聚/负温反转占据。

### Wu2019_NatPhoton_OpticalThermodynamics
- 年份：2019
- 作者：Wu, F. O.; Hassan, A. U.; Christodoulides, D. N.
- 标题：Thermodynamic theory of highly multimoded nonlinear optical systems
- 期刊/来源：Nature Photonics
- DOI：10.1038/s41566-019-0501-8
- 优先级：P0 - 当前正/负温耦合验证与代码实现的核心引用
- 项目用途：本项目理论根基：定义 optical entropy、internal energy U、optical power P、Rayleigh-Jeans 分布、温度 T 与化学势 mu，并讨论正/负温。

### Parto2019_OptLett_TMuConditions
- 年份：2019
- 作者：Parto, M. et al.
- 标题：Thermodynamic conditions governing the optical temperature and chemical potential in nonlinear highly multimoded photonic systems
- 期刊/来源：Optics Letters
- DOI：10.1364/OL.44.003936
- 优先级：P0 - 当前正/负温耦合验证与代码实现的核心引用
- 项目用途：给定能谱、输入 P 和 U 时求解 T 与 mu 的关键文献；适合直接指导 MATLAB 数值求解和正/负温判据。

### Muniz2019_SciRep_SyntheticDimensionCollapse
- 年份：2019
- 作者：Muniz, A. L. M. et al.
- 标题：Collapse on the line - how synthetic dimensions influence nonlinear effects
- 期刊/来源：Scientific Reports
- DOI：10.1038/s41598-019-46060-8
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：合成维度非线性效应背景；与时域 mesh lattice 的实验实现相关。

### Fusaro2019_PRL_DisorderCondensation
- 年份：2019
- 作者：Fusaro, A. et al.
- 标题：Dramatic Acceleration of Wave Condensation Mediated by Disorder in Multimode Fibers
- 期刊/来源：Physical Review Letters
- DOI：10.1103/PhysRevLett.122.123902
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：无序加速波凝聚；用于理解实验平台中无序/模式耦合对热化速度的影响。

### Swendsen2018_RPP_FiniteSystemsThermo
- 年份：2018
- 作者：Swendsen, R. H. et al.
- 标题：Thermodynamics of finite systems: a key issues review
- 期刊/来源：Reports on Progress in Physics
- DOI：N/A
- 优先级：P3 - 基础背景；用于统计力学、负温、有限系统、凝聚等概念来源
- 项目用途：有限系统热力学背景；用于处理有限模数 M、负温和边界效应时的概念支撑。

### Krupa2017_NatPhoton_BeamSelfCleaning
- 年份：2017
- 作者：Krupa, K. et al.
- 标题：Spatial beam self-cleaning in multimode fibres
- 期刊/来源：Nature Photonics
- DOI：N/A
- 优先级：P1 - 强相关支撑文献；用于解释热化、RJ 分布、JT 过程或实验验证
- 项目用途：多模光纤 beam self-cleaning 现象源头之一；2019光热力学理论解释的重要实验背景。

### Picozzi2014_PhysRep_OpticalWaveTurbulence
- 年份：2014
- 作者：Picozzi, A. et al.
- 标题：Optical wave turbulence: Towards a unified nonequilibrium thermodynamic formulation of statistical nonlinear optics
- 期刊/来源：Physics Reports
- DOI：10.1016/j.physrep.2014.03.002
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：光学波湍流综述；用于区分 kinetic/wave turbulence 语言与 equilibrium optical thermodynamics。

### Aschieri2011_PRA_ClassicalWaveCondensation
- 年份：2011
- 作者：Aschieri, P. et al.
- 标题：Condensation and thermalization of classical optical waves in a waveguide
- 期刊/来源：Physical Review A
- DOI：10.1103/PhysRevA.83.033838
- 优先级：P2 - 扩展背景；用于能谱工程、压力、拓扑、波湍流、无序等旁支
- 项目用途：经典光波凝聚/热化早期工作；支撑 RJ condensation 的历史链条。

### Rigol2008_Nature_ThermalizationMechanism
- 年份：2008
- 作者：Rigol, M. et al.
- 标题：Thermalization and its mechanism for generic isolated quantum systems
- 期刊/来源：Nature
- DOI：10.1038/nature06838
- 优先级：P3 - 基础背景；用于统计力学、负温、有限系统、凝聚等概念来源
- 项目用途：孤立系统热化与遍历性背景；作为统计物理类比，不直接进入光学代码。

### Rasmussen2000_PRL_DiscreteNonlinearSystem
- 年份：2000
- 作者：Rasmussen, K. O. et al.
- 标题：Statistical Mechanics of a Discrete Nonlinear System
- 期刊/来源：Physical Review Letters
- DOI：10.1103/PhysRevLett.84.3740
- 优先级：P3 - 基础背景；用于统计力学、负温、有限系统、凝聚等概念来源
- 项目用途：离散非线性系统统计力学背景；与 DNLS/离散光子晶格建模相关。

### Ramsey1956_PR_NegativeTemperature
- 年份：1956
- 作者：Ramsey, N. F.
- 标题：Thermodynamics and Statistical Mechanics at Negative Absolute Temperatures
- 期刊/来源：Physical Review
- DOI：10.1103/PhysRev.103.20
- 优先级：P0 - 当前正/负温耦合验证与代码实现的核心引用
- 项目用途：负绝对温度的经典理论源头；用于解释负温比任意正温更“热”、需有上界能谱。

### Wang_Unknown_NonHermitianAnomalousScaling
- 年份：n.d.
- 作者：Wang, S.
- 标题：Non-Hermitian Anomalous Scaling Engineering
- 期刊/来源：metadata incomplete in screenshot
- DOI：N/A
- 优先级：P4 - 元数据不完整；暂不建议作为正式引用
- 项目用途：截图中缺少年份、期刊与完整作者；正式使用前需要从 EndNote 或原文核查。

## 给 Codex 的引用使用建议
1. 涉及温度 T、化学势 mu、RJ 分布、P/U/M 守恒量和正/负温判据时，优先查 `Wu2019_NatPhoton_OpticalThermodynamics` 与 `Parto2019_OptLett_TMuConditions`。
2. 涉及时域合成 mesh lattice、负温过程、Joule expansion、等熵压缩/膨胀时，优先查 `MarquesMuniz2023_Science_NegativeTempProcesses` 与其 supplementary materials。
3. 涉及当前研究的“正温-负温系统耦合验证”和能量/粒子数共同输运时，优先查 `Lian2024_PRL_CoupledTransport`，再结合 `Baudin2023_PRL_NegativeRJ` 和 `Pourbeyram2022_NatPhys_RJObservation`。
4. 涉及2025光热力学路由、JT-like expansion 或 kinetic/nonlinear Hamiltonian 交换时，优先查 `Dinani2025_NatPhoton_UniversalRouting` 和 `Kirsch2025_NatPhys_JTExpansion`。
5. 若只需要基础统计物理解释负温，优先查 `Ramsey1956_PR_NegativeTemperature`；若需要光纤非线性机制，优先结合 Agrawal 的 Nonlinear Fiber Optics。