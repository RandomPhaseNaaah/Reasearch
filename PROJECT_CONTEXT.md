# 光学热力学项目上下文

本文件是给 Codex 和项目维护者的上下文入口。更完整的前期材料保存在
`docs/context/`。

## 当前资料

- `docs/context/光学热力学项目_参考文献索引_Codex.md`
  - 光学热力学项目参考文献地图。
  - 包含 `citation_key`、优先级 `P0` 至 `P4`、核心文献用途，以及写作和代码注释时应核查的 DOI/元数据。
- `docs/context/光学正负温耦合验证项目_Codex上下文说明.pdf`
  - 前期正温/负温耦合验证项目说明原始 PDF。
  - 版式、分页、图表和视觉内容以该文件为准。
- `docs/context/光学正负温耦合验证项目_Codex上下文说明_提取文本.md`
  - 从上述 PDF 提取出的 UTF-8 Markdown 文本。
  - 供 Codex 和全文搜索快速读取项目背景；如与 PDF 视觉内容不一致，以 PDF 为准。
- `docs/references/textbooks/Pathria_Beale_Statistical_Mechanics.pdf`
  - Pathria 和 Beale 的统计力学教材，用作负温度、配分函数、熵、热力学势、系综和有限谱系统等基础理论参考。
- `docs/references/textbooks/Agrawal_Nonlinear_Fiber_Optics_5th.pdf`
  - Agrawal 的非线性光纤教材，用作 Kerr 非线性、四波混频、非线性薛定谔方程、色散和光纤传播模型等基础参考。

## 使用约定

- 新聊天开始处理本项目时，优先阅读本文件，再按任务需要读取 `docs/context/` 中的具体资料。
- 引用文献时优先使用参考文献索引中的 `citation_key`，正式论文或报告提交前仍需用出版社页面、BibTeX 或 EndNote 核对元数据。
- 涉及正温/负温耦合、Rayleigh-Jeans 分布、温度/化学势求解、时域晶格建模和模式热化时，优先查阅 `P0` 文献和 PDF 提取文本。
- 涉及基础概念推导时，优先查阅 `docs/references/textbooks/` 中的教材 PDF；不要把整本教材内容提取或复制到代码仓库文本文件中。
