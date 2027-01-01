# protein-ensemble-mechanisms — 文献（S2，快地图）

> 检索日期：2027-01-01（Asia/Shanghai）。目的不是写综述，而是回答：SLAE/ENSEMBITS 已被用来做什么、蛋白动态/别构领域已经知道什么、我们的“找新信号”在哪里可能还有空间。检索为 bounded quick map，不是系统综述；未做 PRISMA 式穷尽。

## 检索记录（日期 / 来源 / 检索式 / 命中与留下）

| 日期 | 来源 | 检索式 | 命中 | 留下 |
|---|---|---|---:|---:|
| 2027-01-01 | paper_search 默认索引（本次返回 arXiv、Crossref、OpenAlex、Europe PMC；Semantic Scholar 限流未答） | `SLAE protein residue microenvironment all-atom language autoencoder` | 10 | 1（SLAE；其余多为 all-atom 表示/结构重构，不直接用） |
| 2027-01-01 | 同上 | `ENSEMBITS protein conformational ensemble tokenizer residues` | 9 | 1（ENSEMBITS） |
| 2027-01-01 | 同上 | `side-chain dynamics decoupled backbone dynamics protein allostery methyl relaxation conformational substates` | 8 | 3（Boehr 2013、Halder 2020、Ruvinsky 2011） |
| 2027-01-01 | 同上 | `protein ensemble local conformational dynamics cryptic pockets allosteric hotspots machine learning representation` | 8 | 3（Nussinov & Jang 2026、Cruz 2022、Meller 2023） |
| 2027-01-01 | paper_citations，ENSEMBITS 的被引 | `arXiv:2605.13789` citations | 5 | 0（未见直接用 ENSEMBITS token 做残基级隐藏动态信号发现的工作；有 RNA、PPI 预测、EASE 等） |
| 2027-01-01 | paper_citations，SLAE 的被引 | `10.1101/2025.10.03.680398` citations | 8 | 0（被引多为蛋白工程、稳定性/NMR 化学位移、生成模型物理基础；未见与 ENSEMBITS 联用做信号发现） |

- Zotero 复检（2027-01-01，用户开启本地 API 后）：`zotero_search` 以 `ENSEMBITS`、`SLAE`、`allostery`、`protein dynamics` 及组合词检索均无命中；`zotero_search` 无查询列出 0 条，`zotero_browse(libraries)` 仅返回 `My Library`（user）。本机用户库当前为空，未提供额外文献或笔记；不代表其他库或在线资源中没有相关文献。
- 检索边界：只说明在上述查询和返回条目中未见到直接先例，不能证明“全世界没人做过”。
- 阅读深度：SLAE 与 ENSEMBITS 读了 open-access 全文的相关方法/结果/局限章节；其余为摘要或摘要+Semantic Scholar 总结，未精读全文，下表只据这些内容陈述。

## A. 方法要借用的

| 文献 | DOI/PMID | 借用什么 | 关键参数 / 注意点 |
|---|---|---|---|
| Chen 等，*SLAE: Strictly Local All-atom Environment for Protein Representation*，bioRxiv 2025；[全文 PMC12632552](https://pmc.ncbi.nlm.nih.gov/articles/PMC12632552/) | [10.1101/2025.10.03.680398](https://doi.org/10.1101/2025.10.03.680398)；PMID 41278779 | 用预训练 all-atom 编码器的 128 维残基嵌入，把每条轨迹逐帧编码成残基级环境读数；其 latent 对环境/接触变化敏感、可做构象间插值，适合做集合内塑性测量 | 编码器只用原子类型与局部几何；预训练目标含全原子坐标重构、序列恢复、能量回归。公开 base 与 PDB-finetuned checkpoint；本课题沿用 sibling 项目已验证的 base `autoencoder.ckpt`、半径 8 Å。论文报告 mdCATH 上 latent 位移与接触/SASA 变化相关（R²≈0.55，摘要/正文所述），所以它是环境敏感读数，不是机制量本身 |
| Shi & Oliver，*ENSEMBITS: an alphabet of protein conformational ensembles*，arXiv 2026；[全文](https://arxiv.org/html/2605.13789) | [arXiv:2605.13789](https://arxiv.org/abs/2605.13789) | 用其报告模型把一个残基在 P 个构象里的主链环境压成层次化离散 token；L0 作为主读数，RVQ L1/L2 只作敏感性检查 | 256 维 ESM3 风格局部主链描述符（每帧 K=16 最近邻相对帧+φ/ψ），排列不变 set encoder，RVQ 码本 [2048,128,128]；报告 checkpoint 训练于 BioEmu-CATH+MISATO。无需时间顺序；论文明确动力学/kinetic 信息超出 token 范围，token 质量受训练集合覆盖限制。单帧蒸馏 token 便于从静态结构得到动态倾向，但本课题用真实多帧集合，不用单帧替代动力学 |

## B. 结论要对比的

| 文献 | DOI/PMID | 他们发现什么（只据所读） | 与我们的关系 | 局限 / 我们要做的区分 |
|---|---|---|---|---|
| Nussinov & Jang，*The Allosteric Revolution: From Static Structures to Conformational Ensembles and Next-Generation Therapeutics*，J Mol Biol 2026，综述 | [10.1016/j.jmb.2026.169985](https://doi.org/10.1016/j.jmb.2026.169985)；PMID 42580397 | 综述从经典别构模型到“蛋白是动态互变构象集合”的概念演进，以及别构药物发现意义 | “集合里有功能信息”已是领域共识；因此我们的价值不能是重复这句话，只能落到具体残基、具体可复验信号、具体可检验机制入口 | 综述非原始数据；本课题只读摘要。不能把综述观点当作我们信号的证据 |
| Boehr 等，*A Distal Mutation Perturbs Dynamic Amino Acid Networks in Dihydrofolate Reductase*，Biochemistry 2013 | [10.1021/bi400563c](https://doi.org/10.1021/bi400563c)；PMID 23758161；PMC3838469 | 大肠杆菌 DHFR 远端 G121V 使氢负离子转移速率最多降约 200 倍；NMR 弛豫显示 FG loop 与 Met20 loop 的 ps–ns 动力学耦合改变，甲基序参数变化提示动态扰动可传播 >25 Å；但在所试复合物中未见更高能 closed 态采样 | 证明“远端动态网络影响功能”有实验根据，且给出了 NMR 序参数这一外部验证语言。我们的复本分歧 token 若在 DHFR 类蛋白上出现，必须与这种已知动态网络区分，不能把动态别构本身当新机制 | 单一突变/单一酶；文中的 closed 态未观察到是重要限定，不能把 G121V 简化为“变构开关”；我们只读摘要+总结，未读全文 |
| Halder 等，*Surveying the side-chain network approach to protein structure and dynamics: the SARS-CoV-2 spike protein as an illustrative case*，Front Mol Biosci 2020，综述 | [arXiv:2009.04438](https://arxiv.org/abs/2009.04438)；[10.3389/fmolb.2020.596945](https://doi.org/10.3389/fmolb.2020.596945)；PMID 33392257 | 综述并示范 side-chain interaction network；在 spike closed→partially open 中，主链层面变化很小，但侧链网络显示全局结构重定向及与功能相关的战略位置差异 | 支持“只看主链会漏信息”的动机，但同时也说明侧链网络/骨架静而侧链变并非我们首提。S-A 必须证明 SLAE 残差超出已知侧链网络/旋转异构化指标才有增量 | 综述+单例示范；其网络基于接触/连通性而非预训练嵌入；我们只读摘要 |
| Ruvinsky 等，*Side-chain conformational changes upon protein-protein association*，J Mol Biol 2011（arXiv 2010） | [10.1016/j.jmb.2011.02.030](https://doi.org/10.1016/j.jmb.2011.02.030)；[arXiv:1010.2975](https://arxiv.org/abs/1010.2975)；PMID 21354429 | 大规模分析结合前后的侧链构象变化：短侧链（1–2 个二面角）多局部调整，长侧链（≥3 个二面角）常发生较大构象转变；变化多在离主链最远的二面角；不同残基疏水/极性强弱有差异 | 直接提醒 S-A 的残基类型/侧链长度/二面角自由度可能是主要混杂；我们看到残差多为表面极性/带电残基，必须加侧链长度/类型/χ 自由度对照 | 比较 unbound/bound 晶体结构，不是天然溶液集合；不能直接推断本课题轨迹中的涨落；只读摘要 |
| Cruz 等，*A cryptic pocket in Ebola VP35 allosterically controls RNA binding*，Nat Commun 2022 | [10.1038/s41467-022-29927-9](https://doi.org/10.1038/s41467-022-29927-9)；PMID 35477718；PMC9046395 | 对 Ebola VP35 IID 用自适应采样+机器学习预测隐藏口袋与 dsRNA 结合界面别构耦合；硫醇标记实验支持口袋存在，突变别构网络与共价修饰实验支持功能模型 | 是“隐藏动态位点→机制”的成功范式：计算信号必须配合独立实验/功能扰动才成为机制。我们的 rDET/S-A 目前只有表示层统计，机制表述要保守 | 特定病毒蛋白；需要实验；我们只读摘要，未核对实验细节 |
| Meller 等，*Predicting locations of cryptic pockets from single protein structures using the PocketMiner graph neural network*，Nat Commun 2023 | [10.1038/s41467-023-36699-3](https://doi.org/10.1038/s41467-023-36699-3)；PMID 36859488；PMC9977097 | 用 MD 训练的图网络从静态结构预测可能开合的口袋；在 39 个实验确认隐藏口袋的数据上 ROC-AUC≈0.87，并预测人类蛋白质组中超过一半看似无口袋蛋白可能有隐藏口袋 | 说明静态结构已含动态倾向，且“隐藏功能位点预测”竞争激烈。rDET/S-A 若只标出已知柔性/口袋位点，增量有限；必须证明超出 RMSF、静态结构、PocketMiner 类静态倾向的独立信息 | 预测的是 cryptic pocket 位置，不等同于我们的残基动态亚态/化学塑性；训练依赖模拟；只读摘要 |

## C. 结论要反驳的

**目前没有要反驳的具体论文。** 这是发现型课题，不预设对立结论；上面文献提供的是背景、可用方法和必须排除的解释。

- 我们不反驳“构象集合编码别构/功能信息”；相反以它为前提。
- 我们不把 ENSEMBITS 的复本间 token 分歧说成推翻其“token 编码集合多样性”：论文自己的局限就写明动力学/kinetic 信息不在范围内、token 受训练覆盖限制；本预实验观察与这些限定一致。
- 我们也不反驳 PocketMiner/侧链网络的价值；只是问 SLAE×ENSEMBITS 是否提供不同读数和机制入口。

## D. 我的问题与最近 3 篇的差别（三句话）

1. **相对 SLAE、ENSEMBITS 两篇方法论文：** 它们主要证明表示能重构/预测或用于下游任务；我们把两者放到同一批天然轨迹上当两种传感器，找常规主链/侧链指标解释不了的残基级异常读数，而不是再提出一个 tokenizer 或预测器。
2. **相对 Nussinov、Boehr、Halder、Cruz 所代表的动态别构/侧链网络传统：** “集合动力学有功能意义、主链静而侧链可变、远端动态网络影响催化”都已建立；我们可能的增量是一个工具原生的操作信号——复本内稳定却复本间分歧的 ENSEMBITS L0 词元（rDET），以及它是否超出已知柔性/动态网络并标出新候选位点，目前尚未证明。
3. **相对 PocketMiner 等隐藏位点预测：** 它们从静态结构学动态倾向；我们问的是天然集合上的表示层读数能否暴露另一类残基性质（局部构象分布复本偏移、SLAE 残基环境残差塑性），只有证明功能富集且优于这些静态/柔性基线才值得谈新机制。

## 精读笔记

- 本轮未另建 `notes/`；SLAE、ENSEMBITS 的要点已并入 A 表。其余仅摘要级证据，不冒充全文精读。
- 下一轮 S3 若冻结信号定义，需补查：复本间/条件间 token 稳健性、侧链网络/别构热点预测、残基嵌入的可解释性对照；并尝试读取 Boehr 2013 的 PMC 全文核对实验细节。
