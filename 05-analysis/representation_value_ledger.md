# ENSEMBITS / SLAE 表示价值与外部预测检验台账（2027-01-02，rounds 25–55）

本台账把旧发现集稳定结论与 2027-01-02 夜间到日间的预测/增量检验分开记录，防止把探索性线索升级成已验证结论。分级：**Tier1 = 旧发现集多检验后稳定**；**Tier0 = 探索性/单数据集/未外部验证**；**未支持 = 有反向或阴性对照**；**待完成 = 独立数据尚未齐**。

## A. 旧发现集稳定背景（N1–N14，不重写）

1. 三酶 DHFR/RNase A/2pu9（393 residues, ATLAS 100 ns×3）中 E(ENS resid_z) 与 A(SLAE angular resid_z) 中等收敛，扣除常规协变量后仍中等；共享排名方差仅约 7.5–15.2%。
2. 共享信号相当部分由显式 backbone-neighborhood 几何解释；早期 H1 的强形式被下调，只剩 modest residual。
3. C=(E+A)/2 与 D=E−A 近似正交。ENS-only helix 极值对应 replica 间持续不同、replica 内稳定的局部骨架邻域几何，不是螺旋 bulk 柔性整体升高。
4. 连续 latent dispersion 是主要信号；token 不稳定主要是其离散影子。
5. 实际归档 SLAE checkpoint 对 sidechain-only 重原子旋转有巨大响应（ENS 输入 backbone-only 完全不变），证明**容量**；但自然 A 与该 probe 敏感度关系弱，不能把容量当自然使用。
6. 手工径向全原子环境、内部侧链形状、静态 mdCATH BNGD 等代理 mostly conventional mobility/exposure；预测未来 raw 全局柔性增量近零。

## B. 新检验：模型残差/时间形状是否带来超出传统测量的信息

### B1 独立 DHFR seed raw 行为：传统柔性高度重复，但模型特征无稳健外部增量（未支持）

- 第一条独立 DHFR MD seed20271101 完成 100 ns；独立 seed 的 raw per-residue CA RMSF 与旧发现 DHFR raw CA_RMSF 高度排序重复（Spearman **ρ=.938**，n159）；raw χ1 circvar 与旧 χ1 ρ=.629。说明独立动力学样本合理，传统柔性测量稳定。
- 但旧 raw CA RMSF 的预测关系明显非线性：加旧 RMSF² 后 baseline R² 从 .426 升到 **.699**（random10-fold CV .621）。在此基线上，`ens_knn_turnover` ΔR²仅 .013（p=.063），`ens_within_rot_rms` .0026（p=.23），时间形状特征几乎为零；先前线性基线上的“候选增量”大部分是漏掉非线性，已撤回/降级。
- 独立 seed raw χ1 variability（n136 complete）：旧 χ1 baseline R²=.342；E/A/BW/geometry 增量近零（A Δ.001 p=.72；E Δ.0006 p=.69）。仅 `shape_E_sd` 出现 nominal Δ.027 p=.021（负系数、未校正），不稳健。
- 独立 seed raw φ/ψ波动目标也弱；`ens_within_rot_rms` 对 ψ有 nominal Δ.020 p=.030（未校正），φ无；无稳健推广。
- 独立 seed raw CA RMSF 上剩余候选 `ens_trans_rms_A` 增量 Δ.0019 p=.365；own dihedral dispersion 的增量属于普通主链二面角测量。
- **结论：** 独立 seed 证明原始柔性/χ1等级可重复，但 ENS/SLAE 平均残差与时间形状没有证明能在强传统（含非线性 raw RMSF）之上预测另一条轨迹的普通柔性/χ1波动。

### B2 强传统 baseline：SLAE A/C 的“超出传统几何增量”大部分是 raw backbone dihedral dispersion（关键修正）

- 最初 B10 传统套件（RSA、CA/侧链 RMSF、χ1 circvar、DSSP、PCA top10、H-bond proxy、packing；n341）加显式 G 后 A LOPO .105→.323，看似大幅超出传统。
- 分项消融显示增量主要来自 `ens_own_dih_rms`（raw 自身主链 φψ chord dispersion；A β_std≈+.585，去掉后 LOPO −.228），其次 relative-frame translation dispersion；rotation/KNN turnover几乎为零。
- 把 raw own/neighbor backbone dihedral dispersion 纳入传统基线 B12 后：A LOPO .080→**.275**，再加剩余非二面角 G 仅 **+.047**（到 .323）；C .058→.212→+.019（到 .231）。E：B12 .037，加 G 后 −.021（无）；D无。
- **结论：SLAE A/shared C 可解释的几何内容主要是常规 raw 主链 φψ dispersion，加少量相对 frame 平移 dispersion；ENS E/D 在强传统基线上没有正增量。** 之前“大幅超出传统测量”的宣称已撤回。剩余 translation 小增量仅 3 个蛋白 fold、Tier0，且未在独立 seed raw flexibility 上体现（Δ.0019 p=.365）。

### B3 侧链化学与其他新颖代理（未支持）

- χ2/χ3 circvar、rotamer occupancy entropy、χ1 occupancy entropy 加入强 B15 后，对 SLAE A residual 联合 p=.269，LOPO .323→.318 无增量；χ2/χ3不是自然 A residual 的解释。仅 χ1 occupancy entropy nominal β .324 p=.026，不稳健。
- 标准化乘积 proxy（backbone dihedral dispersion × χ1/sidechain RMSF/RSA）对 E/A/C/D 交互联合 p=.145–.707，LOPO 全降；粗代理不支持耦合解释（不等于真实动态耦合不存在）。
- raw χ1 rotamer transition rate（log1p transitions/ns，n341）预测：强传统动态 baseline R²=.544，LOPO=.461；E/A/BW ΔR² .0009–.0072均不显著；时间形状仅小 nominal 负系数，无稳健 LOPO 增量。rare-event χ1 target 未支持模型增量。
- 真实时间分辨 raw backbone→χ1 耦合目标（详见 B4）也未被模型特征增量解释。

### B4 真实原始时间分辨耦合目标存在，但模型未测到超出传统的贡献（Tier0 原始目标阳性；模型增量未支持）

- 新计算：3 酶 P100 原始 φ/ψ → χ1，对每残基/每 replica 用 Ridge 在5个连续时间块外预测 `[sin/cos χ1]`；得分取 OOS R²≥0 三 replica 平均，n336。初版帧索引缩放 bug 已修正并重跑（旧结果作废）。
- 原始耦合有真实异质信号：均值 .045，80/336 >.05，24/336 >.2；top 位点跨 replica 一致（DHFR7 .488、DHFR54 .477、2pu9_85 .407）。
- 对模型特征：传统边际基线（χ1 circvar/occupancy entropy、CA/侧链 RMSF、RSA、own/nb φψ dispersion）R²=.260，LOPO=.205。加 E：Δ.016 p=.065，LOPO .209；A：Δ.011 p=.184，LOPO .205；BW：Δ.012 p=.179，LOPO .188（下降）；时间形状 only `shape_A_lag1_autocorr` nominal Δ.019 p=.021，LOPO .207（+.002），不稳健。
- 结论：raw backbone→sidechain temporal predictability 是真实的动态行为；当前 ENS/SLAE residual/时间形状没有证明测量到超出传统边际统计的耦合贡献。Tier0 discovery，仅3蛋白。

## C. DHFR 时间波冻结验证状态（待完成）

- 发现集探索性：SLAE A 区域时间波与 raw 局部柔性/global drift 强相关（Cterm A–raw CA RMSF +.93、Rg+.94；Met20 A–raw CA RMSF+.59）；ENS E 波不同（Met20 E 与 raw CA RMSF−.47、Rg−.64、contacts负），提示 E residual wave 不是 raw mobility 复刻；仍 discovery-only n17重叠窗口。
- 独立 MD：seed20271101 完成100 ns，热力学健康；seed20271102已于2027-01-02 14:55:58完成并验证（status ok，1000帧，T300.337±1.932K，density1.039009±.002747，无NaN/持续漂移）；第三条 seed20271103于14:55:36启动。**单条不做模型波/BW评分。至少完整三条才首次形成可分析 cohort；正式符号置换/Holm还需更多独立 cohort/条件。**
- 第一条 raw 表型：Cterm CA RMSF .728 vs discovery均值1.321Å；Met20–Cterm mean contact decreases5.57→4.55Å vs discovery increases4.82→7.88Å。单条 raw 描述性，不能确认/否定冻结模型波。
- 冻结 validator 已完成实现修复与单测（torsion atom→residue mapping/terminal NaN、χ1 per-residue aggregation、P100 Kabsch alignment RMSF artifact 13.5→.803Å；signflip/Holm单测；frozen rules未动）；正式评分等待 eligible completed cohorts。

## D. 当前可支持/不可支持的对外主张

**可以稳健说：**
- 旧发现集 ENS/SLAE residuals 中等共享，token instability 是连续 latent影子；ENS helix tail反映 replica-persistent局部骨架几何；真实 SLAE checkpoint有sidechain-only容量。
- 独立 seed raw flexibility/χ1等级高度可重复（raw传统测量本身稳健）。
- SLAE A/shared C 的几何可解释部分主要是 raw backbone φψ dispersion +少量 relative-frame translation；ENS E/D未被强传统套件解释。
- raw backbone→χ1 temporal coupling存在真实异质信号。

**不能说/已降级：**
- “ENS/SLAE residual 大幅携带超越传统测量的几何信息”：修正后仅 A/C小幅 translation 增量（Tier0, 3 folds）。
- “模型 residual/时间形状能稳健预测独立 seed 的 raw flexibility/χ1/φψ/rotamer transitions/coupling 超出传统测量”：目前全部未支持或 nominal不稳健。
- “raw φψ dispersion 是模型特异新发现”：它是传统 backbone 二面角测量，已纳入强基线。

**待完成才可能改变结论：**
- 完整独立三复本 cohort 的冻结区域时间波是否复现，以及是否对应 raw regional events beyond drift；这是目前唯一尚未拿到独立检验的核心正面候选。

## E. 下一步决策

1. 等 seed20271102 完成、后续 seeds 到齐；只有 eligible triple/cohort 才运行冻结 validator；不把单条/两条当确认。
2. 若独立 cohort 复现区域时间波并显示超出 raw drift/mobility 的区域事件信息，再推进时间波预测/机制候选；若不复现，按冻结降级规则停止该线，不继续包装。
3. “超出传统测量”的新分析必须用强 baseline（含 raw backbone φψ dispersion、occupancy/mobility/RSA/contacts/collective PCA）；优先外部实验/功能标签或独立轨迹真实 rare-event/定向化学目标，不再用缺失关键传统项的不完整 baseline 或手工径向代理。
4. 当前未找到可靠的模型衍生外部增量预测器；不用 77 个候选特征做探索性 p-hacking。负面结果本身可写入诚实的表示层/测量价值论文。


## F. 非正式探索：仅两条完成 seed 的 ENS latent BW_z /残差波初看（2027-01-02 17:27，用户明确要求 mid-run 查看）

**这不是冻结验证/确认。** 仅 seed20271101/20271102 两条100ns完成轨迹；第三条在约14ns且未评分。由于冻结定义需要三条，本计算是两运行适配：B 为唯一的跨运行对 d(R1,R2)（不是冻结三对均值），W 为每条运行内 split-half 不稳定性的两条均值；同一17窗口、冻结区域/模板/contrast仅作描述性对照。`run_frozen_dhfr_validation.py` 仍拒绝任何非完整triple，本结果放在独立目录 `dhfr_validation/exploratory_two_seed_results/`，不得写入/冒充正式结果。

- 利用这次运行同时发现并修复了两个正式 validator 潜在实现 bug（冻结规则未动）：(a) `load_run` 之前只保存对齐CA用于全局RMSF，但返回的 `coords` 仍是 raw unaligned，`cohort_encode` 窗口RMSF会重演13.5Å全局漂移假象；现在同一 Kabsch 刚体变换应用于 N/CA/C 全部 backbone 三段并返回对齐 coords（float32），ENS descriptors SE(3)-invariant不受影响；(b) φ/ψ divergence 之前在整个1000帧上只算一次、同一数值填入所有17窗口，导致物理相关性无效；现按每窗口匹配P100 DCD帧 `pidx[idx]` 计算，区域均值随窗口变化（Met20 φ .026–.071等）。两运行计算成功运行是这些路径的集成 smoke test。
- 探索性结果（`two_run_exploratory_summary.json`）：
  - **FG_core 119–123**：残差 z 早期负（w1–6约−1.1~−0.4）→ w7转正→ w9–13峰值+2.0~+2.4 →末回落；与发现模板 Spearman **+.860**（Pearson+.770），冻结定义contrast **+2.044**（发现值+2.272），方向一致、量级接近。raw BW 也 w9–13升高。
  - **Met20_end 22–26**：残差z呈多峰振荡，早期w2–4高+1.7~1.9，w5–7下降，w8–11再高，w13–14低，w16–17又升高；与模板Spearman仅 **+.110**，冻结contrast **−.500**（发现+1.677），方向不符（缺少中段单峰且后期不降）。
  - **Cterm 142–150**：残差z幅度小、无持续升高（约−.44~+.73），Spearman **−.326**，contrast **−.048**（发现+1.383），不符。
- 初步解读（极谨慎）：两条独立新轨迹的 ENS latent 波里，**FG_core 的早期低→中后期高再回落模式已初步像发现模板**；但 Met20_end 和 Cterm 不像，尤其 Met20 的发现模板“中段峰、后期降”未复现。两运行 B定义不同、样本只有2、且第三未完成；可能第三运行或正式三对 B修正后变化。只能作为“值得继续等第三条”的 interim 信号，不能宣称冻结预测已复现/确认，也不能用两运行 signflip（n=1 cohort无意义）。

