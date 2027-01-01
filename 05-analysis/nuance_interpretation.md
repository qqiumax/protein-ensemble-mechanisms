# 旧数据 nuance 解读图（nuance interpretation map）

Date: 2027-01-01（用户转向后；goal round 8）. 范围：**只解读已修正 canonical 旧数据与既有统计**，不开新试验、不下载外部数据、不为凑阳性再切新亚组。所有数字来自 `REPORT.md`、`CONCISE_REPORT.md`、`results/slae_panel/*_summary.json/.md` 与 `research_directions_agree_disagree.md`；superseded 数值不复引。Tier 1 是本项目自定义的“测量层候选”，不是机制或独立实验证明；Tier 2/机制尚未达到。

## 0. 一句话总览

现有数据最稳妥的产出不是“发现了机制”，而是三件分层的东西：**(i) 一个中等强度、跨三酶的测量层共享连续残差**；**(ii) 一个清晰的结构—表示层对照——ENSEMBITS 连续 latent 的极端偏 helix/骨架几何，SLAE 角向塑性的极端偏 coil/暴露极性侧链环境，且连续 latent 残差不等于离散 token 翻转**；**(iii) 一批被对照解释为常规结构/柔性/组成效应或被撤回的“机制候选”**。因此可辩护的主线应向“测量信号及其表示/结构来源”收窄，而不是继续把 ENS-only/SLAE-only 当独立疾病样表型挖机制。

## 1. Nuance ledger（先看这张表）

| # | Nuance | 证据强度 / Tier | 最可能的意义 | 主要替代解释 | 旧数据能否判定 |
|---|---|---|---|---|---|
| N1 | Agreement 共享连续残差跨三酶为正，但仅中等且 token 耦合按蛋白不同 | Tier 1 测量层候选；物理意义 Tier 0 | 两独立预训练表示对同一轨迹的局部集合异质性有部分共同读数 | 同一轨迹共同驱动；同编码器 token 边界；RNA/2pu9 部分 token 不稳定 | 能确认“正相关、过 token 调整仍正”；不能定物理来源 |
| N2 | ENS-only 强 helix-rich；SLAE-only/both-high coil-rich | Tier 0 描述性，统计很干净（OR5.07 p=.0012） | ENS 连续 latent 极端富集于螺旋骨架集合几何；SLAE 富集于卷曲/暴露极性侧链环境——两种表示的模态差异 | 编码器对螺旋骨架的结构偏置/训练分布；阈值尾部选择；回归残差化定义 | 能确认结构组成差异且非全局残差偏置；不能分“真实模态互补 vs 编码器偏置” |
| N3 | 螺旋整体 token 更不稳定，但 helical ENS-only 高连续残差却是 token-stable 点估计；token–残差耦合两模型通用 | Tier 0 描述性；部分 CI 跨 0 | 有用信号在 pre-quantization 连续 latent，而非离散 token flipping；token 边界耦合对两模型都普遍存在 | token 指标噪声/蛋白依赖；n=12 不精确；ENS-only 定义本身按连续残差选；both-high 两 token 指标矛盾 | 能确认“不是简单 token 翻转”；不能证明残差纯物理或排除量化边界 |
| N4 | 三个蛋白的 regime 与 token 耦合异质 | Tier 0；DHFR 时间波为待验证 lead | “三酶复现”更像同一测量层的可重复性，而非同一机制的三个实例；DHFR 可能是相对干净的局部骨架动态，RNase 混入全局松弛，2pu9 混入缺辅因子伪影 | 三者可能都是真实但不同的动力学；RNase 全局漂移也可能有物理意义；n=3 无法定义普遍性 | 能确认异质性存在；不能仅凭旧数据决定各自物理/功能解释 |
| N5 | 时间分歧大、区域依赖；探索性 DHFR lag 是 ENS→SLAE 而非普适 SLAE-first | Tier 0 描述性、假设生成 | 若真实，耦合是双向/区域/时间依赖，而非单向“化学环境先动”因果链 | 重叠窗/20ns平滑/5ns步长估计噪声；同三条发现轨迹；per-residue 事后选择；多重比较 | 非重叠敏感性保留定性现象，排除“纯重叠伪影”；不能建立先后/因果，需独立轨迹 |
| N6 | 选择性组的原始“新表型”大多被常规结构/组成/迁移率解释 | 对照分析为 Tier 0；结论较稳的阴性/降级 | ENS-only/SLAE-only 很大程度是结构空间的阈值尾部，而非两个独立新物理类别 | 残余弱信号可能需前瞻匹配/扰动；带电富集可能是真实化学塑性基础也可能偶然（未校正） | 能排除多数强主张；不能证明完全没有弱增量，需前瞻设计 |
| N7 | 已撤回/否决的线索（rDET 主信号、χ1 宽度、rotamer 转换率、DSSP 切换、极性网络/packing、ENS-only 骨架 H-bond 独立签名等） | 明确 withdrawn/not supported | 帮助界定解释边界，不得换名复活 | — | 已有修正数据/对照已否定其强表述 |
| N8 | 连续 C=(E+A)/2 与 D=E−A 近似正交且方差不同；C 部分被 ENS 离散 token 不稳定解释，D 基本不被 token/常规结构解释；连续 C/D 与二级结构线性无关 | Tier 0 描述性/解释性（已修正旧数据复核，round9） | 共享轴 C 部分混入通用的 ENSEMBITS token/量化边界效应；分歧轴 D 才是相对 token-independent 的模型特异信息；四组是连续轴的尾部象限 | token 指标与 residual 同编码器、方向难分因果；D 的剩余可能只是噪声/表示特异结构敏感；单 checkpoint 无法拆分 | 能确认连续轴上 C 比 D 更 token-coupled、D 分辨率低但非 token-driven；不能证明 D 是真实物理信息 |
| N9 | N8 refine：离散 token 不稳定本身与 raw 连续 ENSEMBITS latent divergence BW_z 强相关；控制 BW_z 后 token block 对 E/A/C/D 只加 ~2–4% in-sample R²，LOPO 对 A/C 无增益，残余 token 增量仅 RNase/2pu9 的 SLAE/共享残差小量 | Tier 0 解释性（round10 旧数据复核） | token 指标主要是同一连续 latent dispersion 的离散影子/读数，不是独立于连续信号的大块量化污染；C–SLAE 共享更可能反映 SLAE 也部分跟踪 ENS 连续 latent 异质性 | 同编码器、E 由 BW_z 构造，重叠非独立物理验证；残余 RNase/2pu9 token 增量可能是真 tokenization 敏感或同编码器噪声 | 能确认 token 耦合主要随连续 BW_z；不能证明连续 BW_z 是纯物理，也不能定残余 token 成分因果 |
| N10 | 现有全部 raw 描述符（暴露/骨架-侧链迁移率/DSSP/集体 Cα 模/骨架 H-bond/polar/packing 接触/χ1–χ3）对 D 的解释都很弱；对 D 的最大单变量 |ρ|≈.17，核心 raw block in-sample R² .054、LOPO −.082；C 的核心 raw block R² .114、LOPO +.042 小正 | D 不是任何已测常规结构/迁移率/接触轴；更像表示特异敏感/噪声或尚未测到的物理模态；C 有弱 raw 迁移/暴露成分但远小于 BW_z/token | D 的真实物理模态可能未被这些一维代理捕捉；残差化/同编码器差异；扩展扭转 n98 in-sample高但LOPO强负=过拟合 | 能确认 D 不被现有 raw descriptors 强解释；不能判 D 是噪声还是未测物理量；不应继续在这些 393 残基上堆特征组合 |
| N11 | 重建 ENSEMBITS 字面输入描述符：raw BW_z 主要随 replica 间相对 backbone frame 旋转/平移/邻居二面角分离（ρ .887/.863/.802）；在螺旋内 E 随 replica 间分离（ρ .586/.587/.509）远强于 replica 内波动（.007/.125）；ENS-only 螺旋残基 between-replica 几何显著更高而 within-replica rotation/translation 与其它螺旋无差；A/C 也被同一显式 ENS 输入几何预测，D 不被预测 | Tier 0 解释性（round16 旧骨架重建，n393 in-sample） | ENSEMBITS 的 helix-selective 信号主要是“各 replica 采用不同但内部持续的局部螺旋骨架邻域几何”（persistent between-replica geometry），而非螺旋整体更柔；C/A 共享至少部分对应显式 ENS 骨架邻域几何，可能反映真实共享构象几何成分 | 三 replica 同起点/同力场，persistent replica 差异可能是采样/力场 replica drift，不能当功能 substate；RNase 大 between 比值含全局松弛替代；ENS 输入是自身体系，高相关部分由 BW_z 定义/自编码，非独立物理验证；D 仍不解释 | 能确认 ENS 的 helix 尾部锚定在字面输入几何且为 between-replica 结构；不能判功能、因果、机制，需独立轨迹/力场复现 |
| N12 | 近似 SLAE 输入的全原子外环境径向指纹（8Å、元素分辨 C/N/O/S、邻居残基集合）相对总 dispersion 主要随常规迁移率/暴露（与 CA RMSF .885、sidechain RMSF .829、RSA .826），与 A 仅 +.179；SLAE-only 非独特环境极端，coil 暴露极性 A–env 相关弱且非特异。但 replica-persistent all-atom 环境 between/within 比随 raw BW_z +.751、E +.523、C +.457、A +.234；coil 内 A–env_bw_ratio +.367（三酶均正但中等）。增量模型中 env block 对 A LOPO −.004→+.072，但显式 ENS 几何 block +.249 更强且合并后未再提升（+.206）；D/E 的 env block 均不泛化 | Tier 0 解释性（round17 旧轨迹近似，n393/模型n377） | 没有发现独立、特异的 SLAE-only 暴露极性化学环境轴；粗略环境相对波动 mostly 常规 mobility/exposure。存在共享的 replica-persistent all-atom 环境差异（与 ENS raw/共享一致），及 coil 内轻微 generic 环境关联。SLAE A 的稳健显式几何相关主要仍是 ENS 邻域 own-dihedral/translation | 径向指纹丢失方向/角度/自身侧链内部形状，不等于真实 SLAE embedding；可能漏掉 rotamer/directional化学环境；coil SLAE-only n11 underpowered；同轨迹非独立数据；| 是否定“简单元素径向环境总量解释 SLAE-only 尾”的强版本；不能否定 SLAE 对方向性/自身侧链几何敏感，需内部侧链形状/扰动探针再查 |
| N13 | 自身重侧链在 N/CA/C 局部骨架 frame 内的 local-coordinate dispersion 与 raw sidechain RMSF .840（相对量 .886）/χ1 circvar .625–.757，与 A 仅 .175–.196；纯残基内侧链重原子 pair-distance dispersion 与 A ≈0（+.009 n341）。SLAE-only local RMS .834Å/rel .447/pairdist .103 高于 other .636/.378/.076，但 both-high .862/.528/.074 至少同等高。SLAE-only 内 A–local between/within ratio +.591（n19；SLAE-only coil n11+.503）小样本非特异；三酶 local RMS–A 弱/不一致。增量模型 A B LOPO−.004→+S+.047→+G+.249→G+S+.239（无超G增益）；C G+S+.221略高G+.199；D不泛化 | Tier 0 解释性（round18旧轨迹内部形状近似，n393/模型n377） | 自身侧链内部/方向性 local-coordinate 波动也 largely常规 side-chain mobility；没有独立特异的 SLAE-only 内部侧链形状解释。SLAE-only/两者高组都有较高侧链局部波动但非独特；A 的稳健可解释部分仍主要是 ENS 显式邻域几何，A剩余未由这些手制代理解释 | 局部坐标 dispersion 也不是 SLAE 学习 embedding/完整方向性能量图；组内相关小样本 posthoc；粗代理可能漏掉精确 learned sensitivity；共线条件系数不可因果；| 与 N12 一起否定“简单 radial+internal手工几何总量解释 SLAE-only 尾”的强版本；不能否定真实 SLAE 对侧链方向/能量敏感；继续堆手制特征边际低，需扰动探针或独立数据 |
| N14 | **Backbone-geometry-mediated convergence + SLAE capacity probe.** Raw E–A Pearson .365/Spearman .339. Explicit ENS G (+protein FE) predicts A R².176,E .091; residual orthogonal E–A Pearson .288/Spearman .239 (per-protein .209/.321/.38). With conventional B+G n377 residual Pearson .21/Spearman .157 vs raw .355/.333; shared linear r² drops .126→.044 (~65% removed; in-sample removal upper bound). Actual archived SLAE rotamer probe (+120° around CA-CB for heavy beyondCB; N/CA/C/O/CB fixed; rotatable321/393): median embedding ΔL2 4.16, relative .289, cosine .962 vs repeat noise3.8e-6; nonrotated GLY/ALA/PRO neighbor shift median3.26/rel.175. Capacity to sense sidechain-only geometry confirmed; ENS input unchanged by backbone-only definition. Probe sensitivity higher rotatable helix4.638/.3355 & strand4.519/.2816 than coil3.562/.2623; buried5.133/.3057 vs exposed3.463/.2673; SLAE_only3.806/.287 not elevated vs other4.191/.289; OLS adjusted coil β−1.29 p.017, exposed−1.62 p.037. Natural A vs probe delta ρ+.014/relative+.146 (rotatable321); A_perp_G relative+.159 weak; natural residual not simply sidechain-rotamer sensitivity magnitude | Tier0 explanatory old-data decomposition + synthetic encoder intervention (round19); LOPO only3 protein folds preliminary, not definitive generalization | H1 supported: substantial part of E–A convergence is shared sensitivity to explicit local backbone-neighborhood geometry, not two independent discoveries. Yet not all: modest positive E–A residual remains after B+G, and archived SLAE demonstrably senses sidechain-only changes invisible to ENS, so capacity for beyond-backbone info exists. Natural SLAE residual beyond G does not track coarse internal/env proxies nor probe sensitivity magnitude | Residual E–A after G may reflect nonlinear backbone info not captured by five G scalars, token/common-encoder structure, or other shared factors; probe simultaneous all-residue +120° nonphysical steric perturbation, large neighbor effects, measures encoder sensitivity capacity not natural dynamics/energy; 3 protein folds LOPO weak; SLAE latent noise vs real chemical info unresolved | Identifies precise next central question: what does SLAE detect beyond backbone geometry already available to ENS? Need single-residue/local pre-specified perturbations or richer directional/electrostatic chemistry and out-of-sample protein/held-out validation of A orthogonal to G/B; do not claim two independent hidden-biology signals |

---

## N1. Agreement：中等共享信号 + 蛋白依赖的 token 耦合

**Observation（修正 canonical）**
- 全轨迹 SLAE 角向残差 vs ENSEMBITS 连续 latent 残差 Spearman：DHFR **+0.274** (bootstrap 95% CI 0.126–0.407)、RNase A **+0.390** (0.233–0.531)、`2pu9_A` **+0.374** (0.185–0.532)。
- 九项 L0/L1/L2 token rarity/不稳定指标调整后偏相关：**+0.274** (0.135–0.416)、**+0.220** (0.048–0.379)、**+0.248** (0.067–0.409)，CI 均排除 0。
- 17 个重叠 20ns 窗的总残差相关：+0.195/+0.286/+0.234；51/51 蛋白×窗为正（窗重叠、残差非独立，仅描述）。
- 但共享的只是残差 rank 方差的一小部分：各蛋白残差 ρ（未校正共变前 raw-vs-raw 也是 .474/.435/.407）对应的校正后共享比例约 **7.5%/15.2%/14.0%**（ρ² 近似，见 disagreement report §1）。大部分残差方差是模型各自特异。
- Token 耦合显著按蛋白不同：L0 token rarity 与 ENS 残差相关 DHFR **+0.030**、RNase **+0.541**、`2pu9_A` **+0.373**；L0 half-modal frequency 与 ENS 残差 −0.116/−0.558/−0.288。RNase/2pu9 偏相关衰减更明显，DHFR 几乎不变（.274→.274）。

**What it could mean**
- 支持一个真实的、**测量层的共享连续异质性成分**：两模型独立预训练、都读相同轨迹，对某些局部集合几何/侧链环境变化给出同向的残差排序。它更像是“对局部构象异质性的敏感度有共同成分”，而不是“柔性”的同义词：连续残差不是 raw RMSF/χ1/RSA/粗 φψ 方差的简单复述。
- 但“共享”不等于“同一个物理量”。在 RNase/2pu9 里，同编码器 token rarity/不稳定性贡献更重；DHFR 里这一部分弱。可解读为三种不同的混合比例，或不同构象 regime 下连续 latent 与量化边界耦合程度不同。

**Alternatives / limits**
- 两模型读同一批轨迹，共同驱动是必然的；这不是独立数据复验。
- 两个表示都不是完全 token-independent；RNase/2pu9 的共享信号部分可能是同一个 ENSEMBITS tokenizer 的边界/稀有 token 效应，而 SLAE 残差与它共变。
- 只有三个非同源酶、n=3 蛋白，不能定义“蛋白组普遍规律”；bootstrap 重采样的是残基，不是独立蛋白。

**Decisive tests / what old data already says**
- 旧数据已确认：正相关跨三酶、token 调整后仍为正、51/51 窗同向——因此“只是噪声/只是 token”不成立为完整解释。
- 旧数据不能定物理来源或机制；需要一个 frozen、held-out 的非同源 panel 或独立实验/替代表示。当前结论只应写为 **Tier 1 测量层候选**。

---

## N2. 最有信息量的结构 nuance：ENS-only 偏 helix，SLAE-only/both-high 偏 coil

**Observation（P100 R1–R3，DSSP simplified，393 残基）**
- Mean helix occupancy：ENS-only **0.652**（median 0.952, n=18）、SLAE-only **0.213** (n=19)、both-high **0.225** (n=20)、other **0.283** (n=336)。
- Mean coil occupancy：ENS-only **0.218**、SLAE-only **0.565**、both-high **0.677**、other **0.450**。Strand：0.130/0.222/0.097/0.267。
- Helix-dominant（H_occ≥0.5）比例：ENS-only **12/18=66.7%** vs other **95/336=28.3%**，Fisher OR **5.07**, p=.00116；SLAE-only 4/19=21.1% OR .68 p=.606；both-high 5/20=25% OR .85 p=1。
- 但**没有全局连续残差 helix 偏置**：SS 类 ENS resid 均值 helix +.007 / coil +.005 / strand −.017；SLAE +.017/+.004/−.028；D −.010/+.001/+.011。校正连续 H_occ 的 OLS：ENS +.014 [−.240,+.268] p=.914；SLAE −.049 [−.263,+.166] p=.657；D +.063 [−.214,+.339] p=.658。H_occ 与残差 Spearman 也只有 −.005/−.012/−.033。
- 尾部频率只轻微偏移：helix ENS>1 19.0% vs coil16.2%/strand16.3%；helix SLAE>1 12.1% vs coil20.7%/strand10.2%。

**What it could mean**
- 这是目前最清晰的“**两种表示在看不同结构环境**”的旧数据证据。ENSEMBITS 连续 latent 的残差极值（高 ENS、低 SLAE）最容易出现在 alpha-helix 的骨架集合几何差异上；SLAE 角向塑性的极值（高 SLAE、低 ENS）更多出现在 coil 的暴露极性/带电侧链化学环境。两者都可能报告“局部异质性”，但结构基底的侧重不同。
- “不是全局偏置”很重要：并不是螺旋里 ENS 残差普遍更高；而是**联合阈值（ENS>1 且 SLAE<0）的尾部更常在螺旋出现**。可能是两类表示对螺旋/卷曲骨架几何的自由度敏感性不同，也可能是分组阈值把连续残差分布切成四类造成的人为离散化。

**Alternatives**
- **表示/编码器偏置**：单一 ENSEMBITS checkpoint 可能对 alpha-helix 的微小骨架差异更敏感（或训练分布偏置）；没有第二个/打乱/欠训练 checkpoint，无法排除。
- **结构本身的物理差异**：螺旋骨架氢键网络刚性、螺旋束堆积的集体微动可能真实产生 ENS 连续 latent 差异而不引起 SLAE 大角向变化；coil 侧链暴露更易有 rotamer/化学环境塑性，SLAE 更敏感。这是可检验假说，不是已证机制。
- **阈值/残差化伪影**：四状态阈值 z>1、<0 是描述性；把连续 C,D 截成组会放大尾部的小偏移。HELIX/PRO 等残基类型、RSA、Cα RMSF、侧链迁移率不是全部混杂（部分已校正），但二级结构本身未被原协变量覆盖。

**Decisive tests / limits**
- 旧数据已显示：加入 helix+strand 占据率后，上一轮 ENS-only backbone N–O H-bond 度数系数从 +.429 p=.038 翻成 −.269 p=.197——表面“骨架网络协调”只是螺旋富集。**不要把 N2 写成“ENS-only 有更强 H-bond 网络”**；那是已撤回的。
- 旧数据能做的进一步只是描述性分层（如螺旋内具体位置/末端/长度）；容易变成钓鱼。真正区分“表示偏置 vs 物理模态差异”需要替代 checkpoint/扰动消融（当前不可得）或 prospective frozen held-out 测试。
- 建议写法：Tier 0 描述性结构—表示层发现；可假设“ENS 更偏螺旋骨架集合几何、SLAE 更偏 coil 化学环境”，不得写功能/机制。

---

## N3. 连续 latent 与离散 token 的分离：残差不是 token flipping，但也不是纯物理

**Observation**
- 整体螺旋的 ENSEMBITS 离散 token 确实更不稳定：L0 full-token divergence helix **.491** vs coil .380/strand .429；L1 half agreement .356 vs .411/.423；L2 .152 vs .260/.238。H_occ 与 L0 agreement ρ−.114、L0 divergence +.110、L2 agreement −.158。
- 但把范围限定在 helix-dominant 内：ENS-only (n=12) L0 half agreement **.833** vs other-group helices (n=95) .681，差 **+0.152 [−0.030,+.309]**；L0 full divergence .333 vs .463，差 **−0.130 [−.401,+.163]**；L1 agreement +.173 [−.044,+.397]；L2 +.122 [−.014,+.282]——**所有 token 差异 CI 都跨 0，点估计方向是更稳定/更少分歧**。
- 同时 helical ENS-only 有高连续 ENS latent 残差（+1.479 vs other helix −.261；差 +1.740 [+1.425,+2.113]；这是分组定义 + 真实尾部）、低 SLAE（−.757 vs −.052）、大 D（+2.236 vs −.209）。
- Token–残差耦合对两模型都为正且**两个二级结构层相似**：L0 divergence vs ENS 残差 ρ +.383 helix / +.335 nonhelix；SLAE +.314/+.261；D +.135/+.071；Fisher z 全部 p≥.19。OLS 交互（L0divergence×连续 H_occ）ENS +.063 p=.778；SLAE +.006 p=.978；D +.057 p=.831。L0 divergence 主效应 ENS +.740 [+.500,+.980] p<.0001；SLAE +.601 [+.339,+.863] p<.0001。
- Both-high helix (n=5) L0 agreement .840 但 full-token divergence 1.0（两个 token 指标不一致）；SLAE-only helix 只有 n=4（agreement .150/divergence 1.0），不可解释。

**What it could mean**
- 有用信号在 **pre-quantization 的连续 latent**：helical ENS-only 残基可以在离散 token 相对稳定（没有 flipping）时仍显示高连续 latent 残差。支持把连续 latent 作为主读数、把严格离散 rDET 降为辅助——这也与修正后 rDET 稀疏、与连续 latent 部分同编码器循环的阴性结果一致。
- 但 token divergence 与两模型连续残差都有**通用正耦合**：在离散 token 边界不稳定处，两模型的连续残差都倾向升高。这像同编码器量化边界/局部构象不稳定性的共同影响，不是 helix 特异，也不是 ENS 独有。连续残差不是 token-free 的纯物理量。

**Alternatives / limits**
- L0 agreement 与 full divergence 是不同指标，在 both-high helix 上直接矛盾（高 agreement 但同时 divergence=1.0），提示 token 指标 noisy、受 split/定义影响；n=5/12/4 很小，CIs 都宽。
- ENS-only 的成员定义本身用连续 ENS 残差>1，因此“高连续残差”部分是选择效应；token-stable 点判断是相对 other helices，不能过度推广。
- 没有替代 tokenizer/encoder 消融，无法把“连续 latent 真信号”与“编码器量化前敏感性”完全分开。

**Decisive tests / old-data stance**
- 旧数据已能把“离散 token flipping”降为次要解释：不是主信号来源。
- 下一代决定性检验是替代 checkpoint/扰动/不同 tokenizer，或独立 panel 上连续残差是否先于/独立于 token 不稳定性；当前不应再写“连续残差纯物理”。

---

## N4. 蛋白特异 regime：三酶复现 ≠ 同一机制三份拷贝

**Observation**
- Agreement 三酶均正，但 token 耦合按蛋白明显不同：DHFR 弱、RNase/2pu9 强（N1）。结构组成上 ENS-only 在三个蛋白中均偏 helix-dominant：DHFR **3/8**、RNase **5/6**、`2pu9_A` **4/4**（对应 other：30/139=.216、20/105=.190、45/92=.489）；均值受 RNase 高螺旋占据影响，但方向三蛋白一致。RNase/2pu9 的共享残差 token 衰减大。
- RNase：全局 latent 漂移跟随 raw Cα RMSD ≈.97、global φ/ψ ≈.80；可能是全局模拟松弛而非局部功能信号（旧结论标为 rejected as novelty）。
- `2pu9_A`：高 cluster 位于 cofactor-free/free-thiol 区；蛋白只有 free CYS、无 FeS/二硫几何，Cys50–Cys80 SG>3Å 全帧；R3 cluster collapse 是伪影替代解释；其高残差 cluster 的天然 redox/FeS 机制主张降级/否决。
- DHFR：有发现集区域时间波（Met20-end、FG-core、C-term），是三者中最像局部集体动态的；但仍是 Tier 0，独立新 MD 正在跑，未完成。

**What it could mean**
- “Agreement 在三酶复现”是**同一测量层的可重复性**：两个表示对局部异质性的敏感度有共同成分。但这共同成分的物理来源可以逐蛋白不同：DHFR 可能是局部骨架动态/采样，RNase 可能混入全局松弛/漂移，2pu9 可能混入缺辅因子簇的局部不稳定。把它们平均当成“同一个机制三份证据”会过度解释。
- DHFR 的 Temporal wave 是当前最值得保留的“可能真实局部现象”，因为它有时间区域结构而不是全局单调漂移；但待独立验证。

**Alternatives**
- 三者也可能都有真实动力学：RNase 全局呼吸/结构域运动、2pu9 缺辅因子下的蛋白固有柔性都可能真实；但“真实”不等于“天然功能机制”。旧数据只能标注替代解释，不能定论。
- n=3 非同源蛋白不能定义普遍性/分布；选择偏差（annotation-rich named enzymes, contact ligand/ion flags）也要记住。

**Decisive tests**
- DHFR frozen `dhfr_time_envelopes_v1` 独立 MD（seed20271101 进行中；≥6 cohorts 正式 power 等条件）；RNase 需要 apo/holo 或独立力场/实验对照区分全局松弛；2pu9 需要 holo/oxidized 条件检验 cluster 伪影。旧数据不支持再声称 redox 机制。
- 现阶段结论按蛋白分开写，不要汇总成单一机制句。

---

## N5. 时间分歧：结构化但在旧数据里不能推因果先后

**Observation**
- 修正后 mean|D_t|（17 重叠窗）：DHFR **0.979**、RNase **0.954**、2pu9 **0.945**；ENS-dominant 比例 48.7%/51.2%/50.6%；|D_t|>1 约 40.3%/41.3%/40.1%；persistent ENS 53/52/44；persistent SLAE 60/48/46；intermittent 72/47/41。
- 非重叠敏感性（仅 W1/5/9/13/17 五个粗窗）仍保留：mean|D| 0.991/0.943/0.927；ENS-dom fractions .482/.513/.502；>1 fractions .409/.400/.375。说明现象不是纯重叠造成的数值伪重复（但仍同三条轨迹）。
- DHFR 例子：Gly121 SLAE-dominant 14/17 windows，早期强负（w1 −2.40→w6 −4.24），w12–14 暂反转正；Glu120 早期 SLAE（w1 −2.71→w8 −0.36）到 w9 起 ENS 正（最高 +2.60）；Asn37 早期强 ENS 后消退；Asn23/Leu24/His124 等也有随时间切换。
- 探索性 DHFR lag 交叉相关（5ns步长，重叠窗，lag+ = SLAE leading ENS）：Met20-end22–26 负 lag 更强（lag−4 +.854, −3 +.830 vs lag0 +.119），C-term142–150 负 lags +.668/.754/.749 vs lag0 +.486 → 描述方向 ENS 领先 SLAE；FG119–123 无清晰领先（负 lags −.33~0，正 lag .13–.14）；per-residue posthoc 正lag相关>0.5/0.6 候选 42/159 是 selection-biased。

**What it could mean**
- 两模型对“局部异质性在哪里”的判断随 100ns 时间显著漂移；若超出估计噪声，说明 backbone geometric 表示与 all-atom chemical-environment 表示的响应并不同步，可能是双向/区域依赖的，而非单向“微环境 priming → 骨架变化”。“ENS→SLAE”的负 lag 方向若真实，同样可以解释为 backbone 集合几何变化后伴随侧链环境重排；但当前不能声称。
- 也可能只是时间窗有限、每条轨迹仅三段、窗口重叠导致估计相关性噪声；per-residue 事后挑选很容易产生看似强的 lag。

**Alternatives / limits**
- 17 个20ns窗步长5ns高度重叠；5ns lag 步长相对20ns窗宽只有4个lag/窗宽，且窗间大量重叠，有效独立时间点极少；mean|D_t| 在非重叠粗窗保留说明不是纯重叠伪影，但不证明动力学真实或可重复。
- 每个蛋白只有 R1–R3 三条发现轨迹，ENSEMBITS/SLAE 读的是同一批轨迹；没有独立轨迹的 temporal disagreement 复现。
- 独立 DHFR MD 将首次检验的是冻结的区域时间包络 primary contrasts；D_t 时间分歧/lead-lag 不是该冻结主终点，若要在新 MD 上看只能算单独标注的探索性扩展，不能冒充 frozen confirmation。

**Old-data stance**
- 可写：时间分歧大且区域依赖，非重叠粗窗下仍存在；Gly121/Glu120 等是描述性例子；没有普适 SLAE-first。
- 不可写：微环境 priming、因果先后、普适时间波律、ENS 先动机制。等独立 MD。

---

## N6. 选择性组：大多是结构空间尾部，而非独立新表型

**Observation（修正后/对照后）**
- 组定义 z>1/<0 是描述性阈值；修正后分组 both-high20/ENS-only18/SLAE-only19/other336。
- ENS-only 原始“侧链安静”：未校正 raw sidechain RMSF −0.118 Å（perm p=.533）；校正/匹配后 ENS-only −0.068 [−0.161,+0.026] p=.156；matched +0.028 [−0.093,+0.160]。RSA/CA 校正后也 CI 跨0。唯一留下的稳定描述是 helix-rich（N2）。
- SLAE-only 原始“侧链迁移率更高”：matched +0.311 [+0.068,+0.602] 但全同型对照 +0.204 [−0.074,+.557]、OLS 校正 +.122 [−.026,+.270] p=.105（估计器依赖）；RSA 超额校正后塌到 +.001。
- SLAE-only 带电残基富集：9/19=47.4% vs other 77/336=22.9%，Fisher OR3.03 p=.0249，within-protein permutation p=.0262（未校正、小 n；ENS-only 5/18=27.8% 不富集）。这是一条组成线索，而非机制。
- χ2/χ3 较长扭转幅度/占据：pooled SLAE-only 偏高，但 matched controls 未完全平衡 mobility，校正 raw sidechain RMSF 后 χ2 幅度系数从 +.120→+.043 CI[−.035,+.121] p=.28；χ3 残基类型校正后已零；残余相关弱（χ2 ENS−.021/SLAE+.141；χ3 −.176/+.063）。χ1 幅度不升高（ENS .169/SLAE .179/both .257/other .195）。
- 侧链极性伙伴数无 SLAE-only 增强（adjusted −.054 [−.341,+.232] p=.711）；packing 原始 SLAE 偏少但校正 RSA/迁移率后塌到0；ENS-only backbone N–O 度数校正后正，但加 DSSP helix/strand 后消失（已撤回，见 N2）。
- 已撤回/否决还有：严格 rDET 主信号（稀疏：DHFR1/159、RNase15/124、2pu9 9/110）、rotamer 转换率、DSSP switching、χ1 宽度、2pu9 redox/FeS、高 BW=功能机制、tokens alone、continuous residual 纯常规柔性等。

**What it could mean**
- ENS-only/SLAE-only 更像是**回归残差空间的两端尾部**，和二级结构/组成/暴露/迁移率高度缠绕；把它们实体化成两个“表型”或找机制，很可能只是在重描述 alpha-helix vs coil/极性侧链的常规结构差异。
- 例外线索是 SLAE-only 带电富集（以及 coil-rich），它提示 SLAE 角向塑性可能对暴露带电侧链的 rotamer/化学环境更敏感——这是合理的表示层解释，但组成与结构本身已能解释大部分，未证独特化学机制。

**Strategic implication**
- 应把主要叙述转向**连续分数 C=(E+A)/2 与 D=E−A（即 ENS 残差 − SLAE 残差）**（避免任意二值阈值造成人为类别）和 N1/N2/N3 的测量/表示问题；不要再用 ENS-only/SLAE-only 二值标签做机制故事。
- 若继续旧数据，只做有判别力的检验（例如 token-adjusted/连续分数与结构的定量关系）；不再切新的二值亚组钓鱼。

---

## N7. 已撤回/否决线索清单（防止换名复活）

- Strict discrete rDET 作为主信号：稀疏（DHFR1/159、RNase15/124、2pu9 9/110），与连续 latent 部分同编码器循环。
- High BW/高残差自动=功能/新机制：RNase 全局漂移随 raw RMSD/globalφψ，可能松弛。
- 2pu9 cluster 证明天然 redox/FeS：只有 free CYS、无 FeS/二硫几何；R3 collapse 伪影替代。
- tokens 单独解释全部残差：token 调整后偏相关仍正；但 RNase/2pu9 衰减显著。
- χ1 宽度升高解释 SLAE-only：撤回（修正后 ENS .169/SLAE .179）。
- χ2/χ3 较长扭转差异为独立组特异增量：未建立（校正后塌/衰减）。
- SLAE-only 原始侧链迁移率普适升高：估计器依赖、非普适。
- rotamer transition frequency、DSSP switching 解释选择性残差：不支持。
- ENS-only 原始 quiet sidechain 签名 robust：不 robust。
- ENS-only backbone N–O 协调独立高阶签名：撤回（α-helix 富集解释）。
- 全局 helix 连续残差偏置或 helix 特异 token-instability 伪影：不支持。
- 任何机制/功能/因果/治疗/疾病/biomarker 声明：均无证据，最多 Tier 0 假说/测量层候选。

## N8. 连续分数 C 与 D 的几何：Agreement 与 Disagreement 是两条正交轴（round 9 旧数据复核）

来源：`results/slae_panel/continuous_scores_interpretation.md/.json`，脚本 `scripts/continuous_scores_nuance_audit.py`（只用修正 canonical 旧数据；无新试验/外部下载；in-sample 三酶 Tier 0）。

**Observation**
- 由 E（ENS resid_z）与 A（SLAE angular resid_z）构造 C=(E+A)/2、D=E−A；D 与 canonical D 完全一致（max abs diff<1e-12）。E、A 的 SD 均 .997（蛋白内标准化，均值0）；C 的 SD **0.824**，D 的 SD **1.124**。C 与 D 的 Pearson≈0（4.9e-17）、Spearman −0.0014。代数上当 Var(E)=Var(A)，Cov(C,D)=(Var(E)−Var(A))/4≈0，所以正交是构造使然，不是新发现；但意义是：共享成分与分歧成分**不是一根轴的两端**，残基可在两者上独立取值，四个二值组只是连续象限的阈值尾部。
- 连续 C/D 与二级结构几乎无关：按 helix/strand/coil，C 均值 +.012/−.022/+.004，D −.010/+.011/+.001；Kruskal p C=.971、D=.865，eta²≤.0003；H_occ Spearman C −.003、D −.033。结合 round4/5 的 ENS-only helix-rich（OR5.07），**helix/coil 是尾部选择现象**，不是连续共享或分歧分数随螺旋占据率线性漂移。
- Token耦合主要在共享轴 C：Spearman C vs L0 full-token divergence **+.371**、L1 div +.233、L2 div +.260、L0 agreement −.167；D 对应只有 **+.088**、+.132、+.144、+.057。原始 BW_z 对 C +.583 > D +.399（E +.719、A +.254）。C 与 raw sidechain RMSF 弱正 +.101，D 弱负 −.121；RSA/Cα RMSF/χ1 相关都小（|ρ|≤.11）。
- 分蛋白：C–L0 divergence 在 RNase **+.548**、2pu9 **+.481**、DHFR **+.182**；D–L0 divergence RNase +.230、DHFR +.034、2pu9 −.003。D 与 sidechain RMSF 在三酶均弱负（−.101/−.161/−.147），但幅度小。
- 方差分块（n=377 complete，标准化 C_z/D_z，OLS 含 protein FE，LOPO = leave-one-protein-out CV R²）：
  - C_z：protein FE only R²=.000；structure block（RSA、Cα RMSF、raw sidechain RMSF、DSSP H/E）R²=.024, LOPO −.010；**token block R²=.169, adjusted .151, LOPO +.089**；structure+token R²=.195, LOPO +.078。
  - D_z：structure block R²=.030, LOPO −.011；token block R²=.060, LOPO +.015；combined R²=.081, LOPO −.006。
  - 全模型中 L0 full-token divergence 是 C 的主导 token 相关（标准化 β +.412 SD/SD，CI +.279,+.545；D +.109，CI −.022,+.241）；D 的最大条件系数是 Cα RMSF +.321 与 raw sidechain RMSF −.336（两 mobility 协变量相关，仅弱条件关联，不可因果解读；总体 R²小、LOPO ≤.015）。

**What it means**
- “Agreement Tier 1 candidate”的共享 C 是中等强度，但**其方差有相当部分（token block ~17% in-sample，跨蛋白预测 R²~9%）与 ENSEMBITS 自身离散 token 不稳定性/量化边界重合**，尤其在 RNase/2pu9。这个重叠不是“C 是物理信号”的独立证据，反而限定它：C 里混着同编码器通用量化耦合，不只是纯物理想象。
- D（两模型分歧的对比轴）在旧数据里**几乎不被 ENS token divergence 解释（D–token 相关弱，全模型 CI 跨0；token block LOPO仅+.015），也不被常规结构（RSA/RMSF/DSSP）块强解释（combined LOPO负）**。它是更“token-independent / model-specific”的轴，可能携带互补模态信息（ENS 连续 latent 对骨架/CA 几何、SLAE 对高迁移侧链环境的不同敏感度），也可能只是表示特异噪声；D 标准差更大(1.124)说明模型特异性变异量大，但目前没有证据把它叫真实新物理信号。
- 这给全项目的更精确框架：不是“Agreement = 真信号、Disagreement = 待开发机制”，而是 **C 是共享但部分量化耦合的轴；D 是正交的、相对不受 token 驱动但原因未明的模型分歧轴**。分级：底层共享连续残差相关仍为既有 Tier 1 **测量层**候选；这里的 token/结构解释都是 Tier 0 描述性复核，不升级为机制。

## N9. Token 耦合的方向细化：离散 token 不稳定更像 raw 连续 latent divergence 的影子，而非独立的大块量化污染（round 10 旧数据复核）

来源：`results/slae_panel/token_continuous_mediation.md/.json`，脚本 `scripts/token_continuous_mediation_audit.py`（只用修正 canonical 旧数据，无新试验/外部下载，Tier 0 解释性）。

**Observation**
- L0 full-token divergence 与 raw 连续 ENSEMBITS latent divergence **BW_z** 的 Spearman ρ=**+.443**（全 n=393）；与 E +.348、A +.272、C +.371、D +.088。与 raw 局部常规指标几乎无关（CA RMSF +.101、raw sidechain RMSF +.053、RSA −.095）——所以 token divergence 不是局部柔性的代理，而更像同一编码器连续 latent dispersion 的离散读数。
- 分蛋白 L0div–BW_z：RNase A **+.609**、2pu9 **+.429**、DHFR **+.137**；与 C–token 耦合（+.548/+.481/+.182）的蛋白模式一致。DHFR 在 raw 连续层面和离散 token 层面都弱。
- 以 protein FE 为基线，raw continuous BW_z 单独解释：E R²=.643（LOPO +.295）、C .470（LOPO +.211）、D .175（LOPO +.081）、A .109（LOPO +.045）。Token block 单独解释较少：E .187、C .178、A .089、D .053。
- 在 BW_z 上再加整个 token block：E .643→.662（Δ+.019；LOPO +.295→+.309 Δ+.014）；A .109→.150（Δ+.041；LOPO +.045→+.033，反而更差）；C .470→.499（Δ+.029；LOPO +.211→+.206，无增益）；D .175→.207（Δ+.032；LOPO +.081→+.095 Δ+.014）。即 token 信息只增加约 2–4% in-sample R²，跨蛋白 LOPO 对 A/C 基本无增益。
- 全模型标准化系数（BW_z+token block，n393）：BW_z 是主导预测子（对 E +.879、C +.725、D +.502、A +.316）。加 BW_z 后 E 的 token 系数基本消失（L0div +.042 p=.312；仅 L2div +.144 p=.0014 小量）；A 保留小残余 L0div +.176 p=.0051；C 保留 +.132 p=.0054；D token 系数方向不一致（L0div −.119 p=.065，L2div +.150 p=.025）。
- 蛋白内加 token block 在 BW_z 之上的 adjusted ΔR²：E DHFR −.000/RNase +.014/2pu9 +.004；A −.016/+.057/+.073；C −.009/+.042/+.046；D −.008/+.020/+.018。残余 token 信息只在 RNase A/2pu9 的 SLAE/共享残差上出现小正增量，DHFR 为零或负。

**Refined meaning（修正 N8 的“量化污染”措辞）**
- 更准确：**token 不稳定的表观耦合主要是 raw 连续 latent dispersion 的离散影子**，而不是独立于连续信号的一大块量化伪影。因为 C 与 SLAE 残差都与 raw BW_z 正相关（C +.583、A +.254），离散 token 也会随之相关；这更像同一连续局部集合异质性在两种编码器输出层面的表现，而不是 token 单独污染了 C。
- **仍不是纯物理证据**：BW_z、E 和离散 tokens 全来自同一 ENSEMBITS 编码器，E 还是从连续 BW_z 残差化来的；它们之间的高相关不能作为独立物理验证。可能的真实意义是：ENSEMBITS 连续 latent divergence 捕捉到某种局部集合异质性，SLAE 角向塑性也部分跟踪它；RNA/2pu9 还叠加小量 tokenization-sensitive 成分。物理本源仍未证。
- **D 仍是相对 token-independent 的模型分歧轴**：D 与 token raw 相关弱（+.088），token 在 BW_z 之上 LOPO 仅 +.014，全模型无一致 token 方向；D 与 raw BW_z 的部分联系（R² .175、标准化 +.502）来自 D=E−A 且 E 由 BW_z 驱动，代数上可预期。D 的剩余方差仍需解释（互补模态信息 vs 表示噪声）。
- **蛋白特异性加强**：DHFR 的 token 信息在 raw 连续 BW_z 之外几乎不贡献；RNase/2pu9 才有小残余 token 增量。三酶“Agreement”更稳妥的读法是 **测量层中等共享信号，由连续 latent dispersion 主导成分 + RNase/2pu9 少量 tokenization-sensitive 成分组成**，不是三个相同机制。
- Tier 0 explanatory、in-sample、无新实验/外部下载；不升级为机制。因果方向（连续 latent vs token边界）在同编码器内不可由旧数据判定。

## N10. D 轴能否被已有 raw 描述符解释？——有界阴性结果：现有 raw 物理指标都很弱（round 11 旧数据复核）

来源：`results/slae_panel/d_axis_raw_explainability.md/.json`，脚本 `scripts/d_axis_raw_explainability_audit.py`（只用修正 canonical 旧表 + 已算 raw profiles，无新实验/外部下载，Tier 0 explanatory）。

**Observation**
- 单变量 Spearman 与 D：最大的 raw 相关也只有 χ3 circular variance −.170（仅 n=98 长侧链子集）、sidechain−Cα RMSF −.127、raw sidechain RMSF −.121、χ2 amplitude −.118（n=247）、sidechain/Cα ratio −.121、χ1 amplitude −.054；所有 |ρ|≤.17。DSSP helix/strand、collective Cα PCA top10、backbone H-bond proxy degree、side-chain polar partners、packing partners 与 D 基本无关（|ρ|≤.07）。作为对比，D 与同编码器 raw continuous ENSEMBITS divergence BW_z 相关 +.399，C 与 BW_z +.583。
- 与 C 的 raw 相关也弱：sidechain−Cα RMSF +.141、sidechain RMSF +.101、polar partner count +.104；明显小于 C 与 BW_z/token 的关联（N9）。
- 以 protein FE 为基线，D_z 的 raw block OLS R²/LOPO：mobility/exposure（RSA、CA RMSF、sidechain RMSF、ratio）R² .027, LOPO +.012；secondary/collective（DSSP H/E、PCA top10 fraction/RMS）R² .006, LOPO −.043；contact/H-bond（bb proxy degree、packing partners）R² .010, LOPO −.009；**core raw all（10个相关 raw 指标）R² .054, adjusted .023, LOPO −.082**（跨蛋白预测比均值更差）。
- 同一 core raw block 对 C_z：R² .114, adjusted .085, **LOPO +.042**——C 有弱但可泛化的 raw mobility/exposure 成分（约4% out-of-sample），但远小于 BW_z/token block 对 C 的 R²/LOPO（N9）。
- 扩展加入 χ1/χ2/χ3 幅度只在同时有 χ3 的 n=98 长侧链子集可做：D in-sample R² .184 但 LOPO **−.374**；C R² .354 但 LOPO **−.237**——样本小、12个相关描述符，明显过拟合，不是 torsion 能解释 D 的证据。

**What it means**
- D（两模型分歧对比轴）在旧数据里不仅相对 token-independent（N9），而且**与所有已测 raw 结构/迁移率/接触/扭转幅度都只有很弱关联，且组合模型不能跨蛋白泛化**。它既不是简单的“暴露/柔性/packing/二级结构/H-bond/χ1–χ3 幅度”的代理。
- 可能解释仍开放：**(a)** 表示特异敏感/噪声（ENSEMBITS 与 SLAE 对相同局部几何的不同响应，可能无对应一维 raw 描述符）；**(b)** 真实物理模态差（比如骨干集体 vs 侧链化学环境的差别）但未被现有标量 raw proxies 捕捉；**(c)** ENS 与 SLAE 分别做 log-BW/角向残差化留下的模型差异。旧数据不能三选一。
- **需要什么才能判定**：独立轨迹或 held-out 蛋白上 D 的 out-of-sample 结构；替代 checkpoint/表示消融检验编码器特异敏感；更丰富的 raw 高维骨架/集体几何或实验动力学序参量看 D 是否跟踪真实模态。**不应继续在这 393 个残基上堆 raw 特征组合**——LOPO 已表明 in-sample 提升多为过拟合。
- 对项目叙事的限定：可辩护的共享 C 是中等测量层信号，主要随连续 latent dispersion；D 是正交、相对不被 token 驱动、但物理上未解释的模型分歧轴，应写成 open question/可能的表示特异敏感性，而不是隐藏机制证据。Tier 0 explanatory、无新实验/外部下载、不升级机制。

## N11. Helix 深挖第一批：ENSEMBITS helix 尾部是 replica 间持续存在的局部骨架邻域几何差异（round 16）

来源：`results/representation_deep_dive/ens_input_geometry_summary.md/.json`、`ens_input_geometry_metrics.csv`、`ens_input_geometry_with_canonical.csv`，脚本 `scripts/audit_ens_input_geometry.py`。只用已有 ATLAS P100 N/CA/C 与官方归档 ENSEMBITS `_descriptor`（iupac，cutoff2.5Å），无新 MD/新 checkpoint/重训/外部数据；n393，in-sample，Tier0 explanatory。

**Observation**
- 官方描述符重建 QC：self-slot rotation 与 identity 最大误差 ~4.8e-7，self translation 0；每残基每帧256维 = K=16（self+15）邻居相对 frame 9旋转+3平移Å + 该邻居自身 φ/ψ sin/cos4。
- **Raw BW_z 与字面输入几何的 replica 间分离强相关**：between-replica RMS 与 `ens_between_rot_rms` ρ **+.887**、`ens_between_trans_rms_A` **+.863**、`ens_between_dih_rms` **+.802**；对应 within-replica dispersion 只 +.351/+.351/+.149。因 BW_z 本身是 latent between/within 比，这符合架构预期，但确认它追踪真实输入层 replica 几何差而非任意 latent 噪声。
- **总输入 dispersion 在螺旋反而更低**：DSSP means helix vs coil：own-dihedral RMS .112 vs .248；raw CA RMSF .748 vs1.191Å；relative rotation RMS .447 vs.474；translation3.279 vs3.518Å。E/A/C/D 全局对 SS 仍基本中性。
- **但在螺旋内，E 主要追踪 between-replica 持续几何差**：helix-dominant n116 中 E 与 between rot RMS ρ **+.586**（within rot +.007）、between trans **+.587**（within trans+.125）、between dih **+.509**（within dih −.021）；between/within ratios 与 E +.630/+.631/+.590。分蛋白 E–between rot：DHFR +.600、RNase +.829、2pu9 +.715（within rot 仅+.055/+.200/+.117），三酶同向。
- **Helix 内 ENS-only（n=12）vs other helix（n=104）**：between rot RMS .1038 vs .0670（p=.0004）、between translation .7645 vs .4968Å（p=.00073）、between dih .1123 vs .0594（p=9.1e-6）；between/within ratios p=.00013/.00028/.00018。相反 within rot .4345 vs .4412（p=.417）与 within trans3.242 vs3.228Å（p=.796）无差；within dih modestly higher .440 vs.379 p=.0033；raw CA RMSF .882 vs.733Å p=.025（仍低于 coil mean1.191Å）。K=16 邻居集合 within Jaccard ENS-only .8789 vs other .8779 p=.903，neighbor turnover 不是主要差别。
- **显式 ENS 输入几何也预测 SLAE A 与共享 C，但不预测 D**：protein FE + raw CA RMSF baseline → 加5个输入几何指标 OLS R²/LOPO：E .136/+.045（baseline R²0/LOPO−.001）、logBW .518/+.169（baseline .394/+.110）、SLAE A .316/+.268、共享 C .308/+.236、D仅 .048/−.015。E 的标准化系数主要由 translation RMS +.333、own-dihedral RMS +.257 驱动（CA RMSF条件系数−.290）；rotation RMS条件贡献不独立。A 除 between rotation/translation也与 within-translation/dihedral 相关，SLAE 独特响应仍可能。

**What it means**
- **Helix 侧的表示层解释落地了：** ENSEMBITS 的 helix-selective 极值不是“螺旋更柔”，而是这些位点在 replica 间表现出**持续但幅度不大的局部骨架邻域几何差异**（相对 frame 旋转/平移、邻居二面角），而 replica 内帧间波动并不比其它螺旋高。这正好对应它被训练去编码 ensemble-level backbone geometry，且输入只有 backbone frame/二面角、没有侧链。可理解为 replica-specific 局部 backbone 几何 substate，或同一起点/力场的持久采样偏移/漂移；现三条 replica 不能区分功能 substate 与模拟 replica drift（RNase between 比值最大且其全局松弛漂移是替代解释）。
- **共享 C 的物理意义变得更实了一些：** SLAE A 与 shared C 也能被同一显式 ENS 骨架邻域几何预测（R² .316/.308，LOPO +.268/+.236），说明共享部分至少部分落在真实可描述的 backbone ensemble geometry 上，不只是同编码器 token 影子。但 A 同时追踪 within-replica translation/dihedral，且两分数来自同一轨迹，不能说明 SLAE 的机制或因果；只能支持“显式 backbone 几何共享成分”。
- **D 再次分离：** 输入几何模型对 D R².048、LOPO−.015，说明 D 不是 ENS 一般 backbone 邻域 dispersion 轴；仍是未解的表示特异分歧/其他模态。
- **下一步：** 执行 rank2 SLAE 8Å 全原子局部环境 dispersion，看 coil/暴露极性尾是否对应侧链/全原子环境 remodel，及与显式 ENS backbone geometry 的增量/重叠；之后在独立轨迹/力场或 held-out 上检验 between-replica helix geometry 是否复现。Tier0 explanatory，in-sample，无功能/机制声明。

## N12. SLAE/coil 侧深挖第一批：近似 8Å 全原子外环境径向指纹——没有独立特异的暴露极性化学环境轴，但 replica-persistent 全原子环境差异与 ENS 共享（round 17）

来源：`results/representation_deep_dive/sla_env_geometry_summary.md/.json`、`sla_env_geometry_metrics.csv`、`sla_env_geometry_with_canonical.csv`，脚本 `scripts/audit_slae_local_environment.py`。只用已有 ATLAS P100 重原子坐标；无新 MD/训练/外部数据；n393 in-sample，Tier0 explanatory。指纹定义：每残基每帧，元素类型 C/N/O/S 分辨的 8Å 内外部重原子径向密度（0.5Å triangular bins，own residue excluded），加邻 residue 接触集合；是物理输入近似，不是 SLAE 学习 embedding。

**Observation**
- `sla_env_rel_total` 主要像常规迁移率/暴露：与 raw CA RMSF +.885、raw sidechain RMSF +.829、RSA +.826；与 SLAE A 仅 **+.179**（raw sidechain RMSF +.172）。按 SS helix .265/strand .239/coil .331；但 SLAE-only mean .297 vs other .286 很小（both-high更高 .337）；charged vs non-charged coils mean A .001 vs .005 无差别。coil 内 A–rel_total +.086；coil+exposed+polar −.109。没有支持“SLAE-only 尾=简单暴露极性径向环境波动特别强”。
- **但 replica-persistent 全原子环境差异与 ENS 共享：** `sla_env_bw_ratio`（env between/within）与 raw BW_z **+.751**、ENS E **+.523**、shared C **+.457**、SLAE A +.234、D +.228；absolute env between RMS 与 BW_z+.638/E+.475/C+.442/A+.252。说明各 replica 的全原子环境确实存在持久差异，且高 ENS divergent 位点也有全原子环境差异（同轨迹，不是独立数据）。
- **Coil 内 A 轻度追踪 persistent env ratio，但无 exposed-polar/charged 特异性：** A–env_bw_ratio all +.234；coil +.367（n179）；coil+exposed+polar +.276（n81）；SLAE-only 19 +.377，其中 SLAE-only coil n11 +.464。分蛋白 coil：DHFR +.235、RNase +.585、2pu9 +.323 均正但中等；coil exposed polar 不高于所有 coil。n11 亚组 underpowered/posthoc。
- **增量模型**（protein FE + CA RMSF + raw sidechain RMSF + RSA + DSSP H/E，n377，标准化 OLS/HC3，LOPO）：
  - SLAE A：baseline R².050/LOPO−.004；+env .201/+.072；+ENS explicit geometry .325/**+.249**；+both .347/+.206（env 在 ENS几何上无额外跨蛋白增益）。
  - shared C：baseline .024/−.010；+env .346/+.068；+ENSgeo .313/+.199；both .433/+.142（env 不超 ENSgeo）。
  - raw logBW：baseline .397/+.086；+env .660/**+.547**；+ENSgeo .521/+.157；both .674/+.514（环境相对波动强预测 raw BW，但 E residual baseline添加 env R².348 LOPO−.029、ENSgeo .141/−.007、both .360/−.045，均不泛化）。D +env .129 LOPO−.079 不泛化。
  - A 的 +both 全模型：ENS own-dihedral RMS β+.520 p1.2e-12、relative translation RMS +.287 p=.0013 稳健；env rel-total/C 系数大且反号宽 CI（collinear，不显著），没有独立 env 效应超过 ENS 显式骨架邻域几何。

**What it means**
- 对“SLAE 偏 coil/暴露侧链化学环境”的强版本，用这个粗略全原子径向环境指纹没有得到独立支持：环境相对变化 mostly 常规 mobility/exposure，SLAE-only 不是独特的环境极端，coil exposed-polar 无特异关联。因此不能把 SLAE-only 简单解释成暴露带电侧链 rotamer 化学环境波动。
- 有意义的新线索是 **replica-persistent all-atom 环境差异与 ENS raw/shared 信号相合**（env_bw_ratio–BW .751，–E .523，–C .457），加上 coil 内 A 的轻度 generic 关联（+.367）。这更像各 replica 存在持续局部重排（backbone+packing/env 共同），shared C 可能部分反映这种真实跨模态的 replica-persistent geometry；仍不能排除共同起点/力场采样偏移，且同一轨迹非独立验证。
- **Limits：**径向指纹丢失方向/角度/原子对几何和自身侧链内部 shape，也不是学习到的 SLAE embedding；因此不能否定 SLAE 对方向性侧链 rotamer/局部化学环境的敏感。要真正检验需更贴近 SLAE 输入的内部侧链 pair-distance/directional shape dispersion，或用归档 checkpoint 做侧链扰动探针（rank3）。当前已否定的只是“简单元素径向环境总量足以解释 SLAE-only 尾”的强版本。Tier0 explanatory，无新数据，无机制声明。

## N13. SLAE/coil 侧深挖第二批：自身侧链内部 local-coordinate 与 pair-distance shape——同样主要随常规 side-chain mobility，无独立 SLAE-only 轴（round 18）

来源：`results/representation_deep_dive/sla_internal_shape_summary.md/.json`、`sla_internal_shape_metrics.csv`、`sla_internal_shape_with_canonical.csv`，脚本 `scripts/audit_slae_internal_sidechain_shape.py`。已有 P100 重原子坐标；把每残基自身侧链重原子（排除 N/CA/C/O/OXT/H）表达在该残基 N/CA/C 正交局部骨架 frame（Gram-Schmidt 同 ENS），跨300帧算 local-coordinate RMS、归一化相对 RMS、replica within/between及 ratio、残基内 side-chain heavy pair-distance RMS（≥2个侧链重原子，n341；Gly0/ Ala1无pair）。Tier0 explanatory in-sample；不是 SLAE embedding。

**Observation**
- Local RMS 与 raw sidechain RMSF **+.840**、与 χ1 circular variance **+.625**；归一化相对 RMS 与 raw sidechain RMSF **+.886**、χ1 +.757；但与 SLAE A 仅 **+.175/+.196**。纯残基内 pair-distance RMS 与 A **+.009**（n341），与 raw sidechain RMSF +.099、χ1 +.043——几乎无关 A 或常规迁移率。A 与 local within RMS+.158、between+.165、B/W ratio+.090；与 E 的 local B/W ratio+.298、C+.240、D+.173。
- 组均值：SLAE-only local RMS **.834Å**、rel **.447**、pairdist **.103Å** 高于 other .636/.378/.076；但 both-high **.862/.528/.074** 至少同等高（ENS-only .641/.380/.088）。说明自身侧链局部波动与高尾组普遍相关，非 SLAE-only 独特表型；A 总体与 local RMS 只+.175，因为高 A 的 both-high 主导重叠且 SLAE-only 小。
- 小样本 context：SLAE-only 内 A–local B/W ratio **+.591**（n19），SLAE-only coil n11 +.503；coil+exposed+polar +.275（n81），all coils +.168，全 +.090。分蛋白 local RMS–A：DHFR+.191、RNase+.278、2pu9+.037（弱/不一致）；pairdist +.039/−.140/+.159。hypothesis-compatible small-subgroup persistent ratio 但 underpowered/posthoc、无 exposed-polar/charged 特异。
- 增量模型 n377（protein FE + CA RMSF + raw sidechain RMSF+RSA+DSSP H/E baseline B；S=internal shape 4指标；G=explicit ENS geometry5；E=external radial env5）R²/LOPO：
  - SLAE A：B .050/−.004；B+S .139/+.047；B+G .325/+.249；B+G+S .339/+.239（没有超 G 的增益）；B+G+E+S .359/+.206。
  - shared C：B .024/−.010；B+S .194/+.104；B+G .313/+.199；B+G+S .381/**+.221**（小幅超G+.022）；full .458/+.166。
  - D 各模型 LOPO 均负（B+S−.006，B+G−.048，B+G+S−.041，full−.102）。
  - E：B−.016；B+S **+.089**；B+G−.007；B+G+S+.037；full−.043。Raw logBW：B+.086；B+S+.322；B+G+.157；B+G+S+.322；full+.491。说明内部侧链形状与 generic motion amplitude / raw ENS divergence 相关，但不能稳定独立预测 residual E when all covariates enter。
  - A 的 B+G+S 标准化：ENS own-dihedral **+.557** p2.7e-17、relative translation **+.290** p.00014 稳健；raw sidechain RMSF +.623 p.017 与 local RMS −.448 p.015 反号（collinear suppression，非因果）；local between RMS+.270 p.058接近；local rel/BW ratio不显著。

**What it means**
- 自身侧链 internal/directional shape 的局部坐标波动也主要是常规 side-chain mobility / rotamer 摆动的读数，不是 SLAE A 的独立特异来源；纯 pair-distance 内部 shape 与 A 几乎零。SLAE-only 组虽侧链局部波动较高，both-high 同等或更高，不能叫专属 SLAE-only 化学环境。
- 两批近似（N12 radial external env + N13 internal local shape）一致：**没有用手工物理输入代理找到独立、可泛化、特异的 SLAE-only coil/exposed-polar 化学环境轴**；它们 mostly conventional mobility/exposure，且在增量模型中被显式 ENS backbone-neighborhood geometry 吸收/不超其 LOPO。A 的稳健可解释部分主要仍是 explicit ENS 邻域 own-dihedral/translation；A 的剩余仍可能来自 SLAE 学习到的精确 directional/energetic all-atom 特征、训练噪声或常规协变量未捕获的结构，但旧数据手制代理无法判定。
- **决策：**继续在同一393残基上堆手制特征边际收益低且易过拟合。下一步若要追 SLAE 侧，应是真正有判别力的**控制扰动探针**（同一 checkpoint 下 side-chain-only rotamer/atom-type changes vs matched backbone frame perturbations；需先确认归档 SLAE 代码/权重能本地运行）或等**独立 DHFR MD / held-out 蛋白**复现 replica-persistent backbone/all-atom geometry。Tier0 explanatory、in-sample、无新数据、无机制声明。

## N14. 核心重构：共享信号有相当部分是 backbone-geometry-mediated；SLAE 确有侧链敏感容量，但自然 A 的超出部分尚未定位（round 19，用户提出 central question）

**A. 共享 E–A 协方差有多少可由显式 ENS backbone-neighborhood 几何解释？**
- Canonical n393：raw E–A Pearson **.365**（Spearman .339）。只用蛋白 FE + 五个显式 ENS G 指标（rot/trans/own-dih/nb-dih/knn turnover）回归：A R².176、E R².091；两者对 G 正交后的残差相关仍 **Pearson .288/Spearman .239**，分蛋白 G-only residual corr DHFR .209/RNase .321/2pu9 .38（正）。
- 加常规 raw B（CA RMSF、sidechain RMSF、RSA、DSSP H/E，n377）再+G：raw E–A Pearson .355/Spearman .333 → residual Pearson **.210**/Spearman **.157**。共享线性方差 r² 从 .126 降到 .044，即 **~65% shared linear variance 被 B+G 统计解释**（in-sample removal 是 upper bound，不是因果证明）。残差仍正但 modest。结论：**H1 获支持——相当一部分 convergence 是两表示对同一局部 backbone-neighborhood 几何的共同敏感，而非两个独立隐藏生物信号**；但不是全部，仍有一个较小、超出显式 G 的 shared component。
- 重要限定：LOPO 只有 3 个蛋白 fold，是初步 transfer 证据，不是确定泛化；且“超出五个 G scalar”不等于“超出 backbone 信息”——可能只是 G 未捕捉的非线性 backbone 几何或共同编码器/训练因素。

**B. 直接介入实际 SLAE checkpoint：它确实能“看见”ENS 输入完全看不到的侧链变化。**（`results/representation_deep_dive/slae_sidechain_probe_summary.md/.json`、脚本 `scripts/probe_slae_sidechain_rotamer_sensitivity.py`，archived `autoencoder.ckpt`，同一项目提取权重，无重训）
- 扰动：在静态 ATLAS PDB 上，对每个可旋转残基（321/393；排除 GLY/ALA/PRO），将其 CB 以外全部重侧链原子绕 CA→CB 轴旋转 +120°；N/CA/C/O/CB 完全不动（assert 验证）。原结构重复编码噪声 median L2 ~3.8e-6。ENSEMBITS 输入按定义为纯 N/CA/C backbone；该 sidechain-only 扰动不改变其输入，故 ENS 输入差=0（未伪造任何 latent 数值）。
- **SLAE 响应巨大且确定**：321 rotatable 残基 embedding 位移 median L2 **4.16**、relative median **.289**、cosine median **.962**，是重复噪声的 ~10^6 倍。即使未旋转的 72 个 GLY/ALA/PRO 也因邻居侧链改变 median L2 3.26/rel.175，说明 SLAE residue embedding对局部环境有强的非局域邻居响应。**容量结论：SLAE 并非冗余于 ENS；它对 backbone 不动、仅侧链化学几何改变敏感。**
- **敏感度强度分布与“SLAE-only 暴露 coil 化学环境”直觉相反（在此合成探针下）**：rotatable 中 helix median L2 4.638/rel.3355、strand4.519/.2816、coil3.562/.2623；buried5.133/.3057 vs exposed3.463/.2673；highest helix_buried5.732/.352；lowest coil_exposed3.123/.251。SLAE_only rotatable n16 median3.806/rel.287，other4.191/.289（不更高）。OLS proteinFE+rotated atom count：coil β **−1.292** p=.0167，exposed β **−1.622** p=.0374（余 strand−.892 p.229、RSA n.s.），即结构化/埋藏环境对该大侧链旋转的 SLAE embedding 响应更强，暴露 coil 较弱。
- **自然 SLAE residual A 与这种侧链旋转敏感幅度关系很弱**：rotatable n321 中 A vs probe delta L2 ρ **+.014**（relative delta +.146）；A 对 G 正交后 vs relative delta **+.159**（all/helix/strand/coil weak +.02~+.19），与 E 正交残差 relative+.142。即自然 P100 frames 中的 A 变异不是简单由“该位点对侧链 rotamer 切换有多敏感”决定。SLAE 的侧链敏感容量存在，但自然残差 A 可能主要随 backbone 环境（占大头）或更精细的方向性/能量重排，而非粗略 rotamer 幅度。

**C. 对 central question 的当前回答（可检验、分层）：**
1. **已识别共享部分：**至少相当部分 E–A 共享协方差由同一局部 persistent backbone-neighborhood 几何解释（B+G 去除约三分之二线性共享方差；G-only 残差仍正）。因此原“两独立表示发现共同信号”应改为“**共享 backbone geometry sensitivity + 较小额外共享成分**”。
2. **SLAE 确有能力检测 ENS 不可见的信息：**sidechain-only 旋转几乎不改变 ENS 输入/输出，却引起 SLAE embedding 巨大位移。所以“SLAE detects beyond backbone”在容量层面已直接证明。
3. **尚不能识别自然数据中 SLAE-specific A 的来源：**A 对 G 后的残差方差大，但和外/内手工环境、自身侧链形状、以及该探针敏感幅度均无强关联；候选解释：(a) 更精确的方向性/芳香 packing/H-bond/静电/溶剂化化学环境（SLAE Rosetta energy supervision 对应），(b) 五个 G scalar 未捕获的非线性 backbone 环境（SLAE 也接收 backbone 原子），(c) SLAE 自身的表示噪声/训练偏置。
4. **下一步核心设计：**将 `A⊥B,G`（最好 cross-fitted/held-out 预测 G，避免 in-sample 过头）作为 SLAE-specific 目标；预注册候选化学轴与真实局部扰动——优先**单残基或少残基局部**侧链旋转/原子类型改变，而非全蛋白同时120°大扰动（当前探针混入邻居响应且非物理 steric），对每位点独立测响应并检验是否预测自然 A⊥G；更丰富方向性/能量环境描述；用独立 DHFR MD/held-out蛋白做真正外样本复核。只有 A⊥G 在独立样本与预注册化学敏感度稳定相关，才可称 SLAE 检测到超出 ENS 可及 backbone 几何的真实化学信息。Tier0 explanatory，合成探针非自由能/功能/机制。

## 2. 旧数据能回答 vs 不能回答

**能（已有统计支持）**
- 两表示存在中等强度、跨三酶、经 token 调整后仍正的连续残差正相关（测量层）。
- 修正后残差与常规 RMSF/χ1/RSA/raw φψ 不等价；但残差并非纯物理、token 边界有贡献。
- 结构与组成：ENS-only helix-rich；SLAE-only/both coil-rich；SLAE-only 名义带电富集；这些是描述性结构差异。
- 螺旋整体 token 更不稳定，helical ENS-only 点估计较稳；token–残差耦合通用。
- 时间分歧大、区域依赖；非重叠敏感性保留定性；无普适单向 lead。
- 多个早期机制候选被对照/校正解释或撤回。

**不能（旧数据永远不能单独判定）**
- 因果方向/功能意义/机制/治疗靶点。
- 编码器结构偏置 vs 真实物理模态差异（缺替代 checkpoint/扰动/独立数据）。
- 三酶以外的普遍性（n=3，选择基于 annotation-rich）。
- DHFR 时间波是否独立复现（需完成新 MD frozen validation）。
- ENSEMBITS/SLAE 预训练数据泄漏/折叠熟悉度对结果的定量影响（仅部分审计/无完整 SLAE overlap map）。
- N8 中 token 不稳定与 C 的重叠方向/因果（同编码器，无法由旧数据分开）；D 的剩余方差是物理互补信号还是表示特异噪声。
- N9 中 token 影子/残余 token 成分的因果方向（同编码器且 E 由 BW_z 构造）；只能确认重叠主要随连续 BW_z，不能把它当独立物理验证。
- N10 中 D 究竟是表示特异敏感/噪声还是未被现有 raw 代理捕捉的真实物理模态；现有旧数据只能设上界（raw 解释很弱），不能区分这三种可能。

## 3. 建议的下一步（旧数据优先）

1. **不再开新外部数据/大规模试验**；把本 memo 的 N1–N7 作为项目总解读基线，所有未来稿/汇报按此表述分级。
2. **如果还要动旧数据**：N8–N10 已把 C/D 与常规结构、token、raw 物理描述符的关系定量化并给出边界：C 主要是 ENS 连续 latent dispersion 的共享读数（另有小量 token-shadow/raw mobility 成分），D 在现有 raw descriptors 下基本不可解释且跨蛋白不能泛化。继续在这批旧残基上做特征组合/亚组钓鱼的边际收益很低，容易过拟合；更值得的是把 N1–N10 沉淀成清晰的 methods/results 叙事，或等独立 MD/真正的新数据/替代表示来回答剩余机制问题。
3. **等 DHFR 独立 MD 完成**：只按冻结 `dhfr_time_envelopes_v1` 规则跑完整轨迹；单 seed 不够，未完成绝不算验证。MD 的结果无论正负都会直接更新 N4/结论层级。
4. 写作口径：主结论=测量层 moderate shared continuous residual + 表示/结构模态差异的描述；机制、功能、微环境 priming 暂全部留在 Tier 0/待验证或 withdrawn。

## 4. 证据来源（canonical old artifacts）

- `REPORT.md` / `CONCISE_REPORT.md` / `05-analysis/STATUS_REPORT.md`。
- `05-analysis/research_directions_agree_disagree.md`、`research_directions_shortlist.md`。
- `05-analysis/results/slae_panel/cross_model_three_enzymes_report.md`、`cross_model_disagreement_report.md`（§1–§11）、`cross_model_disagreement_summary.json`、`cross_model_temporal_disagreement_summary.json`。
- `sidechain_torsion_audit.md/.json`、`matched_control_reanalysis.md/.json`、`hbond_contact_group_summary.md/.json`、`backbone_geometry_collective_summary.md/.json`、`helix_stratified_representation_summary.md/.json`。
- `05-analysis/frozen_predictions/dhfr_time_envelopes_v1.json`（frozen before validation data；发现集 base commit edcac8c）。
- `05-analysis/discovery_log.md`（append-only 历史含 superseded 行；仅作历史，不复引旧数值）。
