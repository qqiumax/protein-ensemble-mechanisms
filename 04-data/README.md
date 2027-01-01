# 04-data — 数据、来源、命令与哈希

> 更新：2027-01-01（Asia/Shanghai），S4 进行中。原始公共数据只读保存；派生数组/结果不覆盖 raw。

## 1. 数据源与许可

| 数据 | 来源 | 用途 | 许可/注意 |
|---|---|---|---|
| ATLAS v2 main dataset，protein 归档 | https://www.dsimb.inserm.fr/ATLAS/ ，REST `https://www.dsimb.inserm.fr/ATLAS/api/ATLAS/protein/{chain}` | 天然全原子、已对齐、protein-only 100 ns 轨迹，每条链 R1–R3 | CC-BY-NC 4.0，仅非商业学术、署名；归档不含显式水/配体，不能做水入侵/配体结合态结论 |
| ATLAS 分发 metadata `2024_11_18_ATLAS_info.tsv` | sibling `microenv-precursor-transitions/04-data/raw/atlas/metadata/`（上游 ATLAS 分发） | 选蛋白、长度/折叠/功能名背景；不作为信号输入 | 只读复用；选择脚本与 csv 已登记 |
| SLAE public inference release v0.1 | https://github.com/ProteinDesignLab/SLAE ；本地 sibling `tools/SLAE`，commit `d7e86cb0d0ceef732fd6a1f2ddbd0a922f4ab841` | 预实验 all-atom 残基嵌入（H2 探索备用） | base `checkpoints/autoencoder.ckpt` 882,525,854 B；旧项目 SHA256 已验证；敏感于嵌入范数/柔性 |
| ENSEMBITS release | https://github.com/OliverLaboratory/Ensembits ；本地 sibling `tools/Ensembits_release`，commit `138702d66f3791a62c848a0955d82704459e639b` | 主表示：局部构象集合 tokenizer | 报告 checkpoint `ckpt/bioemu_cath_misato_lam10`；MIT；输入只 N/CA/C，无序列/侧链/显式时间顺序 |

## 2. 预实验继承数据（pilot，仅方法开发）

原始 ATLAS 四个 pilot 归档（`1utg_A`,`2qev_A`,`3mx7_A`,`4xo1_A`）已在 sibling `microenv-precursor-transitions/04-data/raw/atlas/` 校验并解压；本项目只读复用其中的 `2qev_A`、`3mx7_A`。本项目自己的派生：

- `04-data/derived/pilot_backbone/`：6 复本 × 1.0–9.9 ns 的 90 帧 N/CA/C（Å），`extraction_qc.json`。
- `04-data/derived/pilot_backbone_splits/`：上述的奇/偶 45 帧半集。
- `04-data/derived/pilot_backbone_full100/`：6 复本 × t=1..100 ns 每 1 ns 共 100 帧 N/CA/C，附时间向量。
- `04-data/derived/inherited_extra/`：**独立补充探索样本** `1utg_A`（70 aa）与 `4xo1_A`（60 aa）各 R1–R3 的 P100 N/CA/C、resnames/resids、每链 extraction QC。来自 sibling 已校验 ATLAS 原始归档，只读复用；这两条曾被旧项目因高柔性/稳定性问题排除出事件分析，因此本项目只把它们当探索性外部样本，不代表 24 蛋白确证队列。token/连续隐空间结果在 `05-analysis/results/inherited_extra_scan/`。
- 已有 SLAE 基线嵌入仍位于 sibling `05-analysis/results/embeddings/`；本项目只读了 2qev_A/3mx7_A R1–R3 的 `__baseline__base.npz`，未写 sibling。
- 预实验脚本与结果：`05-analysis/pilot_2027-01-01/`；试过/看到什么见 `05-analysis/discovery_log.md`。

## 3. S4 探索面板（metadata-only，已冻结）

- 选择脚本：`04-data/select_exploration_panel.py`（SHA256 `6aa500d56f74adc60478a8b1f6b6f029adba183f719d086c3abeedd5b5c69125`）。
- 结果：`04-data/selected_panel.csv`（已 `rcp manifest add`）。
- **24 条链，总长度 3392 aa，平均 141.3 aa，范围 100–184 aa。** 排除 pilot；只根据 ATLAS metadata 的蛋白名/长度/折叠/contact 标志选，优先有明确催化/结合注释的酶与结合蛋白，覆盖多种 CATH 架构（3-Layer sandwich、Roll、α-β complex、Orthogonal/Up-down bundle 等）。列表在看任何新蛋白表示输出前固定。
- 链（按 panel_rank）：`3dau_A`(DHFR), `7rsa_A`(RNase A), `2pu9_A`, `1huf_A`, `2x8w_A`, `1t9i_B`, `1btk_A`, `2au7_A`, `3hvv_A`, `1o4k_A`, `3kz7_A`, `1gqv_A`, `2end_A`, `1rlk_A`, `2jdd_A`, `1o1x_A`, `2z0x_A`, `2j6a_A`, `5opz_A`, `1v30_A`, `2w9y_A`, `2xrh_A`, `1rss_A`, `2y44_A`。
- **注意：** 名字/metadata 仅用于选样，实际轨迹从 ATLAS 下载后需再次核对拓扑、残基号、序列与长度；contact_ligand 是晶体来源 metadata，不代表 protein-only 轨迹里有配体。

## 4. 下载与校验

- 单流 curl 对 ATLAS 极慢（约 7–14 KB/s，且 16 个并发长连接会先长时间缓冲）；已中止，无残留 curl 进程。
- 采用本项目 `04-data/tools/resumable_range_download.py`：每条连接请求一个 4 MB Range，支持从部分块续传、超时重试、逐块校验长度、组装后计算 SHA256 并写 `.sha256`。
- 前三个归档（`3dau_A`、`7rsa_A`、`2pu9_A`）均已下载/组装/CRC/解压/P100 QC 通过并完成基础信号扫描；状态见末尾“下载台账”和 `.rcp/manifest.json`。其余 21 条按 panel_rank 依次获取，不因信号输出改变队列。

### 下载台账

| PDB | 归档字节数 | 本地状态 | SHA256 |
|---|---:|---|---|
| 3dau_A | 351,623,997 | **已完成**：84/84 分块组装，ZIP CRC/testzip 通过；解压到 `raw/atlas/extracted/3dau_A/`；P100 N/CA/C 提取到 `derived/panel_backbone/`，三复本形状 (100,159,3,3) | `f5ad346eac8442e9ab07146c03a91ae71fa2ffc24fc9d6d3cf207823f1b1087f` |
| 7rsa_A | 261,874,356 | **已完成**：63/63 分块组装，ZIP CRC/testzip 通过；解压到 `raw/atlas/extracted/7rsa_A/`；P100 N/CA/C 提取到 `derived/panel_backbone/`，三复本形状 (100,124,3,3) | `abcf28d272dc0dbd5babb6db95bf9c4c250a5eaa9f45d75b209abe8762d508c8` |
| 2pu9_A | 241,632,588 | **已完成基础分析**：58/58 分块组装，ZIP CRC/testzip 通过；解压到 `raw/atlas/extracted/2pu9_A/`；P100提取到 `derived/panel_backbone/`，三复本形状(100,110,3,3)；已完成L0–L2扫描、连续latent与常规协变量残差 | `81570429321a889a45fe13f7ebee67f41337138ea3477459639a33d37e1add2d` |

## 5. 计划中的派生（S4/S5，尚不代表已有结果）

- `04-data/derived/backbone/<chain>_R{1,2,3}_100ns_p100_bb.npy`：`(100,L,3,3)` Å，t=1..100 ns；
- `04-data/derived/physical/` 或分析结果表：全帧 φ/ψ、χ1/χ2、SASA、接触、RMSF；
- token 原始输出与 provenance 归 `05-analysis/results/` 或项目 data-derived 约定位置，脚本在 `05-analysis/scripts/`；所有结果行先落表再解释。

## 6. 软件版本（本机实测）

- Python 3.12.10；NumPy 1.26.4；pandas/scipy 可用；mdtraj 1.11.2；PyTorch 2.7.1+cu118；CUDA 可用，RTX 3060 Laptop 6 GB。
- ENSEMBITS tokenization 在 base Python 已实测可运行；SLAE 在 sibling `tools/venv_slae/Scripts/python.exe` 运行。
