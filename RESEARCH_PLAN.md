# 贝能达医养康研究院 · 慢病与健康老龄化 AI4S 课题立项与研究计划

> **归属机构**：贝能达医养康研究院（Beinengda Institute of Medicine, Wellness & Longevity）  
> **课题编号**：BND-AI4S-2026-C01  
> **课题方向**：面向健康老龄化与代谢慢病的 **AMPK / SIRT1 双靶点天然产物与高类药性小分子调节剂** 纯计算 AI4S 发现平台  
> **视觉与出版规范**：白红学术配色标准（纯白底色 `#FFFFFF` / 学术主红 `#C8102E` / 深红强调 `#8B0018` / 炭黑文字 `#222222`）

---

## 1. 科学背景与「医养康」战略定位

代谢综合征、2 型糖尿病、非酒精性脂肪肝（MASLD）与衰老相关机能退化共享核心分子枢纽——**AMPK–SIRT1 能量代谢与长寿信号轴**：
- **AMPK（AMP-activated protein kinase）**：细胞能量稳态总开关，其 α/β 亚基交界处的 **ADaM（Allosteric Drug and Metabolite）别构激活口袋** 可结合小分子激动剂，促进脂肪酸氧化、自噬激活、改善胰岛素敏感性并抑制慢性低度炎症。
- **SIRT1（NAD⁺-dependent protein deacetylase sirtuin-1）**：经典长寿去乙酰化酶，受 **STACs（Sirtuin-Activating Compounds，如天然二苯乙烯类白藜芦醇及合成激动剂 4TQ）** 别构激活后，与 AMPK 形成正向级联放大回路（AMPK 提升细胞内 NAD⁺/NADH 比值激活 SIRT1；SIRT1 去乙酰化 LKB1 反过来激活 AMPK）。

围绕「**医养康**」（临床慢病防治 + 营养功能干预 + 主动健康长寿）的定位，本课题以**纯计算 AI4S（AI for Science）**范式，打通「公开活性数据清洗 → 骨架防泄漏双靶点预测 → 类药性与毒理结构警报过滤 → 天然产物骨架富集 → 结构对接与分子动力学验证」全链路，系统挖掘兼具高安全性、可及性与双靶点协同潜力的天然产物衍生物及类药性先导化合物。

---

## 2. 公开数据库实时核实结果

课题立项阶段已通过 ChEMBL REST API 与 RCSB PDB REST API 实时核实以下人源靶点数据规模与结构基础：

### 2.1 ChEMBL 人源生物活性数据库核实（Homo sapiens）

| 靶点组 | ChEMBL ID | 靶点名称与类型 | 原始活性记录数 | 有效 pChEMBL 记录 | EC50 记录 | IC50 记录 |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: |
| **AMPK** | `CHEMBL2096907` | AMP-activated protein kinase, AMPK (`PROTEIN COMPLEX GROUP`) | 12,296 | 406 | 298 | 304 |
| **AMPK** | `CHEMBL2111345` | AMPK α1/β1/γ1 (`PROTEIN COMPLEX`) | 974 | 180 | 137 | 22 |
| **AMPK** | `CHEMBL4045` | AMPK catalytic subunit α1 / PRKAA1 (`SINGLE PROTEIN`) | 2,711 | 463 | 22 | 91 |
| **AMPK** | `CHEMBL2116` | AMPK catalytic subunit α2 / PRKAA2 (`SINGLE PROTEIN`) | 2,918 | 198 | 519 | 35 |
| **AMPK 汇总** | **4 个主力 ID** | **人源 AMPK 全复合物 + α1/α2 催化亚基** | **18,899** | **1,247** | **976** | **452** |
| **SIRT1** | `CHEMBL4506` | NAD-dependent protein deacetylase sirtuin-1 (`SINGLE PROTEIN`) | **3,684** | **928** | **70** | **1,290** |

> **数据质量说明**：AMPK 与 SIRT1 合计拥有 **22,583 条** 公开人源生物活性记录（含 2,175 条标准化 `pChEMBL` 数值记录），足以支撑严格的 Bemis-Murcko 骨架划分与多模型交叉验证。

### 2.2 RCSB PDB 代表性高分辨晶体结构核实

| 靶点 | PDB ID | 分辨率 (Å) | 发布日期 | 关键共晶配体（RCSB Comp ID） | 结构生物学意义 |
| :--- | :--- | ---: | :--- | :--- | :--- |
| **AMPK** | `5ISO` | 2.63 | 2017-03-29 | `992` (Compound 991), `AMP`, `STU` | 最高分辨之一的全长人源 AMPK + ADaM 别构激动剂复合物 |
| **AMPK** | `6B1U` | 2.77 | 2018-04-25 | `CG7` (SC4), `AMP`, `STU` | 全长 α2β1γ1 亚型 + 强效 ADaM 激动剂 SC4 |
| **AMPK** | `6C9F` | 2.92 | 2018-11-28 | `R34` (R734), `AMP`, `STU` | 药理学激动剂 R734 结合模式 |
| **AMPK** | `4CFE` | 3.02 | 2013-12-25 | `992` (Compound 991), `AMP`, `STU` | 经典全长人源 AMPK 别构激活参考结构 |
| **SIRT1** | `4KXQ` | 1.85 | 2013-10-23 | `APR` (ADP-ribose) | 1.85 Å 超高分辨 SIRT1 闭合催化态结构 |
| **SIRT1** | `4ZZI` | 2.73 | 2015-07-15 | `4TQ` (STAC-1), `1NS` | STAC 别构激动剂 + 抑制剂三元复合物 |
| **SIRT1** | `4ZZJ` | 2.74 | 2015-07-15 | `4TQ` (STAC-1), `CNA` (Carba-NAD) | STAC 别构激动剂 + 底物模拟物活性构象 |
| **SIRT1** | `5BTR` | 3.20 | 2015-07-08 | `STL` (Resveratrol 白藜芦醇) | 天然产物二苯乙烯类激动剂经典共晶结构 |

---

## 3. 分阶段研究路线图（全云端重计算架构）

> **算力工程原则**：本地仅保留轻量 API 核实、代码开发与单元测试；所有全量数据拉取、模型训练、分子对接与动力学模拟均托管于 **GitHub Actions 云端流水线**（及后续云端 GPU/HPC 节点）自动执行并归档可复现产物。

### Stage 1：双靶点数据基座与 Baseline 协同筛选（当前阶段）
1. **自动化数据拉取与标准化**：通过 `scripts/01_fetch_chembl_pdb.py` 在云端拉取 AMPK（4 个主力 ID）与 SIRT1（`CHEMBL4506`）全量活性记录，执行去盐、最大有机片段保留、电荷中和、Canonical SMILES 去重及 `pActivity` 中位数聚合。
2. **严格防泄漏验证**：采用 **Bemis-Murcko 骨架划分（70% / 15% / 15%）**，构建 Morgan 指纹（2048-bit, radius=2）随机森林分类与回归双任务 Baseline，输出 ROC-AUC、PR-AUC、RMSE 与 R²。
3. **多靶点协同打分与药物化学过滤**：
   - 构建双靶点谐波协同评分函数：
     $$S_{\text{dual}} = \mathbb{I}_{\text{clean}} \cdot \left(0.45 \cdot \frac{2 P_{\text{AMPK}} P_{\text{SIRT1}}}{P_{\text{AMPK}} + P_{\text{SIRT1}}} + 0.20 \cdot \frac{P_{\text{AMPK}} + P_{\text{SIRT1}}}{2} + 0.20 \cdot \text{QED} + 0.15 \cdot \frac{10 - \text{SA}}{9}\right)$$
   - 对未通过 PAINS / Brenk / Lipinski / QED≥0.40 / SA≤5.0 标准的候选分子施加 0.5× 惩罚并独立标注。
4. **天然产物骨架富集分析**：基于 10 类健康老龄化代表性天然产物及药效团 SMARTS（二苯乙烯类、黄酮/色原酮类、儿茶素类、小檗碱类、香豆素类、呫吨酮类、姜黄素类、酚酸类、苯并咪唑类、噻吩并吡啶酮类），采用单尾 Fisher 精确检验计算 Top 15% 候选分子中的富集倍数（EF）与显著性 $p$ 值。
5. **白红学术可视化**：自动输出 `dual_target_synergy_landscape.png` 与 `np_scaffold_enrichment.png`（300 DPI，白底 `#FFFFFF` + 贝能达学术红 `#C8102E`）。

### Stage 2：外部天然产物库虚拟筛选与深度表征升级（下一步云端推进）
- 引入公开天然产物库（COCONUT / NPASS / ZINC Natural Products 子集，优先聚焦药食同源与常见膳食多酚/生物碱）进行双靶点协同虚拟筛选；
- 升级模型架构：引入 ChemBERTa / MPNN 图神经网络与梯度提升树集成，并结合 **Conformal Prediction** 提供不确定度区间；
- 增加 ADMET（Caco-2 渗透性、hERG 心脏毒性、CYP450 抑制、肝毒性）多维安全过滤。

### Stage 3：双靶点结构对接（ADaM + STACs）与分子动力学验证
- 基于核实的 `5ISO` / `6B1U`（AMPK ADaM 口袋）与 `4ZZJ` / `5BTR`（SIRT1 STACs 口袋）开展 AutoDock Vina / GNINA 批处理结构对接与红对接（Redocking RMSD < 2.0 Å）验证；
- 对 Top 10 双靶点天然产物候选分子开展云端 GPU 分子动力学（OpenMM/GROMACS, 100 ns）与 MM/GBSA 结合自由能分解；
- 形成面向 *Journal of Chemical Information and Modeling (JCIM)* / *Briefings in Bioinformatics* / *Phytomedicine* 的完整计算论文初稿与开源数据包。

---

## 4. 预期产出物
- 开源可复现代码库与 GitHub Actions 自动化科研流水线；
- 标准化人源 AMPK / SIRT1 双靶点基准数据集与骨架划分评估报告；
- Top 50 高类药性、零 PAINS/Brenk 警报的双靶点天然产物/小分子候选清单；
- 贝能达医养康研究院标准白红学术图表集与学术论文手稿。
