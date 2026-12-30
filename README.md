# Beinengda Metabolic & Aging AI4S Platform

**贝能达医养康研究院（Beinengda Institute of Medicine, Wellness & Longevity）**  
面向健康老龄化与代谢慢病的 **AMPK / SIRT1 双靶点天然产物与高类药性小分子调节剂** 纯计算 AI4S 发现平台。

> 视觉与图表规范：白红学术配色（背景 `#FFFFFF` / 主色 `#C8102E` / 深红 `#8B0018` / 炭黑 `#222222`）。

---

## 项目亮点

- **核实的人源双靶点数据基座**：实时核实 ChEMBL 人源 **AMPK**（`CHEMBL2096907` / `CHEMBL2111345` / `CHEMBL4045` / `CHEMBL2116`，合计 **18,899** 条活性记录）与 **SIRT1**（`CHEMBL4506`，**3,684** 条活性记录），并绑定 8 个高分辨 RCSB PDB 共晶结构（`5ISO`, `6B1U`, `6C9F`, `4CFE`, `4KXQ`, `4ZZI`, `4ZZJ`, `5BTR`）。
- **防泄漏双靶点 Baseline 与协同打分**：基于 **Bemis-Murcko 骨架划分**训练 AMPK/SIRT1 分类与回归双任务模型，采用谐波均值协同打分（奖励双靶点均衡激活）融合 **QED / SA / PAINS / Brenk / Lipinski** 药物化学过滤。
- **天然产物骨架富集分析**：内置 10 类抗衰老与代谢调节代表性天然产物及药效团 SMARTS，通过 Fisher 精确检验定量评估高分候选中的天然产物骨架富集效应。
- **云端优先算力架构**：本地仅运行轻量 API 核实与 `pytest` 单元测试；全量拉取、训练与出图全部托管在 GitHub Actions（`.github/workflows/stage1_cloud_baseline.yml`）。

---

## 目录结构

```text
beinengda-metabolic-aging-ai4s/
├── README.md
├── RESEARCH_PLAN.md                        # 贝能达医养康研究院课题立项与三阶段路线图
├── pyproject.toml
├── requirements.txt
├── config/
│   └── targets.yaml                        # 核实后的 AMPK/SIRT1 ChEMBL ID、PDB 共晶配体与筛选阈值
├── src/beinengda_aging/
│   ├── config.py                           # 配置加载与白红学术配色规范
│   ├── data/
│   │   ├── chembl_fetcher.py               # ChEMBL REST API 分页拉取、去盐标准化与 pActivity 聚合
│   │   └── pdb_metadata.py                 # RCSB PDB 分辨率与非聚合物共晶配体核实
│   ├── features/
│   │   └── descriptors.py                  # Morgan 指纹、理化描述符、QED、SA、PAINS/Brenk 过滤
│   ├── models/
│   │   ├── scaffold_split.py               # Bemis-Murcko 骨架划分（防结构泄漏）
│   │   └── dual_target_baseline.py         # 双靶点随机森林 Baseline 与谐波协同打分器
│   └── analysis/
│       ├── np_enrichment.py                # 10 类天然产物骨架匹配与 Fisher 精确富集检验
│       └── visualization.py                # 白红学术配色 (#FFFFFF / #C8102E) 300 DPI 出图
├── scripts/
│   ├── 01_fetch_chembl_pdb.py              # Step 1: ChEMBL/PDB 数据拉取与清洗（支持 --smoke-test）
│   └── 02_train_dual_baseline.py           # Step 2: 双靶点训练、协同排序、NP 富集与出图
├── tests/                                  # 轻量本地单元测试（覆盖清洗、过滤、骨架划分、协同与富集）
└── .github/workflows/
    └── stage1_cloud_baseline.yml           # GitHub Actions Stage 1 云端全量流水线
```

---

## 本地快速验证（轻量单元测试）

```bash
pip install -r requirements.txt
pip install -e .
pytest -v
```

如需本地快速冒烟测试 API 与完整流程（每个靶点仅拉取 120 条记录）：

```bash
python scripts/01_fetch_chembl_pdb.py --smoke-test
python scripts/02_train_dual_baseline.py --n-estimators 100
```

## 云端全量运行（GitHub Actions）

将仓库推送至 GitHub 后，进入 **Actions → Stage 1 Cloud Baseline (AMPK/SIRT1 AI4S) → Run workflow**：
- 默认 `smoke_test=false`、`n_estimators=400`，云端 runner 将自动完成：
  1. 单元测试校验；
  2. 全量拉取并清洗 AMPK（4 个主力 ChEMBL ID）与 SIRT1（`CHEMBL4506`）数据，复核 8 个 PDB 晶体结构元数据；
  3. 骨架划分训练双靶点 Baseline、生成 Top 50 洁净候选表、天然产物骨架富集统计表及白红学术图表；
  4. 自动打包上传 Artifact：`beinengda-ampk-sirt1-stage1-artifacts`。

---

## 版权与署名

© 2026 **贝能达医养康研究院（Beinengda Institute of Medicine, Wellness & Longevity）**。详细研究方案请参阅 [RESEARCH_PLAN.md](./RESEARCH_PLAN.md)。
