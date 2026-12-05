# Chemical Structure Recognition & Self-Correction Suite (v2.1.1)

[![Version](https://img.shields.io/badge/version-2.1.1-blue.svg)](https://github.com/enenhengrusty/chem-structure-recognition)
[![RDKit](https://img.shields.io/badge/RDKit-2023.9%2B-green.svg)](https://www.rdkit.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

面向手写实验笔记与化学结构分析的**自纠错工作流插件（跨平台支持 Windows / macOS / Linux）**：聚焦**高清多视角读图 + RDKit 确定性反向纠偏 + 一步法投料审计与出图 + 自动 MCS 异构体对齐对比 + 静默自然交付**，并支持可选联动 `chemistry` 插件。

---

## 🌟 v2.1 核心特性

1. **分级触发与静默自然交付**
   - 通用化学概念问答直接作答，不触发冗余脚本与画图开销；
   - 具体结构/手写笔记任务在后台静默完成切图、校验与核算，不在最终回复中泄露内部脚本名、流水账步骤或机械来源标签，仅呈现干净的化学结论、内联 PNG 预览图与 SVG 下载链接。
2. **一步法投料表核账与出图（`audit-table --out-dir --render-each`）**
   - 单次调用即可完成：SMILES 价态/芳香氢消毒、SMARTS 官能团识别、`note_mw` 偏差排查（支持水合物/常见盐/游离态 vs 盐型 `FREEBASE_VS_SALT_MATCH` /拓扑差）、`mass_mg`/`mass_g`/`vol_ml`/`vol_ul`/`mmol`/`molarity_M` 统一折算（`purity` 需在 `(0, 1]` 区间，如 `0.95` 表示 95%；`stoich` 表示反应方程计量系数，默认 `1.0`，独立于计划投料当量 `eq`）、限制性试剂自动识别与偏离预警（`limiting_reagent_warning`，并按真实限制性试剂核算理论产量）、100% 理论产量与 $>100\%$ 残余溶剂警示，以及反应式与各物料的 ACS 1996 风格（自适应缩放）PNG+SVG 渲染。
3. **独立 MCS 异构体对齐对比（`compare`）**
   - 自动计算最大公共子结构（MCS）对齐候选分子骨架并高亮差异原子，判定 `IDENTICAL` / `STEREOISOMERS` / `TAUTOMERS` / `ISOMERS` / `DIFFERENT_FORMULA`，输出白底对比网格 PNG+SVG。
4. **可选联动 `chemistry` 插件**
   - `chem_cli.py` 本身**100% 独立运行**；若宿主环境安装了 `chemistry` 插件，可进一步联动：
     - 反应原子守恒 → `verify_atom_conservation.py`
     - IUPAC/手性/双键命名 → `verify_chemical_nomenclature.py` (OPSIN + PubChem)
     - 物性与 GHS 安全 → `pubchem_api.py` & `nist_webbook_fetcher.py`
     - 反应先例与条件 → `precedent_lookup.py` (ORD/USPTO/Google Patents) & 文献检索

---

## 📦 安装与使用

### 1. 环境要求与依赖安装（Python 3.10+）

```bash
git clone https://github.com/enenhengrusty/chem-structure-recognition.git
cd chem-structure-recognition
pip install -r requirements.txt
# 或使用 uv：
# uv pip install -r requirements.txt
```

### 2. 作为 Antigravity 插件安装

Windows PowerShell：
```powershell
git clone https://github.com/enenhengrusty/chem-structure-recognition.git "$env:USERPROFILE\.gemini\config\plugins\chem-structure-recognition"
```

macOS / Linux：
```bash
git clone https://github.com/enenhengrusty/chem-structure-recognition.git "$HOME/.gemini/config/plugins/chem-structure-recognition"
```

（若你使用其他支持 `SKILL.md` 的 Agent，可将 `skills/chem-structure-recognition` 复制到对应 `skills/` 目录即可。）

---

## 🛠️ 核心 CLI 工具 (`skills/chem-structure-recognition/scripts/chem_cli.py`)

支持 6 个子命令，输出标准 UTF-8 JSON：

- **`prep`**：EXIF 自动转正、CLAHE 对比度增强（抑制背面透印）及重叠高清局部切片（`top_half`、`bottom_half`、`quad_*` 或 `--crop` + `--crop-name`）：
  ```bash
  python skills/chem-structure-recognition/scripts/chem_cli.py prep note.jpg --out-dir ./out/prep --enhance
  ```
- **`sanitize`**：RDKit 价态/芳香氢校验、SMARTS 官能团识别、`--note-mw` 反向纠偏（自动匹配结晶水/成盐/游离态 vs 盐型/常见拓扑差）、白底 ACS 1996 **PNG + SVG** 双导出：
  ```bash
  python skills/chem-structure-recognition/scripts/chem_cli.py sanitize "CC(=O)Oc1ccccc1C(=O)O" --note-mw 180.16 --out-dir ./out --name aspirin
  ```
- **`audit-table`**：JSON 批量投料表核账、限制性试剂自动识别/偏离预警、浓度与理论产量计算，支持 `--out-dir` 与 `--render-each` 一步出图：
  ```bash
  python skills/chem-structure-recognition/scripts/chem_cli.py audit-table --json-file table.json --out-dir ./out --render-each --name reaction
  ```
- **`compare`**：多候选结构自动 MCS 对齐、差异原子高亮及异构体关系判定：
  ```bash
  python skills/chem-structure-recognition/scripts/chem_cli.py compare --smiles "Fc1cccc(C(=O)O)c1" "Fc1ccc(C(=O)O)cc1" --labels "3-F" "4-F" --out-dir ./out --name compare
  ```
- **`render-reaction`**：反应式 PNG + SVG 渲染、元素差值核查及常见小分子副产物/氧化还原推断：
  ```bash
  python skills/chem-structure-recognition/scripts/chem_cli.py render-reaction --reactants "Oc1ccccc1C(=O)O" "CC(=O)OC(C)=O" --products "CC(=O)Oc1ccccc1C(=O)O" --out-dir ./out --name rxn
  ```
- **`stoichiometry`**：单步理论产量与 $>100\%$ 残余溶剂/无机盐警示：
  ```bash
  python skills/chem-structure-recognition/scripts/chem_cli.py stoichiometry --mw 180.16 --mmol 10 --actual-g 1.62
  ```

---

## 🧪 运行单元测试

```bash
python -m unittest discover -s tests -p "test_*.py" -v
```

---

## 📁 目录结构

```text
chem-structure-recognition/
├── plugin.json                                      # Antigravity 插件清单
├── README.md                                        # 项目说明与使用指南
├── LICENSE                                          # MIT License
├── requirements.txt                                 # Python 依赖清单
├── pyproject.toml                                   # 项目元数据
├── assets/
│   └── logo.svg                                     # 插件图标
├── rules/
│   └── AGENTS.md                                    # 零幻觉自纠错与静默交付规则
├── skills/
│   └── chem-structure-recognition/
│       ├── SKILL.md                                 # 分级自纠错 SOP 技能文档
│       └── scripts/
│           └── chem_cli.py                          # 核心 RDKit + OpenCV CLI
└── tests/
    └── test_chem_cli.py                             # 单元测试套件
```
