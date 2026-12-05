---
name: chem-structure-recognition
description: 手写实验笔记与非标准化学结构式自纠错工作流（v2.1）：高清局部切片 + RDKit 价态/MW/水合物/游离态反向纠偏 + 一站式投料表审计与反应式出图 + 自动 MCS 异构体对比 + 可选联动 chemistry 插件（PubChem/NIST/OPSIN/ORD/原子守恒）。当用户上传手写化学笔记、反应式、投料表照片，或询问具体化合物结构、SMILES、化学计量核算、物性安全与后处理时使用。
---

# 手写化学实验笔记识别与权威自纠错管线 (v2.1)

核心原则：**“分级按需触发 + 局部高清看图 + 一步法 RDKit 算账出图 + 静默执行与自然交付”**。

---

## 1. 分级触发策略（避免冗余开销）

| 任务类型 | 处理方式 |
|---|---|
| **通用概念问答**（如反应机理通式、教材定义，不涉及具体分子/SMILES/图片/投料表） | 直接用化学专业知识简洁作答，不调用本地脚本或生成冗余图片。 |
| **单分子/SMILES 核验** | 运行 `chem_cli.py sanitize` 校验化合价、分子量（带 `--note-mw`）并输出白底 ACS 1996 PNG+SVG。 |
| **手写实验笔记 / 投料表 / 反应式** | 执行 **3 步精简管线**：`prep` 切图看清 → `audit-table --out-dir --render-each` 一步完成全部核账、限制性试剂检查与 PNG+SVG 出图 → 按需调用 `compare` 或 `chemistry` 插件查证。 |

---

## 2. 四层自纠错与联动架构

1. **第一层：高清预处理与多视角局部读图（`chem_cli.py prep`）**
   - 自动校正 EXIF 与旋转方向，必要时做 CLAHE 对比度增强（`--enhance`，抑制背面透印与浅铅笔痕迹），并生成重叠高清局部切片（`top_half`、`bottom_half`、`quad_*` 或自定义 `--crop` + `--crop-name`）。
   - 必须通过 `read_file` 查看局部高清切片后再确定苯环取代位、杂环原子及表格数字，严禁凭缩略全图盲猜。
2. **第二层：RDKit 确定性校验与 MW 反向纠偏（`sanitize` / `audit-table` / `compare`）**
   - `Chem.SanitizeMol()` 严格锁死价态与芳香杂环隐式氢 `[nH]`。
   - **MW 逆向纠错**：将识别出的 SMILES 核算分子量与笔记手写 `M` 自动比对。支持多片段盐/游离态比对（`FREEBASE_VS_SALT_MATCH`）、常见结晶水/溶剂合物/成盐形态（`·H2O`、`·HCl`、`·TsOH`、`·TFA`、`·DMSO` 等）及常见拓扑差值（`±CH2`、`±H2`、`±O`、`±Br`、`±CF3 vs CH3` 等）。
   - **一步法投料表审计与出图（`audit-table --out-dir ... --render-each`）**：一次调用即可完成限制性试剂自动识别/偏离预警（`limiting_reagent_warning`）、`mass_mg`/`mass_g`/`vol_ml`/`vol_ul`/`mmol`/`molarity_M` 统一折算、理化描述符与 SMARTS 官能团拆解、100% 理论产量与 $>100\%$ 残余溶剂警示，以及反应式和各物料的 PNG+SVG 渲染。
   - **异构体歧义对比（`compare`）**：当手绘存在取代位或手性歧义时（如 `3-F` vs `4-F`），自动计算最大公共子结构（MCS）对齐骨架并高亮差异位点，输出白底对比网格 PNG+SVG。
3. **第三层：可选联动 `chemistry` 插件（权威查证）**
   - `chem_cli.py` 可**完全独立运行**；若宿主环境已安装 `chemistry` 插件（通常位于 `~/.gemini/config/plugins/chemistry/skills`，兼容旧版 `science` 目录），按需调用：
     - 反应原子守恒 → `cheminformatics_reactions/scripts/verify_atom_conservation.py`
     - IUPAC/手性/双键命名 → `rdkit_general/scripts/verify_chemical_nomenclature.py`（OPSIN + PubChem）
     - 物性与 GHS 安全 → `pubchem_database/scripts/pubchem_api.py` & `cheminformatics_core/scripts/nist_webbook_fetcher.py`
     - 反应先例与条件 → `cheminformatics_doc2mol/scripts/precedent_lookup.py`（ORD/USPTO/Google Patents）或文献检索
     - 新分子/基团性质推演（无现成数据时）→ 基于 RDKit 拆解的母核与官能团结合最接近母核常数进行透明推演，严禁编造实测数值。
4. **第四层：静默执行与自然交付**
   - 默认不生成定制 HTML 弹窗；所有分子、反应式及对比图均以**白底 ACS 1996 PNG**（Markdown `![名称](file:///...)` 内联预览）+ **SVG** 矢量文件链接交付。

---

## 3. 工具链速查

本插件脚本路径：`<PLUGIN_DIR>/skills/chem-structure-recognition/scripts/chem_cli.py`
（默认插件安装目录：`~/.gemini/config/plugins/chem-structure-recognition`，Windows 下为 `%USERPROFILE%\.gemini\config\plugins\chem-structure-recognition`）

1. **图片转正与高清切片**：
   ```bash
   python "<PLUGIN_DIR>/skills/chem-structure-recognition/scripts/chem_cli.py" prep "<IMG_PATH>" --out-dir "<SCRATCH_DIR>/prep" --rotate 0 --enhance
   ```
   （横置/倒置改 `--rotate 90|180|270`；局部特写加 `--crop x1,y1,x2,y2 --crop-name region_a`）

2. **单分子校验、MW 反向纠偏与 PNG+SVG 双导出**：
   ```bash
   python "<PLUGIN_DIR>/skills/chem-structure-recognition/scripts/chem_cli.py" sanitize "<SMILES>" --note-mw <NOTE_MW> --out-dir "<ARTIFACT_DIR>" --name "S1"
   ```

3. **一步法投料表核账 + 反应式与各物料出图（推荐优先使用）**：
   ```bash
   python "<PLUGIN_DIR>/skills/chem-structure-recognition/scripts/chem_cli.py" audit-table --json-file "<SCRATCH_DIR>/table.json" --out-dir "<ARTIFACT_DIR>" --render-each --name "reaction"
   ```

4. **异构体/候选结构对齐高亮对比**：
   ```bash
   python "<PLUGIN_DIR>/skills/chem-structure-recognition/scripts/chem_cli.py" compare --smiles "<SMI_A>" "<SMI_B>" --labels "A: 3-F" "B: 4-F" --out-dir "<ARTIFACT_DIR>" --name "compare"
   ```

5. **反应式独立渲染与元素差值速查**：
   ```bash
   python "<PLUGIN_DIR>/skills/chem-structure-recognition/scripts/chem_cli.py" render-reaction --reactants "<S1>" "<S2>" --products "<P>" --out-dir "<ARTIFACT_DIR>" --name "reaction"
   ```

### 联动 `chemistry` 插件常用命令（`<CHEM_PLUGIN_DIR>` 默认为 `~/.gemini/config/plugins/chemistry/skills`）

- **反应原子守恒核查**：
  ```bash
  python "<CHEM_PLUGIN_DIR>/cheminformatics_reactions/scripts/verify_atom_conservation.py" --precursor "<S1>" "<S2>" --product "<P>" --byproducts "2*H2O" "smiles:CN(C)" --strict-hydrogen --json
  ```
- **PubChem 身份/性质/GHS 安全（`uv run`）**：
  ```bash
  uv run "<CHEM_PLUGIN_DIR>/pubchem_database/scripts/pubchem_api.py" resolve --name "<NAME>" --output "<SCRATCH_DIR>/pubchem.json"
  uv run "<CHEM_PLUGIN_DIR>/pubchem_database/scripts/pubchem_api.py" safety --cid <CID> --output "<SCRATCH_DIR>/safety.json"
  ```
- **NIST WebBook 实测沸点/熔点/热化学（`uv run`）**：
  ```bash
  uv run "<CHEM_PLUGIN_DIR>/cheminformatics_core/scripts/nist_webbook_fetcher.py" --smiles "<SMILES>" --output-json "<SCRATCH_DIR>/nist.json"
  ```
- **IUPAC 命名与立体化学校验（`uv run`）**：
  ```bash
  uv run "<CHEM_PLUGIN_DIR>/rdkit_general/scripts/verify_chemical_nomenclature.py" --smiles "<SMILES>" --claimed_name "<IUPAC_NAME>" --json
  ```
- **反应先例检索（ORD / USPTO / Google Patents，`uv run`）**：
  ```bash
  uv run "<CHEM_PLUGIN_DIR>/cheminformatics_doc2mol/scripts/precedent_lookup.py" --reactants "<S1>" "<S2>" --product "<P>" --api all --output-json "<SCRATCH_DIR>/precedents.json"
  ```

---

## 4. 输出与表达规范（减少提示词痕迹）

1. **过程静默**：工具调用、切图、RDKit 校验和数据库查询全部在后台静默完成。**不要**在最终回复中复述“第一步/第二步”“正在调用 `chem_cli.py`”“已通过 `Chem.SanitizeMol` 校验”“根据协议规则”等内部流水账或提示词元信息（除非用户主动询问实现细节）。
2. **自然表达**：**不要**输出 `[RDKit 实算]`、`[PubChem/NIST/OPSIN 实测或校验]`、`[基于基团的推演]` 这类机械标签。直接给出准确的化学结论、数据与结构图；仅在引用外部数据库实测值时以自然括号简注（如 `(PubChem)`、`(NIST)`），或在缺乏文献数据时用自然语言说明为基于官能团的推演。
3. **交付结构**：直接结论 → 内联 PNG 预览图（`![名称](file:///.../name.png)`）及 `.svg` 下载链接 → 精炼的投料核对/物性表（如有）→ 切实可执行的后处理、TLC 展开剂或安全避坑建议。
