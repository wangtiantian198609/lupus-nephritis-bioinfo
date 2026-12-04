# GitHub + Zenodo 上线清单（中文，内部用）

本文件是**上传前操作清单**，不属于论文档案，随仓库一起公开也无妨；如不愿公开可在正式 publish 前删除。

---

## 一、必须复制进仓库的内容

| 源位置 | 复制到 | 说明 |
|---|---|---|
| `F:/2026.8.16起博士课题返工/scripts_reproducible/*.R`、`*.py` | `scripts_reproducible/` | 53 个 R + 39 个 Python（共 92 个，2026-12-03 实测）；现有中文 `README.md` 一并带入时**改名为 `README_CN.md`**（避免与英文 README 冲突） |
| `F:/2026.8.16起博士课题返工/repro_smoke/*.csv`、`*.txt` | `results_key_csv/` | 全部为小文件（目录共 30 KB），可直接入包 |
| **旧工作区正本** `C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59/训练集55例_5折CV严格无泄露结果.csv` | `results_key_csv/train55_5foldCV_results.csv` | ⚠️ **唯一正本**。已用 `cmp` 验证与 `repro_smoke/train55_5foldCV_results.csv` 字节一致（2026-10-19 复验通过）。F 盘项目树下目前**无副本**，务必在删除旧工作区前取回 |
| 各补充表的 csv 源（疾病特异性 45 项、112 项临床关联、363 DEG、268 池、LASSO 系数、RF Top20、簇→谱系映射） | `supplementary_tables/` | 与 Additional file 2 的 Table S15–S21 一一对应 |

---

## 二、禁止入包的内容

| 对象 | 原因 |
|---|---|
| `C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59/训练集55例_5折CV结果.csv` | **废弃旧运行**（13/17/12/14/10），与严格无泄露版混淆会误导读者 |
| 所有 >10 MB 中间体：`AMP_SLE_seurat_with_scores.rds`、`cellchat_21cluster.rds`、`sc_tf_aucell_activity.csv`、`disease_GSE*.csv`、`GSE127797_GPL24299_41LNglom_expr*.csv` 等 | 原始/中间数据一律不入包，GEO 原始数据请在 `data/README_DATA.md` 指向下载来源 |
| `__pycache__/`、`*.pyc` | 构建产物 |
| `59a–64` 系列探索性脚本中的临时 json/report | 可选：保留脚本本体即可，临时 json 可删（已在 `.gitignore` 建议清单中） |
| 含患者姓名、单位、基金项目信息的文件 | 隐私与未公开信息的边界 |

---

## 三、上传前检查项

1. **绝对路径扫描（2026-12-03 实测修订）**：原「应为空」不成立——92 个脚本中 55 个（73 行）含开发机路径（逐文件清单见 `docs/path_audit_20261203.md`）。为保持与已发表分析字节一致，脚本原样入包并在 README 主动披露；运行时须显式传入 `<BASE>` 并按需替换硬编码前缀。如决定脱敏，须逐脚本重跑验证后方可发布。
2. **中文路径依赖**：R 脚本只允许写 ASCII 文件名；中文产物由 `99_rename_outputs.py` 生成。
3. **README 占位符已替换**：全文搜 `【`，必须把下列替换掉——作者、稿件标题、年份、Zenodo DOI、仓库名。
4. **`CITATION.cff`** 的 `authors`、`title`、`doi`、`abstract`、`license` 字段已填。
5. **`LICENSE`** 的版权行年份与姓名已填（如改用 CC-BY 4.0 需同步改 README 第 8 节）。
6. `.gitignore` 已生效，且本地检查 `git status --porcelain` 无 >10 MB 文件待提交（GitHub 单文件上限 100 MB，仓库建议 <1 GB）。

---

## 四、GitHub 建立仓库（一次性）

```bash
cd F:/2026.8.16起博士课题返工/github_repo_P1_LN_signature
git init
git add .
git commit -m "Initial release: LN 268-gene signature reproducible pipeline"
git branch -M main
git remote add origin https://github.com/<用户名>/<仓库名>.git   # 先在网页端建空仓库（不要勾 README/LICENSE）
git push -u origin main
```

建仓时建议：**Public**（Zenodo 归档要求公开仓库才能抓取）+ 描述填 manuscript companion 一句 + Topics 填 `lupus-nephritis, transcriptomics, disease-specificity, WGCNA, reproducible-research`。

---

## 五、Zenodo 取 DOI（给 GitHub 仓库）

1. 访问 `https://zenodo.org` → 用 GitHub 账号登录（Allow 授权）；
2. 右上角 **Upload → Connect GitHub**（或直接 `https://zenodo.org/account/settings/github/` 开启仓库同步开关）；
3. 在 **GitHub 页面**里对目标仓库点击 **Make a release** → 版本号填 `v1.0.0`，标题与描述写清稿件对应关系；
4. Zenodo 自动生成**版本 DOI**（指向 `v1.0.0` 的确切文件）与概念 DOI（永远指向最新版）。按 Zenodo 官方现行指引，**投稿与引用一律使用版本 DOI**，以保证读者取得审稿时所用的那一份代码；概念 DOI 仅在需要指代「持续演进的对象」时使用；
5. 在 Zenodo 该条目的 **Metadata** 里补：License 选 `MIT`、Related work 填 `isSupplementTo` 并附稿件标题。

---

## 六、回填 Declarations

拿到**版本 DOI 与 GitHub URL** 后，不必手工逐处替换：在主论文目录运行

```bash
python finalize_code_availability_v1.py --github-url <URL> --zenodo-doi <版本DOI> --author "<作者姓名>" --orcid <ORCID> --git-name "<git 姓名>" --git-email <git 邮箱> --apply
```

脚本会一次性回填四份定稿 + Declarations 草稿 + README/CITATION.cff/LICENSE，把时态切换为已发布口径，重灌 4 份 docx 并完成 commit / tag v1.0.0。

---

## 七、时间节奏建议

GitHub 建仓与 Zenodo 授权**先于投稿完成**（约 30 分钟），DOI 一旦生成即回填 Declarations；若投审稿进展到修回阶段才建仓，也来得及，但可能出现审稿人要求「评审期提供代码」的被动局面，故建议尽早。
