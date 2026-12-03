# Zenodo 提交包

## 1. 本论文（可以直接发）

| 文件 | 用途 |
|:--|:--|
| `metadata_paper.json` | Zenodo deposition metadata（标题／摘要／作者／关键词／许可／版本） |
| `deposit_paper.py` | 建 draft → 上传 PDF → 写 metadata；发布单独一步 |
| `inventory_z_articles.md` | Z 篇现状 ＋ 实测可用的 API 路径与四个坑 |
| `publish_z_batch.py` | Z 篇批量发布（断点续跑，230 篇已发完） |
| `zenodo_dois.csv` | 230 篇的 DOI 对照 |

### 执行（两步，避免误发布）

```bash
cd papers/neutrino_mass/zenodo
python3 deposit_paper.py                 # dry-run：只打印将提交的内容
python3 deposit_paper.py --apply         # 建 draft + 上传 PDF，打印 draft id
python3 deposit_paper.py --publish --id <draft_id>   # 确认后才发布（不可逆）
```

凭据：环境变量 `ZENODO_TOKEN`，或项目既有的 `zenodo_tools/.zenodo_token`。

### 发布前必须改的字段

`metadata_paper.json` 里的 `creators[0].name` 现在是 `AUTHOR_NAME_TO_FILL`。
ORCID 若需要，加在同一条目里：`"orcid": "0000-0000-0000-0000"`。

## 2. Z 篇（230 篇已全部发布）

2026-11-29 完成：原有 159 篇，本次新发 71 篇，合计 **230 / 230**。
逐篇 DOI 见 `zenodo_dois.csv`；本次 71 条的逐条结果见 `publish_log.json`。

```bash
python3 publish_z_batch.py            # 列出待发（断点续跑，已发的不再出现）
python3 publish_z_batch.py --apply    # 真的发（建 draft → 传 PDF → 写元数据 → publish）
```

API 的路径与载荷见 `inventory_z_articles.md` §3（老路径 `/api/depositions` 是 404，
建 draft 用 `POST /api/records`，文件初始化要 JSON 数组、上传要 `octet-stream`，
`PUT draft` 是整体替换且必须带 `publisher`）。

## 3. 为什么脚本不自动 publish

DOI 一旦发布不能删除，只能"tombstone"。Z 篇之间标题相近、编号改过，一旦映射错，
清理成本极高。所以：**建 draft 可以自动，publish 必须人工**。

## 4. 论文 PDF 的来源

`deposit_paper.py` 上传的是 `../mpla/neutrino_mass_mpla.pdf`（MPLA 压缩版，6 页）。
如果要发 10 页的完整版，把脚本里的 `PDF` 指向 `../neutrino_mass_zh_v2.pdf`
（中文）或另做英文完整版。
