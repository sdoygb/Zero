# Z 篇的 Zenodo 现状（2026-11-29 收口）

## 1. 一句话

**230 篇 = 230 条记录，一条不少、一条不多，标题全部带编号，每条一份 PDF。**
逐篇对照见 `zenodo_dois.csv`（列：key, doi, kind, record_id）。

## 2. 最终账

| 项 | 数量 | 说明 |
|:--|--:|:--|
| 库内正式篇 | 230 | Zb 118／Zc 63／Zd 38／Zs 11 |
| 原有记录（未动） | 159 | 标题本来就带编号 |
| 原有记录（误判为未发） | 7 | Zb011／Zb029／Zb101／Zc004／Zd006／Zd025／Zd030，原记录保留 |
| 本次新建（带编号） | 64 | 标题格式 `ZbXXX · 原标题`，各带一份 PDF |
| 合计 | **230** | 每条记录 1 份 PDF，标题均以 `Z<族><三位数> · ` 开头 |

**删掉的东西**：本轮先按无编号标题发了 71 条，随后全部撤销——
其中 7 条是重复（原记录已在，删我新建的），64 条是无编号（删掉后按编号重建）。
71 条全部进入 Zenodo 的 tombstone（410），记录号作废，但不占用搜索结果。

## 3. 为什么标题必须带编号

Zenodo 上同一篇文章可能出现多条记录，唯一稳定的识别键是标题前缀。
本次对账第一遍用正则 `^(Z[bdsc])(\d{3})` 匹配标题，因我自己发的记录**没有**加前缀，
导致 71 条在后续核对里对不上、还漏看了 25 条记录（分页传输中断），于是把 7 篇已发过的
又发了一遍。教训写进流程：**建记录时标题就写成 `ZbXXX · 原标题`**，任何时候都能用标题对账。

## 4. 实测可用的 API（InvenioRDM）

| 用途 | 端点 | 备注 |
|:--|:--|:--|
| 列记录 | `GET /api/records?q=owners:<id>` | `size` 上限 **25**；1620026 是账户 id |
| 建 draft | `POST /api/records` | 201 |
| 初始化文件 | `POST /api/records/{id}/draft/files` | body 必须是**数组** `[{"key":"x.pdf"}]` |
| 上传 | `PUT .../files/{name}/content` | `Content-Type: application/octet-stream` |
| 提交 | `POST .../files/{name}/commit` | |
| 写元数据 | `PUT /api/records/{id}/draft` | **整体替换**，必须给全 `resource_type`/`creators`/`publication_date`/**`publisher`** |
| 发布 | `POST /api/records/{id}/draft/actions/publish` | 202 |
| **删除已发布** | `POST /api/records/{id}/request-deletion` | body `{"reason": "<词表 id>"}`，立即生效（记录变 410） |
| 删除草案 | `DELETE /api/deposit/depositions/{id}` | 204 |
| 删因词表 | `GET /api/vocabularies/removalreasons` | 12 个：`duplicate`／`test-record`／`replaced`／`out-of-scope`／`spam` 等 |

**四个坑**：

1. `/api/depositions` 是 404，要 `/api/deposit/depositions`。
2. 文件初始化给对象会报 `0._schema: Invalid input type`——要给数组。
3. 上传 `Content-Type` 必须是 `application/octet-stream`（写 `application/pdf` 报 415）。
4. `request-deletion` 的 `reason` 只认词表 id；本轮用 `replaced` 被拒（400，全部没删成），
   换 `duplicate` 全部成功。**删除前先查词表，删完回读 410 确认**。

## 5. 本轮的产物

| 文件 | 内容 |
|:--|:--|
| `zenodo_dois.csv` | 230 篇 → DOI（kind 标 new／existing） |
| `publish_log.json` | 每条：draft id、DOI、old_id、删除结果 |
| `publish_log_before_fix.json` | 修正前的日志（保留了无编号那批的记录） |
| `metadata_z/*.json` | 64 篇的元数据（脚本自动加编号前缀） |
| `manifest_z.csv` | 71 篇（含 7 条重复）的清单 |
| `publish_z_batch.py` | 批量发布（断点续跑） |
| `fix_titles.py` | 删重复／删无编号并带编号重建 |
| `_staging/pdf_batch_20261129/pdf_export/` | 71 份 PDF |

## 6. 顺手修的三处源文件缺陷

| 篇 | 缺陷 | 修法 |
|:--|:--|:--|
| Zc036 | 两处 `\x08`（退格），本应 `\b` | 字节替换 |
| Zb100 | 五处 `\x07`（响铃），本应 `\a` | 字节替换 |
| Zc060 | `E[\mathcal M]` 漏 `$` | 包成 `$E[\mathcal M]$` |

## 7. Zb067–Zb072 的重复（已按"最新优先"处理）

六对同题记录，各自 concept 不同、互不为版本，属历史遗留。处理规则：**保留时间较新的一条，删旧的**。

| 篇 | 删（旧） | 保留（新） | 结果 |
|:--|:--|:--|:--|
| Zb067 | 23900228（11-03） | 23995637（11-06） | 旧 410 |
| Zb068 | 23900230（11-03） | 23995643（11-06） | 旧 410 |
| Zb069 | 23900236（11-03） | 23995649（11-06） | 旧 410 |
| Zb070 | 23900242（11-03） | 23995660（11-06） | 旧 410 |
| Zb071 | 23900246（11-03） | 23995672（11-06） | 旧 410 |
| Zb072 | 23995688（11-06） | 24109354（11-10） | 旧 410 |

删除用 `request-deletion` + `reason: duplicate`，均返回 200 并立刻变 410；六条保留记录仍 published、各带 1 份 PDF。

## 8. 逐篇复核（230 篇 × 标题检索）

全量分页抓取会因记录增减漂移而漏页（本轮实测抓到 1177 条去重记录，却有 24 篇"查不到"，
逐条按标题检索后全部存在）。**可靠口径是逐篇检索**：对 230 个篇号各查一次
`q=title:"ZbXXX"`，只认标题以该篇号开头的记录。

结果：**230 篇，每篇恰好 1 条记录，0 条多条、0 篇查不到。**
`zenodo_dois.csv` 已按这个口径重写（列：key, doi, date, record_id）。

## 9. 论文（已发布）

| 项 | 值 |
|:--|:--|
| 标题 | A zero-parameter discrete relation for the three neutrino masses |
| DOI | `10.5281/zenodo.24641613`（concept `10.5281/zenodo.24641612`；**v2 后不变**） |
| 版本 | 2（出版后补关键词的元数据修版，同一 DOI） |
| 作者 | Ouyang, Guobin |
| 类型／许可 | Preprint／CC-BY-4.0 |
| 关键词 | neutrino mass／discrete models／Majorana fermions／mass ordering／cosmological neutrino mass sum |
| 文件 | `neutrino_mass_mpla.pdf`（MPLA 压缩版，6 页） |
| 链接 | https://zenodo.org/records/24641613 |

**关键词只能走老接口写**：新接口 `PUT /api/records/{id}/draft` 收下 `keywords` 却回读为 null
（试过字符串数组、"逗号串包成单元素数组"两种形状都不行），而
`PUT /api/deposit/depositions/{id}` 一次就写进去了。老接口是**整体替换**——
只传 keywords 会把 title 冲成占位值、把 upload_type／creators 清空，所以必须把全部字段一起给。

## 10. 还剩的事

1. 论文记录的关键词没写进去（`metadata.keywords` 为空）——不影响 DOI，若在意可发一个 v2 补上。
2. 旧库（Q／D 系列）里另有一批无编号记录（945 条），与本库的 Z 篇无关，未动。
