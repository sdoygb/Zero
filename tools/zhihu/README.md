# 知乎草稿工具（只建草稿，不发布）

把 Zero 的 markdown 转成知乎草稿载荷，再用浏览器登录态在**草稿箱**里建文章。
链路里没有任何「发布」调用，草稿是私有的，可单独删除。

来源：旧库 `Zero261030/zhihu_publish` 的原版（2026-10 实际在用），复制后只改了三处：
路径指向本库、篇名规则支持 `Zb/Zc/Zd/Zs`、登录态改存 `.state/`（不进版本库）。

## 原理

```
md → zhihu_convert.convert() → validate_out/<篇号>.json
   → POST https://zhuanlan.zhihu.com/api/articles/drafts   （建空草稿，返回 id）
   → PATCH .../articles/{id}/draft  {title, content:<HTML>} （写标题与正文）
   → GET  .../articles/{id}/draft                           （读回校验）
```

公式转成知乎的 `<img eeimg="1|2" src="//www.zhihu.com/equation?tex=...">`，
标题上限 100 字、正文上限 100000 字符（超限会在转换阶段报错，不静默截断）。

## 准备

```bash
python3 -m pip install playwright
python3 -m playwright install chromium
python3 zhihu_login.py          # 打开浏览器扫码，登录态存 .state/storage_state.json
```

## 用法

```bash
python3 convert_zero_to_zhihu.py --limit 3     # 先转 3 篇
python3 convert_zero_to_zhihu.py               # 全部 293 篇 → validate_out/
python3 create_drafts.py --limit 3             # 预览（不产生任何请求）
python3 create_drafts.py --limit 3 --run       # 真建 3 篇草稿
python3 create_drafts.py --run                 # 剩下的全部（断点续传）
python3 create_drafts.py --update --run        # 更新已建草稿（用记录里的 draft_id）
```

## 产物与状态

| 路径 | 说明 |
|:--|:--|
| `validate_out/<篇号>.json` | 转换后的载荷（标题＋HTML 正文） |
| `drafts_created.json` | 断点续传记录：每篇的 `draft_id`、公式数、时间 |
| `create_drafts.log` | 运行日志 |

## 注意

- **`.state/storage_state.json` 是登录 cookie**，等价于账号凭据；已在 `.gitignore`，不要提交、不要外发。
- 默认 25 秒一篇，失败自动退避 20 秒后继续；被限速时停一会儿再 `--run` 即可续上。
- `--headed` 可以看到浏览器在做什么（默认无头）。
- 草稿 URL 形如 `https://zhuanlan.zhihu.com/p/<draft_id>/edit`。
