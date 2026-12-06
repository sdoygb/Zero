# Zero 的 MCP server

把库挂到任何 MCP 客户端（Claude Desktop、Cursor、自写 agent）上，让模型自己检索这 293 篇，
不用先把文件贴进对话。

零第三方依赖：只用 Python 标准库；检索复用 `tools/zretrieval.py` 的本地两视图召回
（索引在 `ZeroReal/results/`，首次启动约 5 秒，之后查询是毫秒级）。

## 配置

```json
{
  "mcpServers": {
    "zero": {
      "command": "python3",
      "args": ["/Users/oygb/Downloads/Zero/tools/zero_mcp.py"]
    }
  }
}
```

## 三个工具

| 工具 | 做什么 |
|:--|:--|
| `zero_search(query, k)` | 检索，返回篇号、标题与命中片段 |
| `zero_read(id, offset, limit)` | 读某一篇正文（`id` 给篇号或篇名前缀） |
| `zero_prior(query)` | 只看「定理／判定／开放／具名输入」这类判定行，回答「以前判过没有」 |

## 自检

```bash
python3 tools/zero_mcp.py --selftest
```

会打印文档数、三个查询的 top 命中、一次 `zero_read` 的首行。

## 边界

- 只读：不写库、不改文件。
- 召回质量取决于本地索引；索引失效时自动退回内置 BM25。
- `zero_read` 单次最多返回 30000 字符，长文用 `offset` 续读。
