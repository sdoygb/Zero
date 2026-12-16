/-
  ZeroLean 自动审计。

  遍历环境中所有 `Zero.*` 常量，逐条打印：

  · `LEDGER|定理|公理1,公理2` —— 定理依赖的**非导出前提**（`#print axioms` 的机读版）；
  · `USES|常量|常量…`   —— **承重**引用：证明项/定义体里出现的 `Zero.*` 常量；
  · `USEST|常量|常量…`  —— **词汇**引用：陈述（type）里出现的 `Zero.*` 常量；
  · `ROOTS|根1,根2…`    —— Z₀ 的根常量，由 `Zero/Z0.lean` 的 `rootConstants` 登记。

  `scripts/check.py` 解析 `LEDGER` 跑四条守则；`scripts/root_audit.py` 用 `USES`/`USEST`/`ROOTS`
  建「定理 → 它引用了谁」的图，算从 Z₀ 三条公理的载体出发的可达集。
  于是**新增定理自动纳入审计**，作者不必记得写 `#print axioms`。
-/

import Zero

open Lean

namespace ZeroAudit

/-- 只留 `Zero.*` 名字（去重交给下游脚本）。 -/
def znames (ns : Array Name) : Array Name :=
  ns.filter (fun n => (`Zero).isPrefixOf n)

/-- 打印一个常量的 `USES` / `USEST` 行。 -/
def dump (name : Name) (body ty : Array Name) : IO Unit := do
  IO.println s!"USES|{name}|{String.intercalate "," ((znames body).toList.map (fun n => n.toString))}"
  IO.println s!"USEST|{name}|{String.intercalate "," ((znames ty).toList.map (fun n => n.toString))}"

end ZeroAudit

run_cmd do
  let env ← getEnv
  let mut count := 0
  for (name, info) in env.constants.toList do
    if (`Zero).isPrefixOf name then
      match info with
      | .thmInfo v =>
        let axs ← collectAxioms name
        IO.println s!"LEDGER|{name}|{String.intercalate "," (axs.toList.map (fun a => a.toString))}"
        ZeroAudit.dump name v.value.getUsedConstants v.type.getUsedConstants
        count := count + 1
      | .defnInfo v => ZeroAudit.dump name v.value.getUsedConstants v.type.getUsedConstants
      | .opaqueInfo v => ZeroAudit.dump name #[] v.type.getUsedConstants
      | .axiomInfo v => ZeroAudit.dump name #[] v.type.getUsedConstants
      | .inductInfo v => ZeroAudit.dump name #[] v.type.getUsedConstants
      | .ctorInfo v => ZeroAudit.dump name #[] v.type.getUsedConstants
      | .recInfo v => ZeroAudit.dump name #[] v.type.getUsedConstants
      | .quotInfo v => ZeroAudit.dump name #[] v.type.getUsedConstants
  IO.println s!"LEDGER-COUNT|{count}"

/- Z₀ 的根常量表：`Zero/Z0.lean` 里登记一次，这里原样转出。 -/
run_cmd do
  let roots := Zero.Z0.rootConstants.map (fun n => n.toString)
  IO.println s!"ROOTS|{String.intercalate "," roots}"
