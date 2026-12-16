/**
 * 离线测试：桩 ctx 跑 apply()，验证两个工具与提示词段落。
 * 真实库只读；zero_run 的片段与日志在 _staging/zero_run_logs/ 下，测完删除。
 * 运行：node test/stub.test.mjs
 */
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { pathToFileURL } from "node:url";

const PLUGIN = new URL("../index.js", import.meta.url).pathname;
const VAULT = path.join(os.homedir(), "Downloads", "Zero");

let failures = 0;
const check = (label, cond, extra = "") => {
	console.log(`${cond ? "PASS" : "FAIL"}  ${label}${extra ? ` — ${extra}` : ""}`);
	if (!cond) failures += 1;
};

const mod = await import(pathToFileURL(PLUGIN).href);
check("named exports", Boolean(mod.name && mod.inject && mod.apply), `name=${mod.name}`);
check("no default export", mod.default === undefined);

const sections = [];
const tools = [];
mod.apply(
	{
		systemPrompt: { section: (s) => sections.push(s) },
		tools: { register: (d) => tools.push(d) }
	},
	{ vault: VAULT }
);

check("1 section registered", sections.length === 1, sections.map((s) => `${s.name}@${s.order}`).join(","));
check("section order 152", sections[0]?.order === 152);
check("2 tools registered", tools.length === 2, tools.map((t) => t.name).join(", "));

for (const t of tools) {
	check(
		`tool ${t.name}: schema+render+execute`,
		t.parameters?.type === "object" && typeof t.output?.render === "function" && typeof t.execute === "function"
	);
}

const ALLOWED = new Set(["type", "oneOf", "properties", "required", "additionalProperties", "items", "enum", "const", "description", "title"]);
const schemaProblems = [];
function walk(node, at) {
	if (Array.isArray(node)) return node.forEach((n, i) => walk(n, `${at}[${i}]`));
	if (!node || typeof node !== "object") return;
	for (const [k, v] of Object.entries(node)) {
		if (!ALLOWED.has(k)) schemaProblems.push(`${at}.${k} 不是支持的关键词`);
		if (k === "required" && (!Array.isArray(v) || v.some((x) => typeof x !== "string"))) schemaProblems.push(`${at}.required 必须是字符串数组`);
	}
	if (node.properties) for (const [k, v] of Object.entries(node.properties)) walk(v, `${at}.properties.${k}`);
	if (node.items !== undefined) walk(node.items, `${at}.items`);
	if (node.oneOf !== undefined) walk(node.oneOf, `${at}.oneOf`);
}
for (const t of tools) {
	walk(t.parameters, `${t.name}.parameters`);
	walk(t.output.schema, `${t.name}.output.schema`);
}
check("schemas are valid JSON Schema subset", schemaProblems.length === 0, schemaProblems.slice(0, 3).join("; "));

const byName = Object.fromEntries(tools.map((t) => [t.name, t]));
const deps = byName.zero_deps;
const run = byName.zero_run;

const sectionText = await sections[0].text({});
check("section mentions graph state", sectionText.includes("依赖图") && sectionText.includes("zero_deps"), sectionText.split("\n")[0]?.slice(0, 60));

const stats = await deps.execute({ mode: "stats" });
check("zero_deps stats ok", stats.ok === true && stats.text.includes("311 篇"), stats.error);
check("zero_deps stats render", deps.output.render({}, stats)[0]?.type === "text");

const up = await deps.execute({ mode: "upstream", id: "Zb173", depth: 1 });
check("upstream Zb173 includes Zb006", up.ok === true && up.text.includes("Zb006"), up.error);
check("upstream render", deps.output.render({}, up)[0]?.text?.includes("Zb006"));

const down = await deps.execute({ mode: "downstream", id: "Zb005", depth: 1 });
check("downstream Zb005 has direct layer", down.ok === true && down.text.includes("直接"), down.error);
check("downstream Zb005 includes Zb006", down.text.includes("Zb006"));

check("stats carries Lean coverage", stats.text.includes("Lean：kernel 定理"), stats.text.split("\n")[3]);
check("stats carries contrast split", stats.text.includes("带对照标记"), stats.text.split("\n")[2]);
const up2 = await deps.execute({ mode: "upstream", id: "Zb022", depth: 1 });
check("upstream lists contrast neighbors", up2.text.includes("对照/边界引用") && up2.text.includes("Zb019"), up2.text);
const audit = await deps.execute({ mode: "audit", top: 3 });
check("audit ok", audit.ok === true && audit.text.includes("悬空"), audit.error);
check("audit carries Lean gaps", audit.text.includes("无 kernel 定理"), "");
check("audit lists contrast edges", audit.text.includes("对照/边界引用（显式标记"));

const bad = await deps.execute({ mode: "upstream" });
check("upstream without id rejected", bad.ok === false && bad.error.length > 0, bad.error);

// ── zero_run ─────────────────────────────────────────────────────────────
const cleanup = [];
try {
	const snip = await run.execute({
		snippet: "import sys\nprint('py', sys.version.split()[0])\ntry:\n    import sympy; print('sympy', sympy.__version__)\nexcept Exception as e:\n    print('no sympy', e)\n",
		name: "_selftest_snippet"
	});
	check("zero_run snippet ok", snip.ok === true && snip.exitCode === 0, snip.error);
	check("zero_run reports interpreter", Boolean(snip.pythonVersion), `${snip.interpreter} ${snip.pythonVersion} sympy=${snip.sympy}`);
	check("zero_run snippet stdout", snip.stdout.includes("py "), snip.stdout.slice(0, 60));
	const snipAbs = path.join(VAULT, snip.script);
	const logAbs = path.join(VAULT, snip.log);
	cleanup.push(snipAbs, logAbs);
	check("snippet saved on disk", fs.existsSync(snipAbs), snip.script);
	check("log written", fs.existsSync(logAbs) && fs.readFileSync(logAbs, "utf8").includes("--- stdout ---"), snip.log);
	check("zero_run render", run.output.render({}, snip)[0]?.text?.includes("zero_run"));

	const both = await run.execute({ script: "tools/zdeps.py", snippet: "print(1)" });
	check("script+snippet rejected", both.ok === false, both.error);
	const none = await run.execute({});
	check("neither rejected", none.ok === false, none.error);
	const escape = await run.execute({ script: "../../etc/passwd" });
	check("path traversal rejected", escape.ok === false, escape.error);

	const tmpScript = path.join(VAULT, "_staging", "zero_run_logs", `_selftest_script_${Date.now()}.py`);
	fs.mkdirSync(path.dirname(tmpScript), { recursive: true });
	fs.writeFileSync(tmpScript, "print('script mode ok')\n", "utf8");
	cleanup.push(tmpScript);
	const viaScript = await run.execute({ script: tmpScript });
	check("zero_run script mode", viaScript.ok === true && viaScript.stdout.includes("script mode ok"), viaScript.error);
	if (viaScript.log) cleanup.push(path.join(VAULT, viaScript.log));

	const countRun = await run.execute({
		snippet: "print('PASS a')\nprint('FAIL b')\nprint('PASS 阈值 1e-3')\nprint('PASS 12')\n",
		name: "_selftest_counts"
	});
	const countText = run.output.render({}, countRun)[0]?.text ?? "";
	check("zero_run counts PASS/FAIL", countText.includes("PASS 12") && countText.includes("FAIL 1"), countText.split("\n")[1]);
	const countLog = countRun.log ? fs.readFileSync(path.join(VAULT, countRun.log), "utf8") : "";
	check("zero_run counts in log", countLog.includes("# counts PASS"), "");
	cleanup.push(path.join(VAULT, countRun.script), path.join(VAULT, countRun.log));
} finally {
	for (const f of cleanup) {
		try {
			fs.unlinkSync(f);
		} catch {
			/* 已不存在 */
		}
	}
}

console.log(failures === 0 ? "\nALL PASS" : `\n${failures} FAIL`);
process.exit(failures === 0 ? 0 : 1);
