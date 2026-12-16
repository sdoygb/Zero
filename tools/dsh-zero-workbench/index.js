/**
 * @local/dsh-zero-workbench — Zero 推导工作台。
 *
 * 补的是 v3/v4 之外的两件事：
 *   ① 结构：`tools/zdeps.py` 把 311 篇的两类引用边（前言声明 / 正文引用）
 *      拼成图，回答「某篇靠什么」（上游闭包）与「改它会牵动谁」（下游影响面）。
 *      v3/v4 的检索门回答「库里有没有做过」，不回答结构问题。
 *   ② 验算留痕：`zero_run` 用固定解释器跑库内脚本或一段片段；片段先落盘
 *      `_staging/zero_run_logs/`，每次运行都留日志，避免一次性 REPL 验证蒸发。
 *
 * 设计约束（与 v3/v4 相同，本机实测踩出来的）：
 *   · 只 import `node:` 内置模块；不导出 default；不导出 Config；
 *   · tools.register 的 parameters / output.schema 只用允许的 JSON Schema 子集；
 *   · systemPrompt section 的 text() 永不抛异常；
 *   · 工具执行用异步 execFile，不阻塞 Host 事件循环。
 *
 * 单一口径：图的解析与判定都在 `tools/zdeps.py`，本文件只是薄壳。
 *
 * @module @local/dsh-zero-workbench
 */

import { execFile, spawnSync } from "node:child_process";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";

/** Cordis 插件名。 */
export const name = "dsh-zero-workbench";

/** 需要的服务。 */
export const inject = ["tools", "systemPrompt"];

const DEFAULTS = {
	vault: path.join(os.homedir(), "Downloads", "Zero"),
	python: "",
	graphTtlMs: 600000,
	runTimeoutMs: 90000
};

const SRC_ROOTS = ["ZeroGPU/src", "Zero261114/src", "Zero261117/src", "Zero261115/src", "tools"];
const GRAPH_TIMEOUT_MS = 60000;

/**
 * 一行诊断日志：插件激活失败是完全静默的，apply 一进来先留痕。
 * @param {string} msg - 消息。
 */
function diag(msg) {
	try {
		fs.appendFileSync(path.join(os.tmpdir(), "dsh-zero-workbench.log"), `${new Date().toISOString()} ${msg}\n`);
	} catch {
		/* 日志失败不影响插件 */
	}
}

/**
 * 配置归一化。
 * @param {unknown} raw - cordis.patch.yml 的 config。
 * @returns {{vault: string, python: string, graphTtlMs: number, runTimeoutMs: number}}
 */
function normalizeConfig(raw) {
	const cfg = raw && typeof raw === "object" ? raw : {};
	const str = (v, d) => (typeof v === "string" && v.trim().length > 0 ? v.trim() : d);
	const int = (v, d, lo, hi) => {
		const n = typeof v === "number" && Number.isFinite(v) ? Math.floor(v) : d;
		return Math.min(Math.max(n, lo), hi);
	};
	return {
		vault: str(cfg.vault, DEFAULTS.vault).replace(/^~(?=\/|$)/, os.homedir()),
		python: str(cfg.python, DEFAULTS.python),
		graphTtlMs: int(cfg.graphTtlMs, DEFAULTS.graphTtlMs, 60000, 3600000),
		runTimeoutMs: int(cfg.runTimeoutMs, DEFAULTS.runTimeoutMs, 5000, 300000)
	};
}

/* ------------------------------------------------------------------ 解释器 */

const pythonCache = new Map();

/**
 * 探一个候选解释器：报版本号与 sympy 版本（没有 sympy 报 "-"）。
 * @param {string} cmd - 可执行文件。
 * @returns {{cmd: string, version: string, sympy: string}|null}
 */
function probePython(cmd) {
	const code = "import sys\nprint(sys.version.split()[0])\ntry:\n import sympy\n print(sympy.__version__)\nexcept Exception:\n print('-')";
	const p = spawnSync(cmd, ["-c", code], { encoding: "utf8", timeout: 8000 });
	if (p.status !== 0) return null;
	const lines = String(p.stdout ?? "").trim().split("\n");
	return { cmd, version: lines[0] ?? "", sympy: lines[1] ?? "-" };
}

/**
 * 解析解释器：显式 config / ZERO_PYTHON 优先，其余按本机常见路径探；
 * 第一个带 sympy 的解释器胜出（符号验算靠它），都没有就退回第一个能跑的。
 * 结果按进程缓存。
 * @param {{python: string}} cfg - 配置。
 * @returns {{cmd: string, version: string, sympy: string}}
 */
function resolvePython(cfg) {
	const key = cfg.python || process.env.ZERO_PYTHON || "";
	if (pythonCache.has(key)) return pythonCache.get(key);
	const candidates = [];
	if (cfg.python) candidates.push(cfg.python);
	if (process.env.ZERO_PYTHON) candidates.push(process.env.ZERO_PYTHON);
	candidates.push(
		path.join(os.homedir(), "miniconda3", "bin", "python3"),
		"/opt/homebrew/bin/python3",
		"/usr/local/bin/python3",
		"/Library/Frameworks/Python.framework/Versions/3.13/bin/python3",
		"/Library/Frameworks/Python.framework/Versions/3.12/bin/python3",
		"/usr/bin/python3",
		"python3"
	);
	let firstOk = null;
	for (const c of candidates) {
		if (c.includes("/") && !fs.existsSync(c)) continue;
		const probe = probePython(c);
		if (!probe) continue;
		if (!firstOk) firstOk = probe;
		if (probe.sympy !== "-") {
			pythonCache.set(key, probe);
			return probe;
		}
	}
	const fallback = firstOk ?? { cmd: "python3", version: "", sympy: "-" };
	pythonCache.set(key, fallback);
	return fallback;
}

/**
 * 异步跑一个进程（不阻塞 Host 事件循环）。
 * @param {string} cmd - 可执行文件。
 * @param {string[]} args - 参数。
 * @param {{cwd?: string, timeoutMs?: number}} opts - 选项。
 * @returns {Promise<{error: object|null, stdout: string, stderr: string}>}
 */
function runProcess(cmd, args, opts) {
	return new Promise((resolve) => {
		execFile(
			cmd,
			args,
			{
				cwd: opts.cwd,
				encoding: "utf8",
				timeout: opts.timeoutMs ?? 120000,
				maxBuffer: 16 * 1024 * 1024
			},
			(error, stdout, stderr) => {
				resolve({ error, stdout: String(stdout ?? ""), stderr: String(stderr ?? "") });
			}
		);
	});
}

/* ------------------------------------------------------------------ 依赖图 */

/**
 * 从输出里捡第一个 JSON 对象（zdeps 退出码 1 也照常给 JSON）。
 * @param {string} out - stdout。
 * @returns {object|null}
 */
function parseJsonLoose(out) {
	const i = String(out).indexOf("{");
	if (i < 0) return null;
	try {
		return JSON.parse(String(out).slice(i));
	} catch {
		return null;
	}
}

/**
 * 调一次 zdeps.py。
 * @param {object} cfg - 配置。
 * @param {string[]} args - 子命令参数。
 * @returns {Promise<{ok: boolean, mode: string, error: string, text: string}>}
 */
async function runDeps(cfg, args) {
	const mode = String(args[0] ?? "");
	const script = path.join(cfg.vault, "tools", "zdeps.py");
	if (!fs.existsSync(script)) {
		return { ok: false, mode, error: `缺 ${script}（依赖图脚本不在库里）`, text: "" };
	}
	const py = resolvePython(cfg);
	const { error, stdout, stderr } = await runProcess(py.cmd, [script, "--json", ...args], {
		cwd: cfg.vault,
		timeoutMs: GRAPH_TIMEOUT_MS
	});
	const data = parseJsonLoose(stdout);
	if (!data) {
		const reason = String(stderr ?? "").trim() || (error ? String(error.message ?? error) : "zdeps 没有输出 JSON");
		return { ok: false, mode, error: reason.slice(0, 600), text: "" };
	}
	return {
		ok: data.ok === true,
		mode: String(data.mode ?? mode),
		error: String(data.error ?? ""),
		text: String(data.text ?? "")
	};
}

/** 图的统计缓存（提示词每次组装都会读）。 */
const statsCache = new Map();

/**
 * 读一次图统计（按 vault 缓存）。
 * @param {object} cfg - 配置。
 * @returns {object|null}
 */
function graphStats(cfg) {
	const now = Date.now();
	const hit = statsCache.get(cfg.vault);
	if (hit && now - hit.at < cfg.graphTtlMs) return hit.value;
	const script = path.join(cfg.vault, "tools", "zdeps.py");
	let value = null;
	try {
		const py = resolvePython(cfg);
		const p = spawnSync(py.cmd, [script, "--json", "stats"], {
			cwd: cfg.vault,
			encoding: "utf8",
			timeout: 20000,
			maxBuffer: 8 * 1024 * 1024
		});
		const data = p.status === 0 ? parseJsonLoose(String(p.stdout ?? "")) : null;
		value = data && data.ok ? data.data : null;
	} catch {
		value = null;
	}
	statsCache.set(cfg.vault, { at: now, value });
	return value;
}

/**
 * 提示词里的依赖图状态：两行上限，永不抛。
 * @param {object} cfg - 配置。
 * @returns {string}
 */
function renderGraphState(cfg) {
	const fallback =
		"Zero 依赖图：查上游闭包／下游影响面用 `zero_deps`（mode=stats/upstream/downstream/audit）；" +
		"验算用 `zero_run`（脚本或片段，日志落 `_staging/zero_run_logs/`）。";
	try {
		const s = graphStats(cfg);
		if (!s || !s.pieces) return fallback;
		const top = (s.top_in ?? [])
			.slice(0, 3)
			.map((x) => `${x.id}(${x.n})`)
			.join("、");
		return (
			`Zero 依赖图（live）：${s.pieces} 篇，声明边 ${s.declared_edges}、正文引用边 ${s.cited_edges}；被引最多 ${top}。\n` +
			"改某篇前先 `zero_deps` mode=downstream id=…；验算用 `zero_run`（日志落 `_staging/zero_run_logs/`）。"
		);
	} catch {
		return fallback;
	}
}

/* ------------------------------------------------------------------ 验算 */

/**
 * 路径是否在库根之内（realpath 比较，防 `..` 越界）。
 * @param {string} vaultReal - 库根 realpath。
 * @param {string} target - 候选路径。
 * @returns {boolean}
 */
function insideVault(vaultReal, target) {
	try {
		const real = fs.realpathSync(target);
		return real === vaultReal || real.startsWith(vaultReal + path.sep);
	} catch {
		return false;
	}
}

/**
 * 把脚本名解析成绝对路径：绝对路径须在库内；带 `/` 的按库根相对；
 * 裸文件名按 SRC_ROOTS 顺序找第一个存在的。
 * @param {string} vault - 库根。
 * @param {string} name - 脚本名。
 * @returns {string|null}
 */
function resolveScript(vault, name) {
	const vaultReal = fs.realpathSync(vault);
	if (path.isAbsolute(name)) {
		return fs.existsSync(name) && insideVault(vaultReal, name) ? name : null;
	}
	if (name.includes("/")) {
		const p = path.join(vault, name);
		return fs.existsSync(p) && insideVault(vaultReal, p) ? p : null;
	}
	for (const root of SRC_ROOTS) {
		const p = path.join(vault, root, name);
		if (fs.existsSync(p) && insideVault(vaultReal, p)) return p;
	}
	return null;
}

/**
 * 片段文件名安全化。
 * @param {string} raw - 用户给的名字。
 * @param {string} date - YYYYMMDD。
 * @returns {string}
 */
function snippetName(raw, date) {
	const fallback = `snippet-${date}-${Math.random().toString(36).slice(2, 6)}`;
	const base = String(raw ?? "").trim() || fallback;
	const safe = base.replace(/[^\w.-]+/g, "-").replace(/^[.-]+/, "").slice(0, 80) || fallback;
	return safe.endsWith(".py") ? safe : `${safe}.py`;
}

/** 本地时间戳（YYYYMMDD / HHMMSS）。 */
function stamp() {
	const d = new Date();
	const pad = (n) => String(n).padStart(2, "0");
	return {
		date: `${d.getFullYear()}${pad(d.getMonth() + 1)}${pad(d.getDate())}`,
		time: `${pad(d.getHours())}${pad(d.getMinutes())}${pad(d.getSeconds())}`
	};
}

/**
 * 落一个日志文件并返回相对库根的路径。
 * @param {object} cfg - 配置。
 * @param {string} dir - 绝对目录。
 * @param {string} base - 文件名（不含扩展）。
 * @param {string} body - 正文。
 * @returns {string}
 */
function writeLog(cfg, dir, base, body) {
	try {
		fs.mkdirSync(dir, { recursive: true });
		const file = path.join(dir, `${base}.log`);
		fs.writeFileSync(file, body, "utf8");
		return path.relative(cfg.vault, file);
	} catch {
		return "";
	}
}


/**
 * 从脚本输出里数 PASS/FAIL（按输出行，不推断脚本语义）。
 * 跳过「PASS 阈值」这类表头、以及同时含 PASS 与 FAIL 的说明行；
 * 汇总行（PASS 12 / FAIL 3）与逐行计数取较大者，避免重复计。
 * @param {string} stdout - 完整标准输出。
 * @returns {{pass: number, fail: number, skipped: number, found: boolean}}
 */
function parseAssertCounts(stdout) {
	const lines = String(stdout ?? "").split(/\r?\n/);
	let pass = 0, fail = 0, skipped = 0, summaryPass = 0, summaryFail = 0, chinesePass = 0, chineseFail = 0;
	for (const raw of lines) {
		const line = raw.trim();
		if (!line) continue;
		if (/PASS\s*阈值|FAIL\s*阈值|PASS\/FAIL|PASS 或 FAIL/.test(line)) {
			skipped += 1;
			continue;
		}
		const mSum = line.match(/^(PASS|FAIL)\s*[:=]?\s*(\d+)\b/);
		if (mSum) {
			if (mSum[1] === "PASS") summaryPass = Math.max(summaryPass, Number(mSum[2]));
			else summaryFail = Math.max(summaryFail, Number(mSum[2]));
			continue;
		}
		const hasP = /\bPASS\b/.test(line);
		const hasF = /\bFAIL\b/.test(line);
		if (hasP && hasF) {
			skipped += 1;
			continue;
		}
		if (hasP) pass += 1;
		else if (hasF) fail += 1;
		const mCn = line.match(/(\d+)\s*项?(?:断言|判据|检查)?\s*(?:全部|全|都)?(?:通过|全过)/);
		if (mCn) chinesePass = Math.max(chinesePass, Number(mCn[1]));
		const mCf = line.match(/(\d+)\s*项?(?:断言|判据|检查)?\s*(?:失败|不通过)/);
		if (mCf) chineseFail = Math.max(chineseFail, Number(mCf[1]));
	}
	const totalPass = Math.max(pass, summaryPass, chinesePass);
	const totalFail = Math.max(fail, summaryFail, chineseFail);
	return { pass: totalPass, fail: totalFail, skipped, found: totalPass + totalFail > 0 };
}

/**
 * 一行计数说明（FAIL 的语义按脚本口径，不自动判成败）。
 * @param {{pass: number, fail: number, skipped: number, found: boolean}} c - 计数。
 * @param {number} exitCode - 进程退出码。
 * @returns {string} 说明。
 */
function countsLine(c, exitCode) {
	if (!c.found) return "断言：输出里没有可识别的 PASS/FAIL 行";
	let line = `断言：PASS ${c.pass} · FAIL ${c.fail}（按输出行统计；跳过 ${c.skipped} 行说明/表头）`;
	if (exitCode === 0 && c.fail > 0) line += "；exit=0 但有 FAIL，口径可能不同";
	if (exitCode !== 0 && c.fail === 0) line += "；exit≠0 但未见 FAIL，FAIL 可能是判定";
	return line;
}

/**
 * 跑一次验算：脚本模式或片段模式（片段先落盘）。
 * @param {object} cfg - 配置。
 * @param {{script?: string, snippet?: string, name?: string, args?: string[], timeoutSec?: number}} input - 参数。
 * @returns {Promise<object>}
 */
async function runVerification(cfg, input) {
	const hasScript = typeof input.script === "string" && input.script.trim().length > 0;
	const hasSnippet = typeof input.snippet === "string" && input.snippet.trim().length > 0;
	if (hasScript === hasSnippet) {
		return {
			ok: false, exitCode: -1, interpreter: "", pythonVersion: "", sympy: "", script: "", log: "",
			stdout: "", stderr: "", durationMs: 0, error: "必须且只能给 script 或 snippet 之一"
		};
	}

	const py = resolvePython(cfg);
	const t = stamp();
	const runDir = path.join(cfg.vault, "_staging", "zero_run_logs", t.date);
	const timeoutMs = Math.min(Math.max(Number(input.timeoutSec) || Math.floor(cfg.runTimeoutMs / 1000), 5), 300) * 1000;
	let script = "";
	let logPath = "";

	try {
		if (hasSnippet) {
			fs.mkdirSync(runDir, { recursive: true });
			const name = snippetName(input.name, t.date);
			script = path.join(runDir, name);
			let i = 1;
			while (fs.existsSync(script)) {
				const stem = name.replace(/\.py$/, "");
				script = path.join(runDir, `${stem}-${i}.py`);
				i += 1;
			}
			fs.writeFileSync(script, String(input.snippet), "utf8");
		} else {
			const resolved = resolveScript(cfg.vault, String(input.script).trim());
			if (!resolved) {
				return {
					ok: false, exitCode: -1, interpreter: py.cmd, pythonVersion: py.version, sympy: py.sympy,
					script: String(input.script), log: "", stdout: "", stderr: "", durationMs: 0,
					error: "脚本不在库内，或没在 ZeroGPU/src、Zero261114/src、Zero261117/src、Zero261115/src、tools 里找到"
				};
			}
			script = resolved;
		}

		const args = Array.isArray(input.args) ? input.args.map((a) => String(a)) : [];
		const started = Date.now();
		const { error, stdout, stderr } = await runProcess(py.cmd, [script, ...args], {
			cwd: cfg.vault,
			timeoutMs
		});
		const durationMs = Date.now() - started;
		const exitCode = error ? (typeof error.code === "number" ? error.code : -1) : 0;
		const timedOut = Boolean(error && error.killed);
		const reason = timedOut
			? `超时（>${Math.round(timeoutMs / 1000)} 秒），进程已终止`
			: error
				? `退出码 ${exitCode}${error.signal ? `（信号 ${error.signal}）` : ""}`
				: "";

		const counts = parseAssertCounts(stdout);
		const base = hasSnippet ? path.basename(script, ".py") : `${path.basename(script, ".py")}-${t.time}`;
		const logBody = [
			`# zero_run ${new Date().toISOString()}`,
			`# cwd ${cfg.vault}`,
			`# python ${py.cmd} (${py.version}; sympy ${py.sympy})`,
			`# script ${path.relative(cfg.vault, script)}`,
			`# args ${JSON.stringify(args)}`,
			`# exit ${exitCode}${timedOut ? " (timeout)" : ""}`,
			`# counts PASS ${counts.pass} FAIL ${counts.fail} (skipped ${counts.skipped})`,
			"",
			"--- stdout ---",
			stdout,
			"--- stderr ---",
			stderr
		].join("\n");
		logPath = writeLog(cfg, runDir, base, logBody);

		return {
			ok: !error,
			exitCode,
			interpreter: py.cmd,
			pythonVersion: py.version,
			sympy: py.sympy,
			script: path.relative(cfg.vault, script),
			log: logPath,
			stdout: stdout.slice(-6000),
			stderr: stderr.slice(-3000),
			durationMs,
			error: reason
		};
	} catch (e) {
		return {
			ok: false, exitCode: -1, interpreter: py.cmd, pythonVersion: py.version, sympy: py.sympy,
			script: script ? path.relative(cfg.vault, script) : "", log: logPath,
			stdout: "", stderr: "", durationMs: 0,
			error: String(e?.message ?? e)
		};
	}
}

/* ------------------------------------------------------------------ 模式 */

const DEPS_SCHEMA = {
	type: "object",
	additionalProperties: false,
	properties: {
		ok: { type: "boolean" },
		mode: { type: "string" },
		error: { type: "string" },
		text: { type: "string" }
	},
	required: ["ok", "mode", "error", "text"]
};

const RUN_SCHEMA = {
	type: "object",
	additionalProperties: false,
	properties: {
		ok: { type: "boolean" },
		exitCode: { type: "integer" },
		interpreter: { type: "string" },
		pythonVersion: { type: "string" },
		sympy: { type: "string" },
		script: { type: "string" },
		log: { type: "string" },
		stdout: { type: "string" },
		stderr: { type: "string" },
		durationMs: { type: "integer" },
		error: { type: "string" }
	},
	required: [
		"ok", "exitCode", "interpreter", "pythonVersion", "sympy", "script",
		"log", "stdout", "stderr", "durationMs", "error"
	]
};

/**
 * 注册依赖图段落与两个工具。
 * @param {object} ctx - cordis 上下文。
 * @param {object} [rawConfig] - profile patch 里的 config。
 * @returns {void}
 */
export function apply(ctx, rawConfig) {
	const cfg = normalizeConfig(rawConfig);
	diag(`apply start（vault=${cfg.vault}）`);

	if (typeof ctx?.systemPrompt?.section === "function") {
		ctx.systemPrompt.section({
			name: "zero:graph",
			order: 152,
			text: () => renderGraphState(cfg)
		});
	}

	if (typeof ctx?.tools?.register !== "function") return;

	/* ---- zero_deps ---- */
	ctx.tools.register({
		name: "zero_deps",
		description:
			"Zero 篇之间的结构关系：上游依赖闭包（它靠什么）、下游影响面（改它会牵动谁）、全库体检（悬空／声明环／未登记引用）。" +
			"边分两类：前言声明（Zb/Zd/Zs 的「前置」、Zc 的「依据」）与正文引用；两类的差集是提示不是缺陷。" +
			"结果带 Lean 覆盖（Zb 篇的 kernel 定理数与缺口）与引用语义（对照/边界引用单列，附原文片段）。" +
			"回答「库里有没有做过」用 zero_find，不用本工具。",
		parameters: {
			type: "object",
			additionalProperties: false,
			properties: {
				mode: { type: "string", enum: ["stats", "upstream", "downstream", "audit"], description: "stats=图规模；upstream=上游闭包；downstream=下游影响面；audit=全库体检。" },
				id: { type: "string", description: "篇号（如 Zb173）；mode=upstream／downstream 必填。" },
				depth: { type: "integer", description: "闭包最大深度，1–6，默认 3；越深包含越多间接依赖。" },
				top: { type: "integer", description: "mode=audit 时每个清单列几条，1–30，默认 10。" }
			},
			required: ["mode"]
		},
		output: {
			schema: DEPS_SCHEMA,
			render: (_args, v) => {
				if (!v.ok) return [{ type: "text", text: `zero_deps 失败：${v.error || "未知错误"}` }];
				const lines = [v.text];
				if (v.mode === "upstream" || v.mode === "downstream") {
					lines.push("", "要看某层某篇写了什么：zero_read 或 zero_find。改篇前的影响面判断以 downstream 的直接层为准。");
				}
				return [{ type: "text", text: lines.join("\n") }];
			}
		},
		execute: async (args) => {
			const mode = String(args?.mode ?? "");
			if (!["stats", "upstream", "downstream", "audit"].includes(mode)) {
				return { ok: false, mode, error: `未知 mode：${mode}`, text: "" };
			}
			const id = typeof args?.id === "string" ? args.id.trim() : "";
			if ((mode === "upstream" || mode === "downstream") && !id) {
				return { ok: false, mode, error: "这个 mode 需要 id（如 Zb173）", text: "" };
			}
			const depth = Math.min(Math.max(Number(args?.depth) || 3, 1), 6);
			const top = Math.min(Math.max(Number(args?.top) || 10, 1), 30);
			const argv =
				mode === "stats" ? ["stats"]
					: mode === "audit" ? ["audit", "--top", String(top)]
						: [mode, id, "--depth", String(depth)];
			return runDeps(cfg, argv);
		}
	});

	/* ---- zero_run ---- */
	ctx.tools.register({
		name: "zero_run",
		description:
			"用固定解释器跑一次验算并留痕：给 script（库内已有脚本）或 snippet（一段 Python，先落盘再跑），二选一。" +
			"返回退出码、解释器与 sympy 版本、输出尾部和日志路径；片段与日志都在 _staging/zero_run_logs/ 下。" +
			"非零退出码是结果不是工具错误（有的脚本把「预期形态不成立」当判定），要看输出再判断。" +
			"纯文件操作与一般命令仍用 bash。",
		parameters: {
			type: "object",
			additionalProperties: false,
			properties: {
				script: { type: "string", description: "库内脚本：绝对路径、库根相对路径，或裸文件名（在 ZeroGPU/src 等目录里找）。" },
				snippet: { type: "string", description: "要执行的 Python 源码；会先保存成 .py 再跑，适合一次性符号/数值验算。" },
				name: { type: "string", description: "snippet 的文件名（可省，默认按日期时间）；只影响落盘名字。" },
				args: { type: "array", items: { type: "string" }, description: "传给脚本的命令行参数。" },
				timeoutSec: { type: "integer", description: "超时秒数，5–300，默认 90；超时会终止进程。" }
			},
			required: []
		},
		output: {
			schema: RUN_SCHEMA,
			render: (_args, v) => {
				const head = v.ok
					? `zero_run 通过：exit=0 · ${(v.durationMs / 1000).toFixed(1)}s · Python ${v.pythonVersion || "?"}（sympy ${v.sympy}）`
					: `zero_run 退出：exit=${v.exitCode}${v.error ? ` · ${v.error}` : ""} · Python ${v.pythonVersion || "?"}（sympy ${v.sympy}）`;
				const counts = parseAssertCounts(v.stdout);
				const lines = [head, countsLine(counts, v.exitCode), `脚本：${v.script || "（未落盘）"}`];
				if (v.log) lines.push(`日志：${v.log}`);
				if (v.stdout) lines.push("--- stdout ---", v.stdout);
				if (v.stderr) lines.push("--- stderr ---", v.stderr);
				const text = lines.join("\n");
				return [{ type: "text", text: text.length > 9000 ? `${text.slice(0, 9000)}\n…（截断；全文见日志文件）` : text }];
			}
		},
		execute: async (args) => runVerification(cfg, args ?? {})
	});
}
