# 版本依赖与兼容性

> 对应插件版本 **v0.0.12**（兼容性复核于 2026-11-28，DSH `0.2.2-rc.5`）
> 这份文档回答三个问题：**它需要什么**、**兼容性是怎么判的**、**升级时该核对什么**。

---

## 1. 实测环境

下表是**真正跑过**的组合，不是"应该能用"：

| 组件 | 版本 | 说明 |
|---|---|---|
| **DeepSeek Harness** | `0.2.2-rc.5` | 当前实测通过；`0.2.2-rc.3` 为 peer 声明下界，同样有效（见 §3） |
| **Node.js** | `24.21.0` | DSH 自带（Electron `44.7.0` 的 Node） |
| **Python** | `3.12.14` | DSH 自带运行时；也可用 PATH 上的 3.10+ |
| **操作系统** | Windows 11 | ✅ 全流程实测 |
| macOS / Linux | — | ⚠️ **仅代码审计，未实机验证**（见 ROADMAP P1-1） |

Python 侧**不使用任何第三方包**（纯标准库），所以不存在 `pip install` 这一步。

---

## 1.5 从 git 安装时的包布局（重要）

`dsh plugin add <git-url>` 只是转发给 `pnpm add`，装的是**仓库根**。
所以仓库根自己就是一个完整的组合包：

```
stib_planner/                  ← 装进来的就是这个目录
├── package.json               ← name=dsh-stib-planner，声明 dsh.bundle.patch
├── stib/                      ← Python 端（插件直接用这一份，不复制）
├── testdata/                  ← 载体 psh4300C.dna + 示例 genome/cargo
└── dsh-plugin/
    ├── lib/                   ← **编译好的 JS，随仓库提交**
    ├── cordis.patch.yml
    └── skills/
```

两个容易踩的点：

1. **`dsh-plugin/lib/` 必须提交**。pnpm 10+ 默认阻止依赖的构建脚本，
   从 git 装的时候不会跑 `tsc` —— 没有 `lib/` 就加载不了。
2. **包根的 `stib/` 是唯一权威源码**。插件按
   `包根/stib/cli.py` → `dsh-plugin/stib/cli.py` 的顺序找，
   所以 git 安装和 `npm pack` 两种布局都能跑。

## 2. 插件声明的依赖

`dsh-plugin/package.json`：

| 包 | 声明 | 含义 |
|---|---|---|
| `@deepseek-ai/cordis` | `~4.1.0` | 允许 `4.1.x`；cordis 的次版本升级曾改过 API |
| `@deepseek-ai/dsh-tools` | `^0.2.2-rc.3` | `>=0.2.2-rc.3 <0.3.0` |
| `@deepseek-ai/dsh-subprocess` | `^0.2.2-rc.3` | 同上 |
| `@deepseek-ai/schemastery` | `~3.19.0` | 允许 `3.19.x` |
| `engines.node` | `>=24.9.0` | DSH 从 `0.2.1-rc.2` 起不再支持 Node 22 |

`devDependencies` 里这四个包用**精确版本**（`0.2.2-rc.3` / `4.1.0` / `3.19.0`），
只为编译时类型对齐；运行时以宿主提供的为准。

---

## 3. 兼容性是怎么判定的（关键，容易踩）

DSH 的规则在 `0.2.1-alpha.3` 变过：

```
若包声明了 engines.dsh  →  只用它判定，**忽略** @deepseek-ai/dsh-* 的 peer
否则                    →  回退到 peerDependencies 判定
```

**本插件不声明 `engines.dsh`**，走 peer 规则。原因有两条：

1. **官方 bundle 全部走 peer**（抽查 `dsh-tool-present`、`dsh-tool-bash`、
   `dsh-experimental-badge-skill-bundle` 均是），跟着官方走风险最低；
2. peer 规则已在 `0.2.2-rc.3` 上**实测通过**（`dsh plugin list` 无警告）。

`^0.2.2-rc.3` 的覆盖范围：

**判定规则**用的是 `semver.satisfies(v, range, { includePrerelease: true })`
（`dsh-app-boot/src/plugin-compatibility.ts:52` 实测源码），这一点很关键 ——
纯 semver 默认**不**让预发布版落入范围，DSH 显式打开了它：


| 目标版本 | 是否满足 | 说明 |
|---|---|---|
| `0.2.2-rc.3` / `0.2.2-rc.4` / `0.2.2-rc.5` | ✅ | 同一次版本的后续预发布（rc.5 已实测） |
| `0.2.2`（正式版） | ✅ | `0.2.2 > 0.2.2-rc.3` |
| `0.2.3-rc.1` | ✅ | 同一 minor 内；靠 `includePrerelease` 才成立 |
| `0.2.3` / `0.2.10` | ✅ | 同一 minor 内 |
| `0.2.1-rc.4` | ❌ | 低于下界 |
| `0.3.0` / `0.3.0-rc.1` | ❌ | 跨 minor，**必须重新核对 API** |

> 复核实测（2026-11-28，本机 `semver`）：`0.2.3-rc.1` 在默认语义下为 `false`，
> 加 `includePrerelease: true` 后为 `true` —— 所以「`0.2.3-rc.1` 仍可用」这句话
> **只对 DSH 的判定成立**，别拿它去套 npm/pnpm 的默认解析。

**不匹配时的表现**：插件会被**静默拒绝** —— 看上去"装了但什么都没发生"。
`dsh plugin --profile <p> list` 会打印 `is incompatible with dsh ...`，
并列出被拒绝的 `requirements`。

---

## 4. 升级 DSH 时怎么做

不要只改版本号。按这个顺序：

```bash
# 1) 看当前是否被判不兼容
dsh plugin --profile <profile> list

# 2) 若拒绝，先按官方升级指南核对 API（dsh-doc 技能的 references/upgrading.md）
#    本插件实际用到的表面只有 6 个：
#      SubprocessSpawnSpec / SubprocessHandle（spawn 契约：argv/cwd/stdio/graceMs/signal/env）
#      ToolDefinition / defineTool（output.schema + output.render 是必填）
#      ctx.tools.register
#      ctx.skills.register（可选服务，经 ctx.inject(['skills'])）
#      ctx.inject
#      Config（schemastery）

# 3) 改 peerDependencies 后重装
dsh plugin --profile <profile> add /abs/path/to/stib-planner/dsh-plugin

# 4) 跑自检 + 三类任务（见 §6）
```

**临时豁免**（不推荐）：`dsh plugin --profile <p> allow-version`
—— 有崩溃与数据丢失风险，除非你知道改动不影响上述 6 个表面。

### 4.2 术语统一（2026-11-29）

v0.0.11 做了全仓术语清理：**用户可见文本里的直译与洋泾浜写法统一改为规范中文**，
并修掉一处会误导实验的过期注记。替换明细与规则见 [`USER_GUIDE.md` §11 术语对照](USER_GUIDE.md)。

| 改动 | 处数 | 原因 |
|---|---|---|
| 接合气氛 → **接合条件** | 45 | "气氛"仅适用于厌氧箱气体组成；好氧/厌氧是接合条件 |
| 转化子 → **接合子** | 25 | 本是 conjugation，不是 transformation |
| 集落 → **菌落** | 9 | 与全文已有的「菌落」统一（原文两种混用） |
| 涂板 → **涂布** | 27 | 平板接种的规范说法是「涂布」，「涂板」不规范 |
| 粘性末端 → **黏性末端** | 24 | GB/T 规范用字 |
| 单克隆 → **单菌落** | 24 | 微生物学里指菌落时用「单菌落」，「单克隆」易与抗体领域混淆 |
| 未收敛变量 → **待确认事项** | 23 | 算法术语，实验人员无法理解 |
| 落点 → **插入位点** | 60 | 口语化 |
| 菌况 → **菌株状态** | 4 | 口语化 |
| 滴板 → **滴加** | 3 | 非标准 |

**同时修掉的两处内容问题**（不只是措辞）：

1. `knowledge.conj.mating` 的 note 原写「该条件从未收敛，见 open_questions」，
   但 `conflicts` 实际输出为空 —— 注记已过期且自相矛盾。改为说明 SOP 写死好氧的适用边界。
2. `cli.py` 摘要里的标签从「首选落点」改为「首选插入位点」后多出 2 个字，
   **破坏了冒号对齐**；已同步调整宽度。

**保留未改的**：`菌苔`（标准术语，指 lawn；此前一度误改为「菌膜」，已还原）、
`共整合`、`同源臂` 等 —— 这些本来就是正确表述，不在清理范围。

---

### 4.1 rc.3 → rc.5 的兼容性复核记录（2026-11-28）

本次在 **DSH `0.2.2-rc.5`** 上逐项核对，结论是**无需改代码，两个 rc.3 的 API 表面逐字未变**：

| 核对项 | 方法 | 结论 |
|---|---|---|
| 版本判定 | `evaluatePluginCompatibility` 规则 + semver 实测 | ✅ rc.5 落在 `^0.2.2-rc.3` 内 |
| `@deepseek-ai/dsh-tools` | rc.3 vs rc.5 的 `src/*.ts` 逐行 diff（contracts/index/schema/presentation） | ✅ **完全相同**（419/413/647/390 行，0 差异） |
| `@deepseek-ai/dsh-subprocess` | 同上（types/index/control/error） | ✅ **完全相同**（298/173/25/84 行，0 差异） |
| 升级指南 | `docs/upgrade-guide/` 的 rc.3、rc.4 两节 | ✅ 只涉及 LLM 错误码与网页搜索，**未触及** tools / subprocess / skills |
| 插件行状态 | Inspect `Config.listConfigs` + `list_plugins` | ✅ `include:stib-planner` = `active`，配置 schema 正常 |
| 9 个工具注册 | Inspect `Tool.listTools` | ✅ 9/9 均在模型可调用列表中 |
| 真实执行 | `stib_selftest` / `stib_plan` / `stib_find_gene` / `stib_neutral_sites` / `stib_cargo_assembly` | ✅ 全部跑通（含 6.26 Mb 基因组与载体位点列举） |
| 冒烟套件 | `smoke.mjs` / `smoke-path.mjs` / `smoke-selfcontained.mjs` / `smoke-live.mjs` / `smoke-cargo-path.mjs` | ✅ 5/5 exit=0 |
| 运行时 Node | 宿主 Electron 内置 | ✅ `24.21.0`，满足 `engines.node >=24.9.0` |

**运行期加载的是插件自带的那份副本，不是宿主的**：Host 加载 `dsh-plugin/lib/index.js` 时，
Node 按「就近 `node_modules` 优先」解析，`import { defineTool } from '@deepseek-ai/dsh-tools'`
会命中 `dsh-plugin/node_modules/` 里的副本。所以**宿主升级不会自动带动插件**。

复核时发现该副本最初停在 **rc.3**（`devDependencies` 精确锁的副作用），已一并升到 **rc.5**，
与宿主一致。三点说明：

1. 升级前后 `npm run build` 产出的 `lib/index.js` **逐字节相同** —— 这从产物侧再次证明
   rc.3 与 rc.5 的这两个 API 表面没有变化，本次升版是**纯对齐**，不是修 bug。
2. `dsh-tools` 的 peer 里还挂着 `dsh-agent` / `dsh-llm` / `dsh-scope` / `dsh-session` /
   `dsh-system-prompt` / `dsh-user-approval`。这些插件**一个都没 import**，NCC 也没把它们
   打进产物，所以它们是空的解析占位，不影响运行。
3. 这仍是**版本闸门**：哪天宿主升到 `0.3.x`，即使 peer 判定放行，插件也会继续跑旧副本。
   升版时请先 `npm install --save-dev --save-exact @deepseek-ai/dsh-tools@<新版本>
   @deepseek-ai/dsh-subprocess@<新版本>`，再 `npm run build` 并重跑 §6 的 E 组。

> 注：`dsh-plugin/node_modules/` 已被 `.gitignore` 忽略，所以这次对齐只体现在
> `package.json` 的 `devDependencies` 与 `package-lock.json` 上，不会进版本库的二进制文件。


---

## 5. Python 解释器：为什么必须探测

插件调用的是 `python -m stib.cli`，需要 **3.10+**。但常见环境里的默认 Python 往往是 3.9：

| 环境 | 默认 `python` / `python3` | 结果 |
|---|---|---|
| Windows（本机实测） | `python` = **3.9.2** | 低于要求 |
| macOS（Xcode 命令行工具） | `python3` = **3.9.6** | 低于要求 |
| DSH 自带运行时 | **3.12.14** | ✅ |

所以插件按顺序探测，取第一个 ≥3.10 的：

```
python3 → python → DSH 自带运行时（DSH_HOME 与 ~/.dsh 均可）
        → macOS Homebrew（/opt/homebrew/bin/python3、/usr/local/bin/python3）
        → python3.13 / 3.12 / 3.11 / 3.10
```

**注意**：插件运行在 DSH Host 进程里时**看不到 `DSH_HOME`**（它只注入给终端/工具会话），
所以 `~/.dsh` 这个与进程环境无关的兜底是必需的（v0.0.3 修）。

要指定解释器：在插件 config 里设 `python`（绝对路径）。

---

## 6. 自检：怎么判断"这个版本在这台机器上是好的"

```bash
# A. 单元自检（不需要任何外部文件）
python -m stib.cli selftest          # 期望 RESULT: ALL PASS（15/15 + 0 problems + 12/12）

# B. 论文锚点（需要参考文献基因组）
python scripts/verify_against_paper.py --genome data/NC_004663.1.fasta   # 期望 ALL PASS

# C. 脱靶引擎交叉验证（与暴力穷举逐条比对）
python scripts/crosscheck_offtarget.py --seed 42 --length 30000 --n 80 --max-mm 4

# D. 引物特异性 / 任意位点
python scripts/verify_primer_specificity.py     # 期望 13/13
python scripts/verify_insertion_anchors.py      # 期望 39/39

# E. 插件契约（在 dsh-plugin/ 下）
node smoke.mjs && node smoke-path.mjs && node smoke-selfcontained.mjs \
  && node smoke-live.mjs && node smoke-cargo-path.mjs
```

三类插入任务（v0.0.8 起纳入验收）：

| 任务 | 命令 | 期望 |
|---|---|---|
| 保留 CmR | `cargo --site after_selection` | 三片段 6 条引物、CmR 保留 |
| 不保留 CmR | `cargo --site after_le` | 两片段 4 条引物、CmR 移除 |
| 中性位点 | `neutral --genome <Gb>` + `plan --start/--end` | 插入位点标「区间中央」 |

---

## 7. 数据文件的版本约束

| 文件 | 与谁绑定 | 换掉会怎样 |
|---|---|---|
| `stib/data/construct_psh43.yml` | **必须与载体文件配套** | 坐标对不上 → 切错位置或校验失败 |
| `testdata/psh4300C.dna` | 同上（LE/RE/CmR 坐标都来自它） | — |

换载体时改 spec 里的 `cargo_slot` / `arms` 坐标；`--list-sites` 可先核对解析结果。
**不要**把别的载体的坐标直接套到这份 spec 上。

---

## 8. 版本号语义

- 当前处于 **`0.0.x` 预发布**：API 与输出格式仍可能变，**不承诺兼容**。
- 每次发布都在 `ROADMAP.md` §9 记录改了什么、怎么验证。
- 预发布**不进 `latest`**：若将来发 npm，用 `--tag next`。
