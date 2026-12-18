# p4vasp project guidance

- Read `agent/memory.md` for the update history, code locations, known unresolved issues, and previous verification results before investigating fixes. Keep it current when maintenance work changes this context.

- Layout: `p4v.py` (app entry) stays at the root; command-line launchers and future CLI scripts go in `bin/` (`bin/p4v.sh`, `bin/p4v-windows.cmd`); everything for installing, building and packaging goes in `install/` (entry `install/install.sh`, guide `install/install.md`); guides in `doc/`; agent state and history in `agent/`. `AGENTS.md` and `.agents/skills/` stay at the root because the tools load them only from there. Do not add new top-level scripts.
- Open this checkout at `~/opt/p4vasp`. Use paths relative to the checkout; some older update notes contain a path from another computer.
- Branch `gtk4` (V2): the interface is GTK4 + libadwaita in `lib/p4vasp/gtk4/`, started by `p4v.py` (`--v2` still accepted). Read `doc/GTK4-migration-plan-zh.md` (plan and per-batch notes) and the V2 section at the end of `doc/GTK3-migration.md` (strings and tests). The 1.x GTK3 / Glade / applet interface was removed from this branch on 2026-12-14 and lives only on `p4vasp-py3`; the rest of `doc/GTK3-migration.md` describes 1.x. The native extension `cp4vasp` still reads files for V2; since stage 5 batch 2 (2026-12-14) it has no FLTK/OpenGL code, and the install scripts and Windows packaging target GTK4 + libadwaita (packaged checks: `lib/p4vasp/release_check.py`).
- For a UI change, trace the panel or page in `lib/p4vasp/gtk4/`, its wiring in `window.py` (actions, menu, Ctrl+K search) and its `tr()` strings in `data/i18n/`. Check the displayed widget and its initial state, not just that the code imports. Keep neighboring controls usable when changing layout.
- Run focused checks for changed files, then the V2 tests (`test/testV2*.py`) under Xvfb (OpenGL) and `gtk4-broadwayd` (Cairo fallback) when available. Report any GUI checks that could not run; a passing syntax check alone does not establish the visual behavior.

For GTK interface changes or regressions, use the `p4vasp-gtk-ui` skill.

## 文档分工与按需接手

- `AGENTS.md` 管项目规则；`agent/memory.md` 管当前状态、代码位置和证据索引；`agent/update_history/` 保留历史；安装与操作指南说明用法；skill 保存可复用方法。不要另建职责重复的 agent.md、状态记忆或状态 skill。
- 启动或恢复上下文时，先读适用规则及 memory 的相关摘要，再查目标涉及的源码和文档。同会话已读且未变化的内容直接复用；缺失入口应报告并定位替代来源，不编造状态。
- 用户仅说“开工”时，按 memory 和 Git 状态定位最近的未完成任务，做有限只读检查，简短报告任务、已确认状态、待办和下一步。IDE 打开的其他项目文件不自动成为目标；候选不明确时先做共同检查，再询问。已有明确开发指令时直接执行其授权范围。

## 证据、跨设备与交付

- 区分用户报告、助手源码/只读检查、静态/合成测试和实际 GUI 操作。记录日期、相关文件、结果证据、限制及未完成项；用户执行的检查明确注明来源。建议命令标为待执行，历史通过不写成本次通过。
- 设备环境分别核验：Linux 上通过不代表 macOS 或另一台电脑通过。按任务需要检查当前路径、解释器、GTK/Cairo、原生扩展和显示环境；设备记录注明必要的设备/平台、日期及实际检查范围，未知项写未核验。记录中不包含凭据。
- 通用命令和新导航尽量使用仓库相对路径；已有历史证据中的路径不批量改写。共享代码/记忆不证明另一设备已安装依赖或重编译原生扩展。
- 交付时按实际变更同步 memory、更新记录和相关安装/操作指南；入口改变时同步其使用说明，规则改变时更新本文件。只记录新增或改变的状态，避免复制长背景；任务中断也留下已完成与待完成边界。无状态变化的普通问答不必机械追加记录。
- 文档变更核对来源、链接与差异，并注明检查范围；不机械重跑应用测试。实现变更仍需完成相关验证。
- 换机或中断前，在 `agent/memory.md` 的简短接手检查点更新：当前任务、已完成产物、证据日期/范围、未验证或受阻项、下一步及其授权边界。检查点引用详细记录，不复制整段历史；已有明确任务时继续执行，不把检查点当成自动执行旧待办的授权。
- 迁移和交付按完整依赖核对：Python/helper、资源/预设、原生源码与目标机重编译要求、重放所需结构与视角文件。文件存在不等于可读、可导入或运行成功；同步来的虚拟环境和原生二进制不视为目标机可用环境。
- 展示产物与科学输入分开说明：图片、隐藏原子、相机居中及重放快照不能替代完整计算输入；检查相关实现并明确未保存的参数，不从渲染成功推断结构或科学结果正确。

## 依赖维护

- 依赖分层入口为`doc/dependencies/README.md`，目录数据为`doc/dependencies/catalog.json`。新增、升级或移除Python/原生/打包依赖时，同步用途、环境角色及实际执行脚本的来源；精确版本以安装/构建执行源为准，不在多个说明中重复维护。
- 依赖环境确实变化、换机或发布建立基线时，用目标解释器运行`tools/dependency_snapshot.py`采集新快照；不覆盖旧记录、不为普通代码变更重复采集。快照不是锁文件或功能验收，不依据没有直接import或重复库名擅自删除间接依赖/隔离运行时。相关改动运行清单检查及`test/testDependencySnapshot.py`，再做受影响功能验证。

## 节省 token 与工具调用

- 在保证任务完成和验证充分的前提下，减少不必要的工具调用。优先复用当前会话信息和 memory，聚焦检索任务相关文件，合并独立检查并限制输出长度；避免重复读取、无目标全目录扫描、高频轮询和无新变化时反复测试。
- 对耗时、输出量大或需要用户实际桌面操作的步骤，可提供简短、可复制的命令，请用户执行并反馈关键结果，再据此继续分析。能直接高效完成的常规操作仍由助手执行，避免增加用户负担。
- GUI 测试不得在用户桌面弹出窗口打扰其工作：有无显示后端（如 Broadway、Xvfb）时用之；没有时（如当前 macOS Homebrew GTK）先征得同意，或给出命令由用户在方便时运行。
- 节省用量不能省略必要验证，不能把未执行的检查记为通过；区分用户反馈与助手独立核验。不因等待可选反馈而停止其他可独立完成的工作。

## Update notes and GitHub publishing

- After creating or updating an `agent/update_history/update_*.md` note for completed work, run the relevant checks, commit the note together with its related implementation/test changes, and automatically push to `origin` on branch `p4vasp-py3` (`https://github.com/p4vasp/p4vasp.git`; moved from `bigbrosci/p4vasp` on 2026-12-12, which is kept read-only). The website https://p4vasp.github.io is the separate repository `p4vasp/p4vasp.github.io`. This is the user's requested publishing workflow; do not ask for routine confirmation, but respect required tool approval controls and destination-specific approval requirements.
- Branches (user decision 2026-12-13): `p4vasp-py3` carries 1.x, so users always have a working version; publishing and versioning rules above apply there. V2 (full GTK4 migration, will be 2.0.0; this replaces the 2026-12-08 bug-fix-only decision for V2, and the project is unrelated to qrob_v3) is developed on branch `gtk4`; do not merge `gtk4` into `p4vasp-py3` or tag 2.x without the user's explicit instruction. Bug fixes needed in both go to `p4vasp-py3` first, then merge `p4vasp-py3` into `gtk4`. Parallel versions (user decision 2026-12-14): V1 (`p4vasp-py3`, GTK3, 1.x) and V2 (`gtk4`, GTK4, 2.x) are kept as two parallel versions with the same functions; there is no plan to merge them, and users pick whichever they prefer. V1 stays the default install. The `gtk4` branch may drop the V1-only code (GTK3 UI, Glade, applets, FLTK/GLUT); fixes to shared GTK-free modules still merge `p4vasp-py3` into `gtk4`, while fixes to V1-only GUI files are redone by hand in V2 when V2 needs them. Feature parity (user decision 2026-12-14): every new function added to V2 from now on is added to 1.x too (in `p4vasp-py3`, released as a MINOR version), with the logic in shared GTK-free modules where possible so both interfaces call the same code. V2 pace (user decision 2026-12-14): carry on batch after batch following the assistant's recommendations without waiting for “开始”; still ask before merging into `p4vasp-py3`, tagging 2.x, or deciding anything the plan does not cover.
- Stage only files related to the completed update. Preserve unrelated working-tree changes. Use a normal push; do not force-push or overwrite remote work.
- If the remote or branch differs from the destination above, or a push is blocked, explain the issue rather than silently publishing elsewhere or claiming success.
- Report the commit and whether the GitHub push succeeded.
- 1.0.0 was released on 2026-12-11 (tag `v1.0.0`). Every later published update follows the versioning rule below; do not add an [Unreleased] section unless the user asks to hold a version again.
- Versioning after 1.0.0 (user decision 2026-12-10): every published update bumps the Semantic Version in `lib/p4vasp/version.py` (bug fix/docs/wording, or rearranging existing menus or pages without adding a function → PATCH (user decision 2026-12-11); a new function the user asked for → MINOR; incompatible settings/files/commands → MAJOR; one bump per update, the highest that applies), adds a section at the top of `CHANGELOG.md`, and tags the commit with an annotated tag `vX.Y.Z` pushed together with the branch (`git push origin p4vasp-py3 vX.Y.Z`). Never move or reuse an existing tag; a fix after tagging is a new version. Automatic release (user decision 2026-12-15): `.github/workflows/release-windows.yml` runs when a push to `p4vasp-py3` changes `version.py`; it creates the missing annotated tag on the pushed commit, builds the Windows package on GitHub (same steps as `update-windows.sh --build-current`) and publishes the release `p4vasp X.Y.Z` with the ZIP, `.sha256` and the CHANGELOG section. So a version bump only needs the branch push: do not push the tag separately (cloud sessions cannot anyway), and the user no longer builds or uploads by hand. After pushing, check the run with `gh api repos/p4vasp/p4vasp/commits/<sha>/check-runs` and the logs in the `ci-logs` branch (folder `run-<id>`); report failures instead of claiming the release exists. A version bump must not be pushed before its CHANGELOG section (the workflow refuses a mismatch). Changes only to `.github/workflows/` need no new version. Changes to agent records alone (`agent/`, `AGENTS.md`) do not need a new version. `test/testAboutCredits.py` checks that the newest CHANGELOG heading matches `version.py`.
