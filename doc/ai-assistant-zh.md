# AI 助手接口（V2，`gtk4` 分支）

2026-12-13 用户决定：V2 主窗口加入 AI 助手，同时支持云端模型和本地模型。本文说明接口；GTK4 界面在阶段 4 完成（2026-12-14，`lib/p4vasp/gtk4/ai_panel.py` 与“设置 › AI 助手”，见下文“界面”）。

## 结构

代码在 `lib/p4vasp/ai/`，不依赖 GTK，可以单独测试：

| 文件 | 作用 |
|---|---|
| `settings.py` | 用户设置 `~/.p4vasp/ai_settings.json`：是否开启（默认关闭）、云端或本地、模型、effort、本地地址。不保存密钥。 |
| `tools.py` | 模型可以调用的功能。只读功能直接执行；会改文件的功能必须先经用户确认。 |
| `providers.py` | 后端：`AnthropicProvider`（云端 Claude）和 `OllamaProvider`（本地）。各自保存对话历史、执行工具调用循环。 |
| `assistant.py` | 界面持有的对象：`Assistant(settings, 计算目录, confirm).ask(文字) -> Reply` |

界面以后只需要：

```python
from p4vasp.ai import Assistant, settings
assistant = Assistant(settings.load(), folder, confirm=ask_user_dialog)
reply = assistant.ask('帮我检查 INCAR')   # 在后台线程调用；会阻塞直到回答完成
show(reply.error or reply.text)
```

`confirm(tool, arguments) -> bool` 由界面实现：弹出对话框，显示要改的内容和理由（`arguments['reason']`），用户点确认才返回 True。

## 两种模型

| | 云端（Claude） | 本地（Ollama） |
|---|---|---|
| 依赖 | 可选 Python 包 `anthropic`（官方 SDK），只在使用云端时导入 | 无新依赖（标准库 HTTP） |
| 默认模型 | `claude-opus-5-5`，effort 默认 `medium` | `qwen3`（任何支持工具调用的本地模型都可以，在设置里改） |
| 凭据 | `ant auth login` 浏览器登录，或环境变量 `ANTHROPIC_API_KEY`，或可选文件 `~/.p4vasp/anthropic_api_key`（权限应为 0600） | 不需要；默认地址 `http://localhost:11434` |
| 数据 | 模型读取的文件内容会发送给 Anthropic，按用量计费 | 不出本机 |
| 拒答处理 | 默认开启服务端 refusal fallback（`server-side-fallback-2026-07-01`，`fallbacks: "default"`）：请求被拒时由服务端自动换模型重试。Claude Haiku 5.5 没有服务端 fallback，选它时不发这两项 | — |
| 可选模型 | Claude Opus 5.5（默认）、Sonnet 5.5、Haiku 5.5、Fable 5.2（`providers.MODELS`）；设置文件里写的其他模型名也保留 | 任意名称 |

云端采用手动工具循环（不用 SDK 的 tool runner），因为修改文件的工具要等用户确认。

## 目前的工具

| 工具 | 是否改文件 | 说明 |
|---|---|---|
| `list_calculation_files` | 否 | 列出计算目录里的 VASP 文件 |
| `read_vasp_file` | 否 | 读 INCAR、KPOINTS、POSCAR、CONTCAR、OUTCAR、OSZICAR、vasprun.xml；长文件只给最后 2 万字符 |
| `set_incar_tag` | 是，需确认 | 设置或删除一个 INCAR 标签；改之前把原文件存为 `INCAR.before-ai` |

限制：只能访问打开的计算目录本身（不能跨目录）；**POTCAR 永远不读取、不发送**。

以后加工具（如结构摘要、能量、DOS、AI 预优化）只需在 `ToolBox` 里登记，两种模型都能用。

## 界面（V2 阶段 4）

- 左侧“AI 助手”页（`AiPanel`）：开关“使用 AI 助手”（默认关闭，关闭时什么都不发送）、模型（云端 Claude / 本地 Ollama，旁边齿轮打开设置页）、当前模型与计算文件夹、对话记录、输入框（回车发送）、“新对话”、“复制给 AI 的结构摘要…”。
- 每个计算文件夹一段对话（切换标签就切换对话）；当前标签是计算文件或其文件夹里保存的结构才能提问。
- 提问在后台线程运行，界面不卡；模型要改 INCAR 时，后台线程等待，面板显示卡片：要改的标签和值、当前值、模型给出的理由、备份说明，“应用修改 / 忽略”。关闭窗口时等待中的修改按忽略处理。
- 设置改变（开关、模型、effort、地址）后，下一个问题开始新对话。
- “设置 › AI 助手”页：开关、云端 / 本地、Claude 模型、effort（低 / 中（默认）/ 高 / 特高 / 最高）、密钥来源说明（只说来自环境变量、文件还是 `ant auth login`，从不显示密钥）、Ollama 地址与模型名（地址必须以 http:// 或 https:// 开头，否则不保存并提示）。未安装 `anthropic` 时，选择云端会提示 `pip install anthropic`。
- 测试 `test/testV2Ai.py`：假的本地 provider（不联网），覆盖上面各项。

## 测试

`test/testAIAssistant.py`：工具与路径限制、确认流程、设置读写、本地模型工具循环（假 HTTP），以及云端 SDK 工具循环和错误提示（真实 SDK 加模拟 HTTP，不联网；未安装 `anthropic` 时这两项跳过）。

## 尚未做

- 流式显示回答、多轮对话保存、费用显示。
- 安装脚本里的 `anthropic` 可选安装项；真实 Claude API 和真实 Ollama 的联网验证。
