# AI 助手接口（V2，`gtk4` 分支）

2026-12-13 用户决定：V2 主窗口加入 AI 助手，同时支持云端模型和本地模型。本文说明已经定好的接口；GTK4 界面尚未开始做，界面草图见 V2 界面草图（AI 助手面板、结构／建模面板里的“AI 预优化”按钮）。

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
| 拒答处理 | 默认开启服务端 refusal fallback（`server-side-fallback-2026-07-01`，`fallbacks: "default"`）：请求被拒时由服务端自动换模型重试 | — |

云端采用手动工具循环（不用 SDK 的 tool runner），因为修改文件的工具要等用户确认。

## 目前的工具

| 工具 | 是否改文件 | 说明 |
|---|---|---|
| `list_calculation_files` | 否 | 列出计算目录里的 VASP 文件 |
| `read_vasp_file` | 否 | 读 INCAR、KPOINTS、POSCAR、CONTCAR、OUTCAR、OSZICAR、vasprun.xml；长文件只给最后 2 万字符 |
| `set_incar_tag` | 是，需确认 | 设置或删除一个 INCAR 标签；改之前把原文件存为 `INCAR.before-ai` |

限制：只能访问打开的计算目录本身（不能跨目录）；**POTCAR 永远不读取、不发送**。

以后加工具（如结构摘要、能量、DOS、AI 预优化）只需在 `ToolBox` 里登记，两种模型都能用。

## 测试

`test/testAIAssistant.py`：工具与路径限制、确认流程、设置读写、本地模型工具循环（假 HTTP），以及云端 SDK 工具循环和错误提示（真实 SDK 加模拟 HTTP，不联网；未安装 `anthropic` 时这两项跳过）。

## 尚未做

- GTK4 界面（助手面板、确认对话框、后台线程）。
- 流式显示回答、多轮对话保存、费用显示。
- 安装脚本里的 `anthropic` 可选安装项；真实 Claude API 和真实 Ollama 的联网验证。
