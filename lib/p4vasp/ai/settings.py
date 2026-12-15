"""AI assistant settings: ~/.p4vasp/ai_settings.json (no secrets in it).

The cloud key is not stored here.  The Anthropic SDK finds credentials itself
(ANTHROPIC_API_KEY, or a profile from `ant auth login`); an optional owner-only file
~/.p4vasp/anthropic_api_key is passed to the SDK when present.
"""
from dataclasses import asdict, dataclass, fields
import json
import os
from pathlib import Path
import tempfile

PROVIDERS = ('anthropic', 'ollama')
EFFORTS = ('low', 'medium', 'high', 'xhigh', 'max')


@dataclass
class AISettings:
    enabled: bool = False                 # off until the user turns it on
    provider: str = 'anthropic'           # 'anthropic' (cloud) or 'ollama' (local)
    anthropic_model: str = 'claude-opus-5-5'
    effort: str = 'medium'                # Claude: output_config.effort
    ollama_url: str = 'http://localhost:11434'
    ollama_model: str = 'qwen3'           # any local model with tool calling
    ollama_context: int = 16384           # num_ctx: the tool list alone is ~7000 tokens
    max_tool_rounds: int = 12             # stop a runaway tool loop

    def validate(self):
        if self.provider not in PROVIDERS:
            raise ValueError('provider must be one of %s' % ', '.join(PROVIDERS))
        if self.effort not in EFFORTS:
            raise ValueError('effort must be one of %s' % ', '.join(EFFORTS))
        if not self.ollama_url.startswith(('http://', 'https://')):
            raise ValueError('ollama_url must start with http:// or https://')
        if not 4096 <= int(self.ollama_context) <= 262144:
            raise ValueError('ollama_context must be 4096-262144')
        if not 1 <= int(self.max_tool_rounds) <= 50:
            raise ValueError('max_tool_rounds must be 1-50')
        return self

    @property
    def model(self):
        return self.anthropic_model if self.provider == 'anthropic' else self.ollama_model


def settings_path():
    return Path.home()/'.p4vasp'/'ai_settings.json'


def key_path():
    return Path.home()/'.p4vasp'/'anthropic_api_key'


def load(path=None):
    path = Path(path) if path else settings_path()
    try:
        data = json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return AISettings()
    known = {f.name for f in fields(AISettings)}
    try:
        return AISettings(**{k: v for k, v in data.items() if k in known}).validate()
    except (TypeError, ValueError):
        return AISettings()


def save(settings, path=None):
    settings.validate()
    path = Path(path) if path else settings_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', dir=path.parent, delete=False) as handle:
        json.dump(asdict(settings), handle, indent=2, sort_keys=True)
    os.replace(handle.name, path)
    return path


def saved_api_key():
    """The optional key file's content, or '' (then the SDK resolves credentials itself)."""
    try:
        return key_path().read_text(encoding='utf-8').strip()
    except OSError:
        return ''
