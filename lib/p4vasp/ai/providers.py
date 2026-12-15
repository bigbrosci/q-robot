"""Model backends.  Each keeps its own conversation history and runs the tool loop.

AnthropicProvider: Claude through the official ``anthropic`` SDK (optional dependency,
  install/install-ai.sh; credentials from ANTHROPIC_API_KEY, `ant auth login`, or ~/.p4vasp/anthropic_api_key).
  Manual tool loop, because file-changing tools wait for the user's confirmation.
  Always the cheapest Claude tier (Haiku), with prompt caching: the tool list, system prompt
  and earlier turns are read from the cache on every later request of a conversation.
OpenAIProvider: any OpenAI-compatible /chat/completions service (DeepSeek, Qwen on
  DashScope, ...) through the standard library; the key comes from an environment variable
  or ~/.p4vasp/api_keys.json.
OllamaProvider: a local model through Ollama's /api/chat (standard library only); no
  key, nothing leaves the machine.
"""
import json
import urllib.error
import urllib.request

SYSTEM_PROMPT = (
    "You are the assistant inside p4vasp, a desktop program for VASP calculations. "
    "Use the tools to read the user's calculation files instead of guessing their content, "
    "and to run p4vasp's functions for the user: command-line tools work on files in the "
    "calculation folder (paths relative to it, new output names, nothing is overwritten), and "
    "find_interface_functions / open_interface_function open any page or button of the window. "
    "Prefer a tool over telling the user where to click. Tools that write files wait for the "
    "user's confirmation; if the user declines, do not retry. After a tool writes files, tell the "
    "user each file name and the folder it was written to (the tool result lists them). New files go into the "
    "p4vasp_ai subfolder; refer to them by the path the result gives. "
    "For numbers from finished runs (band gap, DOS and d-band centre, work function, convergence, "
    "frequencies, thermochemistry) call the analysis tools and report the values with their units "
    "and the definition the tool gives; never estimate them from memory. "
    "When you suggest INCAR or structure settings, say why, and say when a value depends on "
    "the system and needs the user's own check. You may change INCAR only through "
    "set_incar_tag; the user confirms each change. Answer in the user's language.")


class ProviderError(Exception):
    """A backend problem the GUI should show (missing package, no key, server down)."""


class _Never(Exception):
    """Stands in for SDK error classes when the SDK is not installed (injected test client)."""


def _sdk_errors():
    try:
        import anthropic
    except ImportError:
        anthropic = None
    names = ('AuthenticationError', 'RateLimitError', 'APIStatusError', 'APIConnectionError')
    return {n: getattr(anthropic, n, _Never) for n in names}


# Claude models offered in Settings: only the cheapest tier (user decision 2026-12-15).
MODELS = (('claude-haiku-5-5', 'Claude Haiku 5.5'),)
# OpenAI-compatible services offered in Settings: (id, name, server address, model).
# Model names change; the user can type any other address and model.
OPENAI_PRESETS = (('deepseek', 'DeepSeek', 'https://api.deepseek.com', 'deepseek-chat'),
                  ('qwen', 'Qwen (Alibaba DashScope)', 'https://dashscope.aliyuncs.com/compatible-mode/v1', 'qwen-plus'),
                  ('qwen-intl', 'Qwen (DashScope international)',
                   'https://dashscope-intl.aliyuncs.com/compatible-mode/v1', 'qwen-plus'))


def preset_of(url):
    """The preset id whose address is this url, or 'custom'."""
    url = (url or '').rstrip('/')
    for key, _name, address, _model in OPENAI_PRESETS:
        if url == address:
            return key
    return 'custom'
# Models with server-side refusal fallbacks (Claude Haiku 5.5 has none: the parameter is left out).
FALLBACK_MODELS = {'claude-fable-5-2', 'claude-fable-5-1', 'claude-opus-5-5', 'claude-opus-5', 'claude-sonnet-5-5'}


class AnthropicProvider:
    name = 'anthropic'
    FALLBACK_BETA = 'server-side-fallback-2026-07-01'

    def _fallback(self):
        """Refusal fallbacks on by default where the model has them (routed by refusal category)."""
        if self.settings.anthropic_model in FALLBACK_MODELS:
            return dict(betas=[self.FALLBACK_BETA], fallbacks='default')
        return {}

    def __init__(self, settings, client=None):
        self.settings = settings
        self.messages = []
        self._client = client

    def client(self):
        if self._client is None:
            from p4vasp.ai import sdk
            sdk.use_installed()
            from p4vasp.ai.settings import saved_api_key
            key = saved_api_key()
            try:
                import anthropic
            except ImportError as error:
                command = sdk.worker_command()  # Windows package: the SDK lives in the model worker
                if command is None:
                    raise ProviderError(sdk.missing_message()) from error
                from p4vasp.ai.worker_client import WorkerClient
                self._client = WorkerClient(command, key)
                return self._client
            self._client = anthropic.Anthropic(api_key=key) if key else anthropic.Anthropic()
        return self._client

    def _tools(self, toolbox):
        return [{'name': t.name, 'description': t.description, 'input_schema': t.input_schema,
                 'strict': True} for t in toolbox.definitions()]

    def ask(self, text, toolbox, confirm):
        from p4vasp.ai.worker_client import WorkerError
        errors = _sdk_errors()
        client = self.client()
        self.messages.append({'role': 'user', 'content': text})
        calls = []
        for _ in range(self.settings.max_tool_rounds):
            try:
                # Refusal fallbacks on by default: a declined request is retried server-side
                # on a model chosen by the refusal category.
                response = client.beta.messages.create(
                    model=self.settings.anthropic_model, max_tokens=16000,
                    system=SYSTEM_PROMPT, tools=self._tools(toolbox), messages=self.messages,
                    output_config={'effort': self.settings.effort},
                    # Prompt caching: the prefix up to the last block is cached, so later
                    # requests read the tool list, system prompt and earlier turns at ~1/10 price.
                    cache_control={'type': 'ephemeral'}, **self._fallback())
            except errors['AuthenticationError'] as error:
                raise ProviderError(_api_error('AuthenticationError')) from error
            except errors['RateLimitError'] as error:
                raise ProviderError(_api_error('RateLimitError')) from error
            except errors['APIStatusError'] as error:
                raise ProviderError(_api_error('APIStatusError', error.status_code, error.message)) from error
            except errors['APIConnectionError'] as error:
                raise ProviderError(_api_error('APIConnectionError')) from error
            except WorkerError as error:  # the same errors, from the Windows model worker
                raise ProviderError(_api_error(error.kind, error.status, error.message)) from error
            # Keep every block (thinking, fallback, tool_use) in the history unchanged.
            self.messages.append({'role': 'assistant', 'content': response.content})
            if response.stop_reason == 'refusal':
                return _text(response.content) or 'The model declined this request.', calls
            if response.stop_reason == 'pause_turn':
                continue
            uses = [b for b in response.content if getattr(b, 'type', '') == 'tool_use']
            if response.stop_reason != 'tool_use' or not uses:
                return _text(response.content), calls
            results = []
            for use in uses:
                output, is_error = toolbox.call(use.name, use.input, confirm)
                calls.append((use.name, use.input, is_error))
                results.append({'type': 'tool_result', 'tool_use_id': use.id,
                                'content': output, 'is_error': is_error})
            self.messages.append({'role': 'user', 'content': results})
        return 'Stopped after %d tool rounds.' % self.settings.max_tool_rounds, calls


def _api_error(kind, status=None, message=''):
    if kind == 'AuthenticationError':
        return 'Claude API key missing or invalid: run `ant auth login` or set ANTHROPIC_API_KEY.'
    if kind == 'RateLimitError':
        return 'Claude API rate limit reached; try again later.'
    if kind == 'APIStatusError':
        return 'Claude API error %s: %s' % (status, message)
    if kind == 'APIConnectionError':
        return 'Cannot reach the Claude API (network).'
    return message


def _text(blocks):
    return '\n'.join(b.text for b in blocks if getattr(b, 'type', '') == 'text').strip()


LOCAL_TIMEOUT = 600  # seconds for one answer of the local model (the first one also loads it)


def direct(url):
    """True for this computer and the local network (localhost, 127.x, ::1, 10.x, 172.16-31.x, 192.168.x)."""
    import ipaddress
    import urllib.parse
    host = (urllib.parse.urlsplit(url).hostname or '').lower()
    if host == 'localhost' or host.endswith('.localhost') or host.endswith('.local'):
        return True
    try:
        address = ipaddress.ip_address(host)
    except ValueError:
        return False
    return address.is_loopback or address.is_private or address.is_link_local


def opener(url):
    """No proxy for a local server, as browsers do: a system proxy (a VPN tool on Windows sets
    one in the registry, which urllib follows) would otherwise get the request for localhost."""
    if direct(url):
        return urllib.request.build_opener(urllib.request.ProxyHandler({}))
    return urllib.request.build_opener()


class OllamaProvider:
    name = 'ollama'

    def __init__(self, settings, post=None):
        self.settings = settings
        self.messages = [{'role': 'system', 'content': SYSTEM_PROMPT}]
        self._post = post or self._http_post

    def _http_post(self, url, payload):
        request = urllib.request.Request(url, data=json.dumps(payload).encode('utf-8'),
                                         headers={'Content-Type': 'application/json'})
        try:
            with opener(url).open(request, timeout=LOCAL_TIMEOUT) as response:
                return json.loads(response.read().decode('utf-8'))
        except urllib.error.HTTPError as error:
            body = error.read()[:300].decode('utf-8', 'replace')
            if 'context length' in body:
                raise ProviderError('The local model\'s context (%d tokens) is too short for the p4vasp tools and '
                                    'this conversation. Start a new conversation, or raise "ollama_context" in '
                                    '~/.p4vasp/ai_settings.json if the computer has the memory.'
                                    % int(self.settings.ollama_context)) from error
            raise ProviderError('Local model error %s: %s' % (error.code, body)) from error
        except (urllib.error.URLError, OSError) as error:
            reason = getattr(error, 'reason', None) or error
            if isinstance(reason, TimeoutError) or isinstance(error, TimeoutError):  # socket.timeout too
                raise ProviderError('The local model at %s did not answer within %d s. Large models load and answer '
                                    'slowly without enough GPU memory; try a smaller one (e.g. qwen3).'
                                    % (self.settings.ollama_url, LOCAL_TIMEOUT)) from error
            raise ProviderError('Cannot reach the local model at %s (%s). Is Ollama running?'
                                % (self.settings.ollama_url, reason)) from error

    def _tools(self, toolbox):
        return [{'type': 'function', 'function': {'name': t.name, 'description': t.description,
                                                  'parameters': t.input_schema}}
                for t in toolbox.definitions()]

    def ask(self, text, toolbox, confirm):
        url = self.settings.ollama_url.rstrip('/')+'/api/chat'
        self.messages.append({'role': 'user', 'content': text})
        calls = []
        for _ in range(self.settings.max_tool_rounds):
            data = self._post(url, {'model': self.settings.ollama_model, 'stream': False,
                                    'messages': self.messages, 'tools': self._tools(toolbox),
                                    # Ollama's default context (2048-4096) cannot hold the tool list
                                    'options': {'num_ctx': int(self.settings.ollama_context)}})
            message = data.get('message') or {}
            self.messages.append(message)
            uses = message.get('tool_calls') or []
            if not uses:
                return (message.get('content') or '').strip(), calls
            for use in uses:
                function = use.get('function') or {}
                arguments = function.get('arguments') or {}
                if isinstance(arguments, str):  # some models send a JSON string
                    try:
                        arguments = json.loads(arguments)
                    except ValueError:
                        arguments = None
                output, is_error = toolbox.call(function.get('name', ''), arguments, confirm)
                calls.append((function.get('name', ''), arguments, is_error))
                self.messages.append({'role': 'tool', 'tool_name': function.get('name', ''),
                                      'content': ('Error: ' if is_error else '')+output})
        return 'Stopped after %d tool rounds.' % self.settings.max_tool_rounds, calls


CLOUD_TIMEOUT = 300  # seconds for one answer of an OpenAI-compatible service


class OpenAIProvider:
    """OpenAI-compatible chat completions with tool calls (DeepSeek, Qwen, ...)."""
    name = 'openai'

    def __init__(self, settings, post=None, key=None):
        self.settings = settings
        self.messages = [{'role': 'system', 'content': SYSTEM_PROMPT}]
        self._post = post or self._http_post
        self._key = key

    def key(self):
        if self._key is not None:
            return self._key
        from p4vasp.ai.settings import key_env, keys_path, openai_key
        key, _source = openai_key(self.settings.openai_url)
        if not key:
            raise ProviderError('No API key for %s: set %s, or save the key in the AI assistant settings '
                                '(kept in %s, readable only by you).'
                                % (self.settings.openai_url, key_env(self.settings.openai_url), keys_path()))
        return key

    def _http_post(self, url, payload):
        request = urllib.request.Request(url, data=json.dumps(payload).encode('utf-8'),
                                         headers={'Content-Type': 'application/json',
                                                  'Authorization': 'Bearer %s' % self.key()})
        try:
            with opener(url).open(request, timeout=CLOUD_TIMEOUT) as response:
                return json.loads(response.read().decode('utf-8'))
        except urllib.error.HTTPError as error:
            body = error.read()[:300].decode('utf-8', 'replace')
            if error.code == 401:
                raise ProviderError('API key for %s missing or invalid.' % self.settings.openai_url) from error
            if error.code == 402:
                raise ProviderError('The account at %s has no balance left (402).' % self.settings.openai_url) from error
            if error.code == 429:
                raise ProviderError('Rate limit or quota reached at %s; try again later.' % self.settings.openai_url) from error
            raise ProviderError('API error %s: %s' % (error.code, body)) from error
        except (urllib.error.URLError, OSError) as error:
            reason = getattr(error, 'reason', None) or error
            if isinstance(reason, TimeoutError) or isinstance(error, TimeoutError):
                raise ProviderError('%s did not answer within %d s.' % (self.settings.openai_url, CLOUD_TIMEOUT)) from error
            raise ProviderError('Cannot reach %s (%s).' % (self.settings.openai_url, reason)) from error
        except ValueError as error:
            raise ProviderError('%s did not answer with JSON.' % self.settings.openai_url) from error

    def _tools(self, toolbox):
        return [{'type': 'function', 'function': {'name': t.name, 'description': t.description,
                                                  'parameters': t.input_schema}}
                for t in toolbox.definitions()]

    def ask(self, text, toolbox, confirm):
        url = self.settings.openai_url.rstrip('/')+'/chat/completions'
        # Reasoning text is needed only within the turn that made it (DeepSeek's tool calls).
        for message in self.messages:
            message.pop('reasoning_content', None)
        self.messages.append({'role': 'user', 'content': text})
        calls = []
        for _ in range(self.settings.max_tool_rounds):
            data = self._post(url, {'model': self.settings.openai_model, 'messages': self.messages,
                                    'tools': self._tools(toolbox), 'stream': False})
            if isinstance(data, dict) and data.get('error'):
                error = data['error']
                raise ProviderError('API error: %s' % (error.get('message') if isinstance(error, dict) else error))
            try:
                message = data['choices'][0]['message'] or {}
            except (KeyError, IndexError, TypeError):
                raise ProviderError('Unexpected answer from %s.' % self.settings.openai_url) from None
            keep = {'role': 'assistant', 'content': message.get('content') or ''}
            uses = message.get('tool_calls') or []
            if uses:
                keep['tool_calls'] = uses
            if message.get('reasoning_content'):
                keep['reasoning_content'] = message['reasoning_content']
            self.messages.append(keep)
            if not uses:
                return (message.get('content') or '').strip(), calls
            for use in uses:
                function = use.get('function') or {}
                name = function.get('name', '')
                arguments = function.get('arguments')
                if isinstance(arguments, str):
                    try:
                        arguments = json.loads(arguments) if arguments.strip() else {}
                    except ValueError:
                        arguments = None
                output, is_error = toolbox.call(name, arguments, confirm)
                calls.append((name, arguments, is_error))
                self.messages.append({'role': 'tool', 'tool_call_id': use.get('id', ''),
                                      'content': ('Error: ' if is_error else '')+output})
        return 'Stopped after %d tool rounds.' % self.settings.max_tool_rounds, calls


def make_provider(settings, **kwargs):
    if settings.provider == 'anthropic':
        return AnthropicProvider(settings, **kwargs)
    if settings.provider == 'openai':
        return OpenAIProvider(settings, **kwargs)
    if settings.provider == 'ollama':
        return OllamaProvider(settings, **kwargs)
    raise ProviderError('Unknown provider: %s' % settings.provider)
