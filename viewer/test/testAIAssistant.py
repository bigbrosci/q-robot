"""AI assistant interface (V2): tools, confirmation, local and cloud providers, settings.

No network: the local provider gets a fake HTTP function, and the cloud provider runs the
real anthropic SDK against a mock HTTP transport (skipped when the SDK is not installed).
"""
import json
import os
import threading
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))

from p4vasp.ai import Assistant, AISettings  # noqa: E402
from p4vasp.ai import settings as ai_settings  # noqa: E402
from p4vasp.ai.providers import AnthropicProvider, OllamaProvider  # noqa: E402
from p4vasp.ai.tools import ToolBox  # noqa: E402


class Folder(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.folder = Path(self.tmp.name)
        (self.folder/'INCAR').write_text('ENCUT = 400\nISIF = 3\n')
        (self.folder/'POSCAR').write_text('Cu\n1\n')
        (self.folder/'POTCAR').write_text('licensed')
        self.asked = []

    def tearDown(self):
        self.tmp.cleanup()

    def confirm_yes(self, tool, arguments):
        self.asked.append((tool.name, dict(arguments)))
        return True


class ToolTests(Folder):
    def test_claude_strict_limit_preserves_tools_and_prioritizes_writes(self):
        from dataclasses import replace
        from unittest.mock import Mock
        provider = AnthropicProvider(AISettings())
        box = ToolBox(self.folder, interface=object())
        read = box.tools['read_vasp_file']
        write = box.tools['set_incar_tag']
        for count in (19, 20, 21, 32):
            with self.subTest(count=count):
                tools = [replace(read, name='read_%s' % i) for i in range(count-1)] + [write]
                catalog = Mock()
                catalog.definitions.return_value = tools
                specs = provider._tools(catalog)
                self.assertEqual([s['name'] for s in specs], [t.name for t in tools])
                self.assertEqual(sum(s.get('strict', False) for s in specs), min(count, 20))
                self.assertTrue(specs[-1]['strict'])
                self.assertEqual([s['input_schema'] for s in specs], [t.input_schema for t in tools])
        strict = {s['name'] for s in provider._tools(box) if s.get('strict')}
        self.assertIn('open_interface_function', strict)
        self.assertTrue(all(t.name in strict for t in box.definitions() if t.changes_files))

    def test_read_list_and_limits(self):
        box = ToolBox(self.folder)
        text, error = box.call('read_vasp_file', {'name': 'INCAR'}, self.confirm_yes)
        self.assertFalse(error); self.assertIn('ENCUT', text)
        listing = json.loads(box.call('list_calculation_files', {}, self.confirm_yes)[0])
        self.assertEqual([f['name'] for f in listing['files']], ['INCAR', 'POSCAR'])  # no POTCAR
        self.assertTrue(box.call('read_vasp_file', {'name': 'POTCAR'}, self.confirm_yes)[1])
        self.assertTrue(box.call('read_vasp_file', {'name': '../INCAR'}, self.confirm_yes)[1])
        self.assertTrue(box.call('read_vasp_file', {'name': 'INCAR', 'x': 1}, self.confirm_yes)[1])
        self.assertTrue(box.call('nope', {}, self.confirm_yes)[1])
        self.assertTrue(box.call('read_vasp_file', {'name': 'KPOINTS'}, self.confirm_yes)[1])
        self.assertEqual(self.asked, [])  # read-only tools never ask

    def test_incar_change_needs_confirmation(self):
        box = ToolBox(self.folder)
        args = {'tag': 'isif', 'value': '2', 'reason': 'fixed cell'}
        text, error = box.call('set_incar_tag', args, lambda tool, a: False)
        self.assertFalse(error); self.assertIn('declined', text)
        self.assertIn('ISIF = 3', (self.folder/'INCAR').read_text())
        text, error = box.call('set_incar_tag', args, self.confirm_yes)
        self.assertFalse(error)
        incar = (self.folder/'INCAR').read_text()
        self.assertIn('ISIF = 2', incar); self.assertNotIn('ISIF = 3', incar); self.assertIn('ENCUT = 400', incar)
        self.assertIn('ISIF = 3', (self.folder/'INCAR.before-ai').read_text())
        box.call('set_incar_tag', {'tag': 'ENCUT', 'value': '', 'reason': 'x'}, self.confirm_yes)
        self.assertNotIn('ENCUT', (self.folder/'INCAR').read_text())
        self.assertTrue(box.call('set_incar_tag', {'tag': 'A B', 'value': '1', 'reason': 'x'}, self.confirm_yes)[1])


class SettingsTests(Folder):
    def test_roundtrip_and_defaults(self):
        path = self.folder/'ai.json'
        self.assertFalse(ai_settings.load(path).enabled)  # missing file: off
        ai_settings.save(AISettings(enabled=True, provider='ollama', ollama_model='llama3.2'), path)
        loaded = ai_settings.load(path)
        self.assertEqual((loaded.enabled, loaded.provider, loaded.model), (True, 'ollama', 'llama3.2'))
        self.assertNotIn('key', path.read_text().lower())
        path.write_text('{"provider": "other"}')
        self.assertEqual(ai_settings.load(path).provider, 'anthropic')  # invalid: defaults
        with self.assertRaises(ValueError):
            AISettings(effort='huge').validate()

    def test_cheapest_claude_and_old_models_moved(self):
        path = self.folder/'ai.json'
        self.assertEqual(AISettings().anthropic_model, 'claude-haiku-5-5')
        from p4vasp.ai.providers import MODELS
        self.assertEqual([m for m, _ in MODELS], ['claude-haiku-5-5'])
        for old in ('claude-opus-5-5', 'claude-sonnet-5-5', 'claude-fable-5-2'):
            path.write_text(json.dumps({'enabled': True, 'anthropic_model': old, 'effort': 'high'}))
            loaded = ai_settings.load(path)
            self.assertEqual((loaded.anthropic_model, loaded.effort, loaded.enabled), ('claude-haiku-5-5', 'high', True))

    def test_openai_keys_owner_only(self):
        from unittest import mock
        with mock.patch.dict(os.environ, {'HOME': str(self.folder), 'USERPROFILE': str(self.folder)}):
            for name in ('DEEPSEEK_API_KEY', 'DASHSCOPE_API_KEY', 'OPENAI_API_KEY'):
                os.environ.pop(name, None)
            url = 'https://api.deepseek.com'
            self.assertEqual(ai_settings.openai_key(url), ('', ''))
            self.assertEqual(ai_settings.key_env(url), 'DEEPSEEK_API_KEY')
            self.assertEqual(ai_settings.key_env('https://dashscope.aliyuncs.com/compatible-mode/v1'), 'DASHSCOPE_API_KEY')
            self.assertEqual(ai_settings.key_env('https://example.org/v1'), 'OPENAI_API_KEY')
            path = ai_settings.save_key(url, ' sk-one ')
            ai_settings.save_key('https://dashscope.aliyuncs.com/compatible-mode/v1', 'sk-two')
            if os.name == 'posix':
                self.assertEqual(path.stat().st_mode & 0o777, 0o600)
            self.assertEqual(ai_settings.openai_key(url), ('sk-one', str(path)))
            self.assertEqual(ai_settings.saved_key('https://dashscope.aliyuncs.com/x'), 'sk-two')
            os.environ['DEEPSEEK_API_KEY'] = 'sk-env'
            self.assertEqual(ai_settings.openai_key(url), ('sk-env', 'DEEPSEEK_API_KEY'))
            del os.environ['DEEPSEEK_API_KEY']
            ai_settings.save_key(url, '')
            self.assertEqual(ai_settings.saved_key(url), '')
            settings = AISettings(provider='openai', openai_url=url)
            ai_settings.save(settings, self.folder/'ai.json')
            self.assertNotIn('sk-', (self.folder/'ai.json').read_text())


class OpenAITests(Folder):
    def test_tool_loop_and_reasoning(self):
        from p4vasp.ai.providers import OpenAIProvider
        sent = []
        answers = iter([
            {'choices': [{'message': {'role': 'assistant', 'content': None, 'reasoning_content': 'think',
                                      'tool_calls': [{'id': 'call_1', 'type': 'function', 'function': {
                                          'name': 'read_vasp_file', 'arguments': '{"name": "INCAR"}'}}]}}]},
            {'choices': [{'message': {'role': 'assistant', 'content': 'ENCUT is 400 eV.'}}]},
            {'choices': [{'message': {'role': 'assistant', 'content': 'Yes.'}}]},
        ])

        def post(url, payload):
            sent.append((url, json.loads(json.dumps(payload))))
            return next(answers)
        settings = AISettings(enabled=True, provider='openai')
        provider = OpenAIProvider(settings, post=post, key='sk-test')
        assistant = Assistant(settings, self.folder, self.confirm_yes, provider=provider)
        reply = assistant.ask('What is ENCUT?')
        self.assertEqual((reply.error, reply.text), ('', 'ENCUT is 400 eV.'))
        url, body = sent[0]
        self.assertEqual((url, body['model']), ('https://api.deepseek.com/chat/completions', 'deepseek-chat'))
        self.assertEqual(body['tools'][0]['type'], 'function')
        second = sent[1][1]['messages']
        self.assertEqual([m['role'] for m in second], ['system', 'user', 'assistant', 'tool'])
        self.assertEqual(second[2]['reasoning_content'], 'think')  # kept within the turn
        self.assertEqual(second[3]['tool_call_id'], 'call_1')
        self.assertIn('ENCUT = 400', second[3]['content'])
        assistant.ask('Sure?')
        self.assertFalse(any('reasoning_content' in m for m in sent[2][1]['messages']))  # dropped next turn

    def test_http_key_and_errors(self):
        from http.server import BaseHTTPRequestHandler, HTTPServer
        from p4vasp.ai.providers import OpenAIProvider
        seen = []

        class Fake(BaseHTTPRequestHandler):
            def do_POST(self):
                seen.append((self.path, self.headers.get('Authorization')))
                self.rfile.read(int(self.headers['Content-Length']))
                code = 401 if self.headers.get('Authorization') == 'Bearer bad' else 200
                body = json.dumps({'choices': [{'message': {'role': 'assistant', 'content': 'hello'}}]}
                                  if code == 200 else {'error': {'message': 'bad key'}}).encode()
                self.send_response(code)
                self.send_header('Content-Type', 'application/json')
                self.send_header('Content-Length', str(len(body)))
                self.end_headers()
                self.wfile.write(body)

            def log_message(self, *args):
                pass
        server = HTTPServer(('127.0.0.1', 0), Fake)
        threading.Thread(target=server.serve_forever, daemon=True).start()
        try:
            settings = AISettings(enabled=True, provider='openai',
                                  openai_url='http://127.0.0.1:%d/v1' % server.server_port, openai_model='m')
            reply = Assistant(settings, self.folder, self.confirm_yes,
                              provider=OpenAIProvider(settings, key='good')).ask('hi')
            self.assertEqual((reply.error, reply.text), ('', 'hello'))
            self.assertEqual(seen[0], ('/v1/chat/completions', 'Bearer good'))
            reply = Assistant(settings, self.folder, self.confirm_yes,
                              provider=OpenAIProvider(settings, key='bad')).ask('hi')
            self.assertIn('missing or invalid', reply.error)
        finally:
            server.shutdown()
            server.server_close()

    def test_no_key(self):
        from unittest import mock
        with mock.patch.dict(os.environ, {'HOME': str(self.folder), 'USERPROFILE': str(self.folder)}):
            os.environ.pop('DEEPSEEK_API_KEY', None)
            settings = AISettings(enabled=True, provider='openai')
            reply = Assistant(settings, self.folder, self.confirm_yes).ask('hi')
            self.assertIn('DEEPSEEK_API_KEY', reply.error)


class OllamaTests(Folder):
    def test_tool_loop_and_confirmation(self):
        sent = []
        replies = iter([
            {'message': {'role': 'assistant', 'content': '', 'tool_calls': [
                {'function': {'name': 'read_vasp_file', 'arguments': {'name': 'INCAR'}}}]}},
            {'message': {'role': 'assistant', 'content': '', 'tool_calls': [
                {'function': {'name': 'set_incar_tag',
                              'arguments': '{"tag": "ISIF", "value": "2", "reason": "slab"}'}}]}},
            {'message': {'role': 'assistant', 'content': 'ISIF set to 2 for a fixed-cell slab.'}},
        ])

        def post(url, payload):
            sent.append((url, json.loads(json.dumps(payload))))
            return next(replies)
        settings = AISettings(enabled=True, provider='ollama', ollama_url='http://localhost:11434/')
        assistant = Assistant(settings, self.folder, self.confirm_yes, provider=OllamaProvider(settings, post=post))
        reply = assistant.ask('Check my INCAR')
        self.assertEqual(reply.error, '')
        self.assertEqual(reply.text, 'ISIF set to 2 for a fixed-cell slab.')
        self.assertEqual([c[0] for c in reply.tool_calls], ['read_vasp_file', 'set_incar_tag'])
        self.assertEqual(self.asked, [('set_incar_tag', {'tag': 'ISIF', 'value': '2', 'reason': 'slab'})])
        self.assertEqual(sent[0][0], 'http://localhost:11434/api/chat')
        self.assertEqual(sent[0][1]['messages'][0]['role'], 'system')
        # Ollama's default context (2048-4096 tokens) is shorter than the tool list: ask for more.
        self.assertEqual(sent[0][1]['options'], {'num_ctx': 16384})
        self.assertLess(len(json.dumps(sent[0][1]['tools'])+json.dumps(sent[0][1]['messages']))//3, 12000)
        with self.assertRaises(ValueError):
            AISettings(ollama_context=2048).validate()
        self.assertTrue({'list_calculation_files', 'read_vasp_file', 'set_incar_tag', 'make_supercell',
                         'build_bulk'} <= {t['function']['name'] for t in sent[0][1]['tools']})
        tool_message = sent[1][1]['messages'][-1]
        self.assertEqual((tool_message['role'], tool_message['tool_name']), ('tool', 'read_vasp_file'))
        self.assertIn('ENCUT = 400', tool_message['content'])
        # Where the change went: told to the model and returned for the window.
        self.assertEqual(reply.written, ['INCAR', 'INCAR.before-ai'])
        written = sent[2][1]['messages'][-1]['content']
        self.assertIn('Files written in %s: INCAR, INCAR.before-ai' % Path(self.folder).resolve(), written)

    def test_local_server_skips_proxies(self):
        """A system/VPN proxy must not get requests for localhost (browsers bypass it too)."""
        from http.server import BaseHTTPRequestHandler, HTTPServer
        from unittest import mock
        from p4vasp.ai.providers import direct

        class Fake(BaseHTTPRequestHandler):
            def do_POST(self):
                body = json.loads(self.rfile.read(int(self.headers['Content-Length'])))
                if body['messages'][-1]['content'] == 'long':  # what Ollama says when num_ctx is too small
                    raw = json.dumps({'error': 'the prompt is longer than the context length currently available '
                                      'to the model; shorten the prompt'}).encode()
                    self.send_response(400); self.send_header('Content-Length', str(len(raw))); self.end_headers()
                    self.wfile.write(raw)
                    return
                raw = json.dumps({'message': {'role': 'assistant', 'content': 'local hello'}}).encode()
                self.send_response(200); self.send_header('Content-Length', str(len(raw))); self.end_headers()
                self.wfile.write(raw)

            def log_message(self, *args):
                pass
        server = HTTPServer(('127.0.0.1', 0), Fake)
        threading.Thread(target=server.serve_forever, daemon=True).start()
        self.addCleanup(server.server_close)
        self.addCleanup(server.shutdown)
        dead = 'http://127.0.0.1:9'  # a proxy that does not answer
        with mock.patch.dict(os.environ, {'http_proxy': dead, 'HTTP_PROXY': dead, 'no_proxy': '', 'NO_PROXY': ''}):
            for host in ('127.0.0.1', 'localhost'):
                settings = AISettings(enabled=True, provider='ollama', ollama_url='http://%s:%d' % (host, server.server_port))
                reply = Assistant(settings, self.folder, self.confirm_yes).ask('hi')
                self.assertEqual(reply.error, '', reply.error)
                self.assertEqual(reply.text, 'local hello')
            reply = Assistant(settings, self.folder, self.confirm_yes).ask('long')
            self.assertIn('context (16384 tokens) is too short', reply.error)
            self.assertIn('ollama_context', reply.error)
        # A model too slow to answer gets its own message, not "cannot reach".
        import socket
        from p4vasp.ai import providers
        provider = OllamaProvider(AISettings(enabled=True, provider='ollama', ollama_url='http://localhost:1'))
        with mock.patch.object(providers, 'opener', lambda url: mock.Mock(open=mock.Mock(side_effect=socket.timeout('timed out')))):
            with self.assertRaises(providers.ProviderError) as caught:
                provider._http_post('http://localhost:1/api/chat', {})
        self.assertIn('did not answer within 600 s', str(caught.exception))
        for url in ('http://localhost:11434', 'http://127.0.0.1:1', 'http://[::1]:1', 'http://192.168.1.5:11434',
                    'http://172.20.0.1:11434', 'http://mypc.local:11434'):
            self.assertTrue(direct(url), url)
        for url in ('https://api.example.com', 'http://8.8.8.8:11434'):
            self.assertFalse(direct(url), url)

    def test_off_and_unreachable(self):
        settings = AISettings(enabled=False, provider='ollama')
        self.assertIn('off', Assistant(settings, self.folder, self.confirm_yes).ask('hi').error)
        settings = AISettings(enabled=True, provider='ollama', ollama_url='http://127.0.0.1:9')
        reply = Assistant(settings, self.folder, self.confirm_yes).ask('hi')
        self.assertIn('Ollama', reply.error)
        self.assertIn('http://127.0.0.1:9 (', reply.error)  # the reason (connection refused) is shown


from p4vasp.ai import sdk  # noqa: E402
sdk.use_installed(ROOT)  # bash install/install-ai.sh puts the SDK in .ai-packages/pyX.Y
try:
    import anthropic
    import httpx2
except ImportError:
    anthropic = None


class SdkPathTests(unittest.TestCase):
    """install/install-ai.sh folder: per Python version, used only when needed."""
    def test_package_dir_and_messages(self):
        folder = sdk.package_dir('/opt/x')
        self.assertEqual(folder, Path('/opt/x/.ai-packages/py%d.%d' % sys.version_info[:2]))
        self.assertIn('bash install/install-ai.sh', sdk.missing_message())
        self.assertEqual(sdk.missing_message(lambda text: '[' + text + ']'),
                         '[' + sdk.MISSING % sdk.INSTALL_COMMAND + ']')
        sys.frozen = True
        try:
            self.assertEqual(sdk.missing_message(), sdk.NOT_PACKAGED)
        finally:
            del sys.frozen

    def test_folder_added_only_when_it_holds_the_package(self):
        with tempfile.TemporaryDirectory() as home:
            if anthropic is not None:  # already importable: nothing to add
                self.assertFalse(sdk.use_installed(home))
                return
            self.assertFalse(sdk.use_installed(home))
            fake = sdk.package_dir(home)/'anthropic'
            fake.mkdir(parents=True)
            (fake/'__init__.py').write_text('')
            try:
                self.assertTrue(sdk.use_installed(home))
                self.assertEqual(sys.path[0], str(sdk.package_dir(home)))
                self.assertFalse(sdk.use_installed(home))
            finally:
                sys.path.remove(str(sdk.package_dir(home)))
                sys.modules.pop('anthropic', None)


@unittest.skipIf(anthropic is None, 'anthropic SDK not installed')
class AnthropicTests(Folder):
    def test_tool_loop_through_sdk(self):
        requests = []
        answers = iter([
            {'content': [{'type': 'tool_use', 'id': 'toolu_1', 'name': 'read_vasp_file',
                          'input': {'name': 'INCAR'}}], 'stop_reason': 'tool_use'},
            {'content': [{'type': 'text', 'text': 'ENCUT is 400 eV.'}], 'stop_reason': 'end_turn'},
        ])

        def handler(request):
            requests.append((dict(request.headers), json.loads(request.content)))
            body = dict(next(answers), id='msg_%d' % len(requests), type='message', role='assistant',
                        model='claude-opus-5-5', stop_sequence=None,
                        usage={'input_tokens': 1, 'output_tokens': 1})
            return httpx2.Response(200, json=body)
        client = anthropic.Anthropic(api_key='test-key', max_retries=0,
                                     http_client=anthropic.DefaultHttpxClient(transport=httpx2.MockTransport(handler)))
        settings = AISettings(enabled=True)
        assistant = Assistant(settings, self.folder, self.confirm_yes,
                              provider=AnthropicProvider(settings, client=client))
        reply = assistant.ask('What is ENCUT?')
        self.assertEqual((reply.error, reply.text), ('', 'ENCUT is 400 eV.'))
        headers, body = requests[0]
        # Default: the cheapest Claude (no server-side fallback there), with prompt caching.
        self.assertNotIn('server-side-fallback-2026-07-01', headers.get('anthropic-beta', ''))
        self.assertNotIn('fallbacks', body)
        self.assertEqual((body['model'], body['output_config'], body['cache_control']),
                         ('claude-haiku-5-5', {'effort': 'medium'}, {'type': 'ephemeral'}))
        for _, payload in requests:
            self.assertEqual(len(payload['tools']), len(assistant.toolbox.definitions()))
            self.assertEqual(sum(t.get('strict', False) for t in payload['tools']),
                             min(20, len(payload['tools'])))
        self.assertNotIn('thinking', body)  # adaptive by default
        second = requests[1][1]['messages']
        self.assertEqual([m['role'] for m in second], ['user', 'assistant', 'user'])
        self.assertEqual(second[2]['content'][0]['tool_use_id'], 'toolu_1')
        self.assertIn('ENCUT = 400', second[2]['content'][0]['content'])

    def test_auth_error_is_shown(self):
        def handler(request):
            return httpx2.Response(401, json={'type': 'error', 'error': {'type': 'authentication_error', 'message': 'bad key'}})
        client = anthropic.Anthropic(api_key='bad', max_retries=0,
                                     http_client=anthropic.DefaultHttpxClient(transport=httpx2.MockTransport(handler)))
        settings = AISettings(enabled=True)
        reply = Assistant(settings, self.folder, self.confirm_yes,
                          provider=AnthropicProvider(settings, client=client)).ask('hi')
        self.assertIn('ant auth login', reply.error)



class ChatsTests(unittest.TestCase):
    def test_qrobot_identity(self):
        from p4vasp.ai.chats import FolderChats, transcript
        from p4vasp.ai.prompt import ROLE
        self.assertIn('Q-Robot', ROLE)
        self.assertTrue(transcript(FolderChats('/calc').current).startswith('# Q-Robot AI conversation'))

    def test_folder_conversations(self):
        from p4vasp.ai.chats import FolderChats
        chats = FolderChats('/calc')
        first = chats.current
        self.assertIs(chats.new(), first)  # an empty conversation is reused
        first.entries.append(('user', 'What is   the band gap of this very long structure name here?'))
        second = chats.new()
        self.assertEqual([c.number for c in chats.items], [1, 2])
        self.assertEqual(first.title(), '1. What is the band gap of this very long s…')
        self.assertEqual(second.title('(leer)'), '2. (leer)')
        self.assertIs(chats.choose('1'), first)
        self.assertIs(chats.delete(first), second)
        self.assertIs(chats.delete(second).number, 3)  # the folder always keeps one
        self.assertEqual(len(chats.items), 1)

if __name__ == '__main__':
    unittest.main()
