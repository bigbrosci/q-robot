"""AI assistant interface (V2): tools, confirmation, local and cloud providers, settings.

No network: the local provider gets a fake HTTP function, and the cloud provider runs the
real anthropic SDK against a mock HTTP transport (skipped when the SDK is not installed).
"""
import json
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
        self.assertTrue({'list_calculation_files', 'read_vasp_file', 'set_incar_tag', 'make_supercell',
                         'build_bulk'} <= {t['function']['name'] for t in sent[0][1]['tools']})
        tool_message = sent[1][1]['messages'][-1]
        self.assertEqual((tool_message['role'], tool_message['tool_name']), ('tool', 'read_vasp_file'))
        self.assertIn('ENCUT = 400', tool_message['content'])

    def test_off_and_unreachable(self):
        settings = AISettings(enabled=False, provider='ollama')
        self.assertIn('off', Assistant(settings, self.folder, self.confirm_yes).ask('hi').error)
        settings = AISettings(enabled=True, provider='ollama', ollama_url='http://127.0.0.1:9')
        reply = Assistant(settings, self.folder, self.confirm_yes).ask('hi')
        self.assertIn('Ollama', reply.error)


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
        self.assertIn('server-side-fallback-2026-07-01', headers.get('anthropic-beta', ''))
        self.assertEqual((body['model'], body['fallbacks'], body['output_config']),
                         ('claude-opus-5-5', 'default', {'effort': 'medium'}))
        self.assertTrue(all(t['strict'] for t in body['tools']))
        self.assertNotIn('thinking', body)  # Opus 5.5: adaptive by default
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


if __name__ == '__main__':
    unittest.main()
