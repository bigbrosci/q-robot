"""Cloud assistant and EMT pre-relax through the bundled model worker (Windows exe path).

The Windows package runs p4vasp on MSYS2's Python, which has no anthropic and no ASE;
both run in model-worker/p4vasp-model-worker.exe (--anthropic, --relax, --relax-frames).
Here install/windows/model_worker.py runs unfrozen behind a stand-in executable, as in
testVaspToolsWorker.py:

- AI: an ordinary Python with anthropic (.ai-packages/py<ver> or installed) talks to a
  local fake Messages API (ANTHROPIC_BASE_URL); one tool round and an invalid-key error go
  through AnthropicProvider.ask.  Skipped without anthropic.
- Relax: the science Python (P4VASP_SCIENCE_PYTHON or .venv-science) with ASE runs EMT
  through the launcher (p4v relax) and through RelaxTask.  Skipped without ASE.
"""
from http.server import BaseHTTPRequestHandler, HTTPServer
import json
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile
import threading
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib')]
os.environ.setdefault('P4VASP_HOME', str(ROOT))

SCIENCE = os.environ.get('P4VASP_SCIENCE_PYTHON') or str(ROOT/'.venv-science'/'bin'/'python')
AI_PACKAGES = ROOT/'.ai-packages'/('py%d.%d' % sys.version_info[:2])
POSCAR = """Cu fcc
3.61
 0.0 0.5 0.5
 0.5 0.0 0.5
 0.5 0.5 0.0
Cu
1
Cartesian
 0.02 0.0 0.0
"""


def works(python, code, path=()):
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(map(str, path)))
    try:
        return subprocess.run([python, '-c', code], capture_output=True, env=env).returncode == 0
    except OSError:
        return False


def stand_in(folder, python, path):
    """A shell script that plays p4vasp-model-worker(.exe): the worker script unfrozen."""
    worker = Path(folder)/'p4vasp-model-worker'
    worker.write_text('#!/bin/sh\nunset HTTP_PROXY HTTPS_PROXY http_proxy https_proxy ALL_PROXY\n'
                      'PYTHONPATH=%s exec %s %s "$@"\n' % (
                          os.pathsep.join(map(str, path)), python, ROOT/'install'/'windows'/'model_worker.py'))
    worker.chmod(worker.stat().st_mode | stat.S_IXUSR)
    return worker


class FakeMessages(BaseHTTPRequestHandler):
    """POST /v1/messages: a tool_use first, then a text answer; key 'bad' gets a 401."""
    seen = []

    def do_POST(self):
        body = json.loads(self.rfile.read(int(self.headers['Content-Length'])))
        key = self.headers.get('x-api-key') or (self.headers.get('Authorization') or '').replace('Bearer ', '')
        FakeMessages.seen.append(dict(path=self.path, body=body, key=key))
        if key == 'bad':
            return self.reply(401, {'type': 'error', 'error': {'type': 'authentication_error', 'message': 'invalid x-api-key'}})
        done = any(m['role'] == 'user' and isinstance(m['content'], list) for m in body['messages'])
        content = ([{'type': 'text', 'text': 'Energy is -3.5 eV.'}] if done else
                   [{'type': 'text', 'text': 'Reading.'},
                    {'type': 'tool_use', 'id': 'toolu_1', 'name': 'energy', 'input': {'folder': 'calc'}}])
        self.reply(200, {'id': 'msg_%d' % len(FakeMessages.seen), 'type': 'message', 'role': 'assistant',
                         'model': body['model'], 'content': content,
                         'stop_reason': 'end_turn' if done else 'tool_use', 'stop_sequence': None,
                         'usage': {'input_tokens': 10, 'output_tokens': 5}})

    def reply(self, status, data):
        raw = json.dumps(data).encode()
        self.send_response(status)
        self.send_header('Content-Type', 'application/json'); self.send_header('Content-Length', str(len(raw)))
        self.end_headers(); self.wfile.write(raw)

    def log_message(self, *args):
        pass


class Toolbox:
    def definitions(self):
        from types import SimpleNamespace
        return [SimpleNamespace(name='energy', description='Final energy of a calculation.',
                                input_schema={'type': 'object', 'properties': {'folder': {'type': 'string'}},
                                              'required': ['folder'], 'additionalProperties': False})]

    def call(self, name, arguments, confirm):
        self.called = (name, dict(arguments))
        return 'E = -3.5 eV', False


AI_PATH = [AI_PACKAGES, ROOT/'lib', ROOT/'bin']


@unittest.skipUnless(works(sys.executable, 'import anthropic', AI_PATH), 'anthropic not available')
class WorkerAssistant(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.worker = stand_in(self.tmp.name, sys.executable, AI_PATH)
        self.server = HTTPServer(('127.0.0.1', 0), FakeMessages)
        threading.Thread(target=self.server.serve_forever, daemon=True).start()
        self.saved = {name: os.environ.get(name) for name in ('ANTHROPIC_BASE_URL', 'ANTHROPIC_API_KEY', 'ANTHROPIC_AUTH_TOKEN')}
        for name in self.saved:
            os.environ.pop(name, None)
        os.environ['ANTHROPIC_BASE_URL'] = 'http://127.0.0.1:%d' % self.server.server_port
        FakeMessages.seen = []

    def tearDown(self):
        self.server.shutdown(); self.server.server_close()
        for name, value in self.saved.items():
            os.environ.pop(name, None)
            if value is not None:
                os.environ[name] = value
        self.tmp.cleanup()

    def provider(self, key):
        from types import SimpleNamespace
        from p4vasp.ai.providers import AnthropicProvider
        from p4vasp.ai.worker_client import WorkerClient
        settings = SimpleNamespace(anthropic_model='claude-opus-5-5', effort='medium', max_tool_rounds=4)
        return AnthropicProvider(settings, client=WorkerClient([str(self.worker), '--anthropic'], key))

    def test_tool_round_through_worker(self):
        toolbox = Toolbox()
        answer, calls = self.provider('test-key').ask('Energy of calc?', toolbox, confirm=None)
        self.assertEqual(answer, 'Energy is -3.5 eV.')
        self.assertEqual(calls, [('energy', {'folder': 'calc'}, False)])
        self.assertEqual(toolbox.called, ('energy', {'folder': 'calc'}))
        self.assertEqual(len(FakeMessages.seen), 2)
        first, second = FakeMessages.seen
        self.assertTrue(first['path'].startswith('/v1/messages'), first['path'])
        self.assertEqual(first['key'], 'test-key')  # saved key reaches the worker in its environment
        self.assertEqual(first['body']['fallbacks'], 'default')
        self.assertEqual(first['body']['tools'][0]['name'], 'energy')
        # The assistant turn goes back unchanged as JSON, followed by the tool result.
        sent = second['body']['messages']
        self.assertEqual([m['role'] for m in sent], ['user', 'assistant', 'user'])
        self.assertEqual(sent[1]['content'][1]['id'], 'toolu_1')
        self.assertEqual(sent[2]['content'][0]['tool_use_id'], 'toolu_1')

    def test_invalid_key_message(self):
        from p4vasp.ai.providers import ProviderError
        with self.assertRaises(ProviderError) as caught:
            self.provider('bad').ask('hi', Toolbox(), confirm=None)
        self.assertIn('API key missing or invalid', str(caught.exception))

    def test_frozen_client_uses_worker(self):
        """As in the exe: no anthropic in the window's Python, a bundled worker exists."""
        import builtins
        from unittest import mock
        import p4vasp.model_worker as mw
        from p4vasp.ai import sdk
        from p4vasp.ai.providers import AnthropicProvider
        from p4vasp.ai.worker_client import WorkerClient
        real_import = builtins.__import__

        def no_anthropic(name, *args, **kwargs):
            if name == 'anthropic' or name.startswith('anthropic.'):
                raise ImportError(name)
            return real_import(name, *args, **kwargs)
        with mock.patch.object(sys, 'frozen', True, create=True), \
                mock.patch.object(mw, 'bundled_worker', lambda: self.worker), \
                mock.patch.object(sdk, 'use_installed', lambda: None), \
                mock.patch('importlib.util.find_spec', lambda name, *a: None), \
                mock.patch('p4vasp.ai.settings.saved_api_key', lambda: 'k1'), \
                mock.patch.object(builtins, '__import__', no_anthropic):
            self.assertFalse(sdk.missing())
            client = AnthropicProvider(object()).client()
            self.assertIsInstance(client, WorkerClient)
            self.assertEqual(client.command, [str(self.worker), '--anthropic'])
            self.assertEqual(client.api_key, 'k1')
        with mock.patch.object(sys, 'frozen', True, create=True), \
                mock.patch.object(mw, 'bundled_worker', lambda: None), \
                mock.patch.object(sdk, 'use_installed', lambda: None), \
                mock.patch('importlib.util.find_spec', lambda name, *a: None):
            self.assertTrue(sdk.missing())


SCIENCE_PATH = [ROOT/'lib', ROOT/'bin']


@unittest.skipUnless(works(SCIENCE, 'import ase'), 'science Python with ASE not available')
class WorkerRelax(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); self.folder = Path(self.tmp.name)
        self.worker = stand_in(self.folder, SCIENCE, SCIENCE_PATH)
        (self.folder/'POSCAR').write_text(POSCAR)
        self.code = ('import sys, p4vasp.model_worker as m, p4vasp.mlip_launcher as l\n'
                     'from pathlib import Path\n'
                     'm.bundled_worker = lambda: Path(%r)\n'
                     'l.find_python = lambda backend: None\n'
                     'sys.exit(l.main(sys.argv[1:]))\n' % str(self.worker))
        self.env = dict(os.environ, PYTHONPATH=str(ROOT/'lib'), P4VASP_HOME=str(ROOT))

    def tearDown(self):
        self.tmp.cleanup()

    def launch(self, *args):
        return subprocess.run([sys.executable, '-c', self.code, *args], capture_output=True, text=True,
                              timeout=180, env=self.env, cwd=self.folder)

    def test_launcher_runs_emt_in_worker(self):
        out = self.launch('POSCAR', '--model', 'emt', '--json', '-o', 'POSCAR_mlip')
        self.assertEqual(out.returncode, 0, out.stderr)
        result = json.loads(out.stdout.strip().splitlines()[-1])
        self.assertTrue(result['ok'], result)
        self.assertTrue((self.folder/'POSCAR_mlip').is_file())
        frames = subprocess.run([str(self.worker), '--relax-frames', result['result']['trajectory']],
                                capture_output=True, text=True, timeout=120)
        self.assertEqual(frames.returncode, 0, frames.stderr)
        data = json.loads(frames.stdout)
        self.assertTrue(data['ok'], data); self.assertGreaterEqual(len(data['frames']), 1)

    def test_launcher_mace_needs_pytorch(self):
        out = self.launch('POSCAR', '--model', 'mace-mp-small', '--json')
        self.assertNotEqual(out.returncode, 0)
        result = json.loads(out.stdout.strip().splitlines()[-1])
        self.assertIn('PyTorch', result['error'])

    def test_relax_task_uses_worker(self):
        from unittest import mock
        import p4vasp.model_worker as mw
        import p4vasp.mlip_launcher as launcher
        from p4vasp.mlip_task import RelaxTask, options
        done = []
        with mock.patch.object(mw, 'bundled_worker', lambda: self.worker), \
                mock.patch.object(launcher, 'find_python', lambda backend: None):
            task = RelaxTask(POSCAR, options('emt', steps='50'), lambda r, e: done.append((r, e)))
            task.run()
            self.assertEqual(len(done), 1)
            result, error = done[0]
            self.assertIsNone(error, error)
            self.assertTrue(result['frames'], result)
            done.clear()
            task = RelaxTask(POSCAR, options('mace-mp-small'), lambda r, e: done.append((r, e)))
            task.run()
            self.assertIn('PyTorch', str(done[0][1]))


if __name__ == '__main__':
    unittest.main()
