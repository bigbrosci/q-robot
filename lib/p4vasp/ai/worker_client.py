"""Cloud assistant through the Windows model worker (no GTK; both sides of the pipe).

The Windows package runs p4vasp on MSYS2's Python, for which anthropic's compiled
dependencies (pydantic-core, jiter) have no wheels.  The bundled model worker is an
official CPython with ordinary wheels, so it carries the SDK: for every request the
window starts ``p4vasp-model-worker.exe --anthropic``, writes the create() arguments as
JSON on stdin and reads the response as JSON.

- :class:`WorkerClient` (window side) offers ``client.beta.messages.create(**kwargs)``
  like the SDK; the response comes back as :class:`Record` objects (dicts with attribute
  access), so providers.AnthropicProvider uses it unchanged and the blocks it keeps in the
  conversation are sent back as plain JSON.
- :func:`serve` (worker side) makes the real call with the SDK.  The API key saved in
  p4vasp settings is passed in the environment, never on the command line; otherwise the
  SDK finds ANTHROPIC_API_KEY or the ``ant auth login`` profile itself.
- Errors come back typed (authentication, rate limit, API status, connection) so the
  window shows the same messages as with the SDK in process.
"""
import json
import os
import subprocess

KINDS = ('AuthenticationError', 'RateLimitError', 'APIStatusError', 'APIConnectionError')


class Record(dict):
    """A JSON object from the worker; attributes read its keys (block.type, response.content)."""

    def __getattr__(self, name):
        try:
            return self[name]
        except KeyError:
            raise AttributeError(name) from None


def wrap(value):
    if isinstance(value, dict):
        return Record((key, wrap(item)) for key, item in value.items())
    if isinstance(value, list):
        return [wrap(item) for item in value]
    return value


class WorkerError(Exception):
    def __init__(self, kind, message, status=None):
        super().__init__(message)
        self.kind, self.message, self.status = kind, message, status


class WorkerClient:
    """Stands in for anthropic.Anthropic(): client.beta.messages.create(**kwargs)."""

    def __init__(self, command, api_key=None, run=subprocess.run):
        self.command = list(command)
        self.api_key = api_key
        self.run = run
        self.beta = self.messages = self

    def create(self, **kwargs):
        from p4vasp.model_worker import launch_options
        options = launch_options(self.command)
        if self.api_key:
            options['env']['ANTHROPIC_API_KEY'] = self.api_key
        try:
            done = self.run(self.command, input=json.dumps({'kwargs': kwargs}), capture_output=True, text=True,
                            encoding='utf-8', errors='replace', **options)
        except OSError as error:
            raise WorkerError('worker', 'Cannot start the model worker: %s' % error) from error
        lines = [line for line in (done.stdout or '').splitlines() if line.strip().startswith('{')]
        try:
            answer = json.loads(lines[-1])
        except (IndexError, ValueError):
            raise WorkerError('worker', 'The model worker gave no answer (exit code %s): %s'
                              % (done.returncode, (done.stderr or done.stdout or '').strip()[-400:])) from None
        if not answer.get('ok'):
            raise WorkerError(answer.get('kind') or 'worker', answer.get('error') or 'unknown error', answer.get('status'))
        return wrap(answer['result'])


def serve(request, client=None):
    """Worker side: one beta.messages.create call; returns the JSON answer (never raises)."""
    try:
        import anthropic
    except ImportError as error:
        return dict(ok=False, kind='missing', error='The model worker has no anthropic package: %s' % error)
    try:
        client = client or anthropic.Anthropic()
        response = client.beta.messages.create(**request['kwargs'])
        dump = getattr(response, 'to_dict', None)
        result = dump(mode='json') if dump else response.model_dump(mode='json', exclude_unset=True)
        return dict(ok=True, result=result)
    except Exception as error:
        for kind in KINDS:  # most specific first: RateLimitError is also an APIStatusError
            cls = getattr(anthropic, kind, None)
            if cls is not None and isinstance(error, cls):
                return dict(ok=False, kind=kind, status=getattr(error, 'status_code', None),
                            error=getattr(error, 'message', None) or str(error))
        return dict(ok=False, kind='worker', error='%s: %s' % (type(error).__name__, error))


def main(stdin=None, stdout=None):
    """Worker entry (p4vasp-model-worker.exe --anthropic): JSON in, one JSON line out."""
    import sys
    stdin, stdout = stdin or sys.stdin, stdout or sys.stdout
    try:
        request = json.load(stdin)
    except ValueError as error:
        answer = dict(ok=False, kind='worker', error='Bad request: %s' % error)
    else:
        answer = serve(request)
    stdout.write(json.dumps(answer, ensure_ascii=True)+os.linesep)
    stdout.flush()
    return 0 if answer.get('ok') else 2
