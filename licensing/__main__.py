"""Loopback pilot issuer. Use python -m licensing --help."""
import argparse
import os
import subprocess
import sys
import tempfile
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
import json
from pathlib import Path
import re
import hashlib

from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from .store import Denied, Store


def init(home):
    home.mkdir(mode=0o700, parents=True, exist_ok=False)
    signer = Ed25519PrivateKey.generate()
    (home / 'issuer.key').write_bytes(signer.private_bytes_raw())
    (home / 'issuer.key').chmod(0o600)
    (home / 'pilot.pub').write_bytes(signer.public_key().public_bytes_raw())
    Store(home / 'licenses.sqlite3')


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def do_POST(self):
        self.connection.settimeout(5)
        try:
            size = int(self.headers.get('Content-Length', '0'))
            if (self.path not in ('/activate', '/check', '/release') or not 0 < size <= 1024 or
                    self.headers.get('Origin') or self.headers.get('Content-Type') != 'application/json'):
                raise Denied('invalid')
            data = json.loads(self.rfile.read(size))
            if not isinstance(data, dict):
                raise Denied('invalid')
            token = data.get('token')
            nonce = data.get('nonce')
            if not all(isinstance(x, str) and re.fullmatch('[a-f0-9]{64}', x) for x in (nonce, token)):
                raise Denied('invalid')
            device = hashlib.sha256(token.encode()).hexdigest()
            if self.path == '/activate':
                number, seat = self.server.store.activate(data.get('key'), device)
            else:
                number, seat = self.server.store.check(device, release=self.path == '/release')
            payload = json.dumps(dict(product='q-robot-pro', license=number, seat=seat,
                                      nonce=nonce, action=self.path, installation=device)).encode()
            result = dict(payload=payload.decode(), signature=self.server.signer.sign(payload).hex())
            code = 200
        except Denied as error:
            result, code = dict(error=str(error)), 403
        except (ValueError, OSError, RecursionError):
            result, code = dict(error='invalid'), 400
        body = json.dumps(result).encode()
        self.send_response(code)
        self.send_header('Content-Type', 'application/json')
        self.send_header('Cache-Control', 'no-store')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)


def server(home, port=47831):
    signer = Ed25519PrivateKey.from_private_bytes((home / 'issuer.key').read_bytes())
    if signer.public_key().public_bytes_raw() != (home / 'pilot.pub').read_bytes():
        raise ValueError('Issuer files do not match')
    httpd = HTTPServer(('127.0.0.1', port), Handler)
    httpd.store = Store(home / 'licenses.sqlite3')
    httpd.signer = signer
    return httpd


def demo():
    """Isolated one-session pilot, independent of persistent issuer and client files."""
    launcher = Path(__file__).resolve().parents[1] / 'bin' / 'q-robot'
    with tempfile.TemporaryDirectory(prefix='qrobot-demo-') as folder:
        home = Path(folder) / 'issuer'
        init(home)
        with server(home, 0) as service:
            env = dict(os.environ, QROBOT_PILOT_PUBLIC_KEY=str(home / 'pilot.pub'),
                       QROBOT_PILOT_CLIENT=str(Path(folder) / 'client'),
                       QROBOT_PILOT_PORT=str(service.server_port))
            thread = threading.Thread(target=service.serve_forever, daemon=True)
            thread.start()
            try:
                _, key = service.store.issue()
                print('Click a locked feature and enter this temporary test key:', key, flush=True)
                return subprocess.call([sys.executable, str(launcher)], env=env)
            finally:
                service.shutdown()
                thread.join()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='action', required=True)
    for name in ('demo', 'init', 'serve', 'issue', 'list', 'revoke', 'release'):
        cmd = commands.add_parser(name)
        if name in ('revoke', 'release'):
            cmd.add_argument('number', type=int)
        if name == 'release':
            cmd.add_argument('seat', type=int)
    args = parser.parse_args()
    if args.action == 'demo':
        return demo()
    home = Path.home() / '.qrobot-pilot-issuer'
    if args.action == 'init':
        if home.exists():
            parser.error('Issuer directory already exists. Existing keys were preserved.')
        init(home)
        print('Public verification file:', home / 'pilot.pub')
        return
    if not (home / 'licenses.sqlite3').is_file():
        parser.error('First run python -m licensing init')
    db = Store(home / 'licenses.sqlite3')
    if args.action == 'serve':
        with server(home) as httpd:
            print('Local test issuer at 127.0.0.1:47831. Ctrl+C to stop.', flush=True)
            httpd.serve_forever()
    elif args.action == 'issue':
        number, key = db.issue()
        print('Pilot license', number, '(shown once):', key)
    elif args.action == 'list':
        for number, revoked, count in db.records():
            print(number, 'revoked' if revoked else 'active', f'{count}/3', 'seat IDs', db.seats(number))
    else:
        try:
            if args.action == 'release':
                db.release(args.number, args.seat)
            else:
                db.revoke(args.number)
        except Denied as error:
            parser.error(str(error))


if __name__ == '__main__':
    raise SystemExit(main())
