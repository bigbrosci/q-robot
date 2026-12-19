"""Issue annual Q-Robot pilot licenses locally without a server."""
import argparse
from base64 import urlsafe_b64encode
from datetime import datetime, timezone
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from .store import Denied, Store


def init(home):
    home.mkdir(mode=0o700, parents=True, exist_ok=False)
    signer = Ed25519PrivateKey.generate()
    (home / 'issuer.key').write_bytes(signer.private_bytes_raw())
    (home / 'issuer.key').chmod(0o600)
    (home / 'pilot.pub').write_bytes(signer.public_key().public_bytes_raw())
    Store(home / 'licenses.sqlite3')


def register(home, number, installation):
    signer = Ed25519PrivateKey.from_private_bytes((home / 'issuer.key').read_bytes())
    if signer.public_key().public_bytes_raw() != (home / 'pilot.pub').read_bytes():
        raise Denied('Issuer files do not match')
    payload = Store(home / 'licenses.sqlite3').register(number, installation.strip().lower())
    return 'QR1-' + urlsafe_b64encode(signer.sign(payload) + payload).decode()


def demo():
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root / 'viewer/lib'))
    from p4vasp.pilot import Client
    with tempfile.TemporaryDirectory(prefix='qrobot-demo-') as folder:
        home = Path(folder) / 'issuer'
        init(home)
        client = Client(home / 'pilot.pub', Path(folder) / 'client')
        number, _ = Store(home / 'licenses.sqlite3').issue()
        code = register(home, number, client.registration_id())
        env = dict(os.environ, QROBOT_PILOT_PUBLIC_KEY=str(client.public),
                   QROBOT_PILOT_CLIENT=str(client.home))
        print('Paste this temporary code into a locked feature:', code, flush=True)
        return subprocess.call([sys.executable, str(root / 'bin/q-robot')], env=env)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='action', required=True)
    for name in ('demo', 'init', 'issue', 'list', 'register'):
        cmd = commands.add_parser(name)
        if name == 'register':
            cmd.add_argument('number', type=int)
            cmd.add_argument('installation')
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
    if args.action == 'register':
        try:
            print(register(home, args.number, args.installation))
        except Denied as error:
            parser.error(str(error))
    else:
        records = [(*db.issue(), 0)] if args.action == 'issue' else db.records()
        for number, expires, count in records:
            print('Purchase', number, 'expires', datetime.fromtimestamp(expires, timezone.utc),
                  f'{count}/3 registrations')


if __name__ == '__main__':
    raise SystemExit(main())
