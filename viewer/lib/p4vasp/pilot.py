"""Opt-in local pilot. No offline grants, hardware identifiers or saved license keys."""
import hashlib
from http.client import HTTPConnection, HTTPException
import json
import os
from pathlib import Path
import secrets


class LicenseError(Exception):
    pass


def configured():
    path = os.environ.get('QROBOT_PILOT_PUBLIC_KEY')
    if path:
        home = Path(os.environ.get('QROBOT_PILOT_CLIENT', Path.home() / '.qrobot-pilot-client'))
        return Client(Path(path), home, os.environ.get('QROBOT_PILOT_PORT', '47831'))
    return None


class Client:
    def __init__(self, public, home, port=47831):
        self.public = public
        self.home = home
        self.port = port

    def request(self, action, key=None):
        if action not in ('activate', 'check', 'release'):
            raise ValueError('Unknown license action')
        try:
            from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
            from cryptography.exceptions import InvalidSignature
        except ImportError:
            raise LicenseError('dependency') from None
        try:
            verifier = Ed25519PublicKey.from_public_bytes(self.public.read_bytes())
            path = self.home / 'installation'
            if action == 'activate':
                self.home.mkdir(mode=0o700, parents=True, exist_ok=True)
                try:
                    fd = os.open(path, os.O_WRONLY | os.O_EXCL | os.O_CREAT, 0o600)
                except FileExistsError:
                    pass
                else:
                    with os.fdopen(fd, 'w') as stream:
                        stream.write(secrets.token_hex(32))
            elif not path.is_file():
                raise LicenseError('inactive')
            token = path.read_text(encoding='ascii')
            if len(token) != 64 or len(bytes.fromhex(token)) != 32:
                raise LicenseError('configuration')
        except (OSError, ValueError):
            raise LicenseError('configuration') from None

        request = dict(token=token, nonce=secrets.token_hex(32))
        if action == 'activate':
            request['key'] = key
        try:
            port = int(self.port)
            if not 0 < port <= 65535:
                raise ValueError
        except ValueError:
            raise LicenseError('configuration') from None
        connection = HTTPConnection('127.0.0.1', port, timeout=2)
        try:
            connection.request('POST', '/' + action, json.dumps(request),
                               {'Content-Type': 'application/json'})
            response = connection.getresponse()
            data = json.loads(response.read(4096))
            if response.status != 200:
                raise LicenseError(data.get('error', 'invalid'))
            payload = data['payload'].encode()
            verifier.verify(bytes.fromhex(data['signature']), payload)
            grant = json.loads(payload)
            if (grant['nonce'] != request['nonce'] or grant['action'] != '/' + action
                    or grant['installation'] != hashlib.sha256(token.encode()).hexdigest()
                    or grant['product'] != 'q-robot-pro'
                    or not all(type(grant[k]) is int for k in ('license', 'seat'))):
                raise LicenseError('untrusted')
            return grant
        except (OSError, HTTPException):
            raise LicenseError('offline') from None
        except (InvalidSignature, ValueError, TypeError, KeyError, AttributeError, RecursionError):
            raise LicenseError('untrusted') from None
        finally:
            connection.close()
