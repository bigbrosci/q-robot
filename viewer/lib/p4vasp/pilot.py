"""Verify annual registrations locally. The issuer's private key stays off the viewer."""
import base64
import hashlib
import json
import os
from pathlib import Path
import secrets
import tempfile
import time


class LicenseError(Exception):
    pass


def renewal_due(grant):
    return 0 < grant['expires'] - time.time() <= 30 * 86400


def client_home():
    return Path(os.environ.get('QROBOT_PILOT_CLIENT', Path.home() / '.qrobot-pilot-client'))


def registration_id(home):
    try:
        home.mkdir(mode=0o700, parents=True, exist_ok=True)
        path = home / 'installation'
        try:
            fd = os.open(path, os.O_WRONLY | os.O_EXCL | os.O_CREAT, 0o600)
        except FileExistsError:
            pass
        else:
            with os.fdopen(fd, 'w') as stream:
                stream.write(secrets.token_hex(32))
        token = path.read_text(encoding='ascii')
        if len(token) != 64 or len(bytes.fromhex(token)) != 32:
            raise LicenseError('configuration')
        return hashlib.sha256(token.encode()).hexdigest()[:32]
    except (OSError, ValueError):
        raise LicenseError('configuration') from None


def configured():
    path = os.environ.get('QROBOT_PILOT_PUBLIC_KEY')
    if path:
        return Client(Path(path), client_home())
    return None


class Client:
    def __init__(self, public, home):
        self.public = public
        self.home = home

    def registration_id(self):
        return registration_id(self.home)

    def verify(self, code):
        try:
            from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
            from cryptography.exceptions import InvalidSignature
        except ImportError:
            raise LicenseError('dependency') from None
        try:
            verifier = Ed25519PublicKey.from_public_bytes(self.public.read_bytes())
        except (OSError, ValueError):
            raise LicenseError('configuration') from None
        try:
            if not code.startswith('QR1-') or len(code) > 2048:
                raise LicenseError('invalid')
            raw = base64.b64decode(code[4:], altchars=b'-_', validate=True)
            verifier.verify(raw[:64], raw[64:])
            grant = json.loads(raw[64:])
            if (grant['product'] != 'q-robot-annual-v1'
                    or not all(type(grant[k]) is int for k in ('license', 'seat', 'issued', 'expires'))
                    or not 1 <= grant['seat'] <= 3):
                raise LicenseError('invalid')
            if grant['installation'] != self.registration_id():
                raise LicenseError('device')
            now = time.time()
            if now < grant['issued']:
                raise LicenseError('clock')
            if now >= grant['expires']:
                raise LicenseError('expired')
            return grant
        except (InvalidSignature, ValueError, TypeError, KeyError, RecursionError):
            raise LicenseError('invalid') from None

    def check(self):
        try:
            with (self.home / 'annual.license').open(encoding='ascii') as stream:
                return self.verify(stream.read(2049))
        except FileNotFoundError:
            raise LicenseError('inactive') from None
        except (OSError, ValueError):
            raise LicenseError('configuration') from None

    def activate(self, code):
        code = code.strip()
        grant = self.verify(code)
        try:
            previous = self.check()
        except LicenseError:
            previous = None
        if previous and previous['expires'] > grant['expires']:
            raise LicenseError('shorter')
        try:
            with tempfile.NamedTemporaryFile(dir=self.home, delete=False) as tmp:
                tmp.write(code.encode('ascii'))
            try:
                os.replace(tmp.name, self.home / 'annual.license')
            finally:
                Path(tmp.name).unlink(missing_ok=True)
        except OSError:
            raise LicenseError('configuration') from None
        return grant
