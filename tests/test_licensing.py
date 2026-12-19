import concurrent.futures
import hashlib
from pathlib import Path
import sys
import threading

import pytest

from licensing.__main__ import init, server
from licensing.store import Denied, Store

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'viewer/lib'))
from p4vasp.pilot import Client, LicenseError


def test_atomic_limit(tmp_path):
    db = Store(tmp_path / 'seats.db')
    number, key = db.issue()

    def allocate(i):
        try:
            return db.activate(key, hashlib.sha256(str(i).encode()).hexdigest())
        except Denied as exc:
            assert str(exc) == 'limit'
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        assert len([n for n in pool.map(allocate, range(10)) if n]) == 3
    assert db.records() == [(number, 0, 3)]
    db.release(number, db.seats(number)[0])
    assert db.records() == [(number, 0, 2)]


def test_online_only(tmp_path):
    home = tmp_path / 'issuer'
    init(home)
    with server(home, 0) as service:
        thread = threading.Thread(target=service.serve_forever, daemon=True)
        thread.start()
        try:
            number, key = service.store.issue()
            clients = [Client(home / 'pilot.pub', tmp_path / str(i), service.server_port) for i in range(4)]
            first, second, third, fourth = clients
            with pytest.raises(LicenseError, match='invalid'):
                first.request('activate', 'invalid')
            for client in clients[:3]:
                grant = client.request('activate', key)
                assert client.request('check')['seat'] == grant['seat']
                assert client.request('activate', key)['seat'] == grant['seat']
            assert all(key.encode() not in f.read_bytes() for f in tmp_path.rglob('*') if f.is_file())
            with pytest.raises(LicenseError, match='limit'):
                fourth.request('activate', key)
            first.request('release')
            with pytest.raises(LicenseError, match='inactive'):
                first.request('check')
            fourth.request('activate', key)
            init(tmp_path / 'other')
            third.public = tmp_path / 'other' / 'pilot.pub'
            with pytest.raises(LicenseError, match='untrusted'):
                third.request('check')
            service.store.revoke(number)
            with pytest.raises(LicenseError, match='inactive'):
                second.request('check')
            with pytest.raises(LicenseError, match='invalid'):
                second.request('activate', key)
        finally:
            service.shutdown()
            thread.join()
    with pytest.raises(LicenseError, match='offline'):
        second.request('check')
