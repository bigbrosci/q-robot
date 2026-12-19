import concurrent.futures
from datetime import datetime, timezone
from pathlib import Path
import sys
from unittest.mock import patch

import pytest

from licensing.__main__ import init, register
from licensing.store import Denied, Store, anniversary

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'viewer/lib'))
from p4vasp.pilot import Client, LicenseError


def test_atomic_limit(tmp_path):
    db = Store(tmp_path / 'seats.db')
    number, end = db.issue()

    def allocate(i):
        try:
            return db.register(number, f'{i:032x}')
        except Denied as exc:
            assert 'three' in str(exc)
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        assert len([n for n in pool.map(allocate, range(10)) if n]) == 3
    assert db.records() == [(number, end, 3)]


def test_offline_year(tmp_path):
    home = tmp_path / 'issuer'
    init(home)
    db = Store(home / 'licenses.sqlite3')
    client = Client(home / 'pilot.pub', tmp_path / 'client')
    other = Client(home / 'pilot.pub', tmp_path / 'other')
    start = int(datetime(2024, 2, 29, 10, 20, tzinfo=timezone.utc).timestamp())
    with patch('time.time', return_value=start):
        number, end = db.issue()
        assert end == datetime(2025, 2, 28, 10, 20, tzinfo=timezone.utc).timestamp()
        assert anniversary(end) == datetime(2026, 2, 28, 10, 20, tzinfo=timezone.utc).timestamp()
        code = register(home, number, client.registration_id())
        assert register(home, number, client.registration_id()) == code
        assert client.activate(code)['seat'] == 1
        with pytest.raises(LicenseError, match='device'):
            other.activate(code)
        with pytest.raises(LicenseError, match='invalid'):
            client.activate(code[:10] + ('A' if code[10] != 'A' else 'B') + code[11:])
        assert client.check()['expires'] == end
    with patch('time.time', return_value=start - 1), pytest.raises(LicenseError, match='clock'):
        client.check()
    with patch('time.time', return_value=end - 1):
        assert other.activate(register(home, number, other.registration_id()))['expires'] == end
        assert Client(client.public, client.home).check()['license'] == number
        assert db.records() == [(number, end, 2)]
    with patch('time.time', return_value=end):
        with pytest.raises(LicenseError, match='expired'):
            client.check()
        with pytest.raises(Denied):
            register(home, number, other.registration_id())
        renewal, new_end = db.issue()
        assert client.activate(register(home, renewal, client.registration_id()))['expires'] == new_end
        assert client.check()['license'] == renewal


def test_early_renewal(tmp_path):
    from p4vasp.pilot import renewal_due
    home = tmp_path / 'issuer'
    init(home)
    db = Store(home / 'licenses.sqlite3')
    client = Client(home / 'pilot.pub', tmp_path / 'client')
    installation = client.registration_id()
    first, end = db.issue()
    original = register(home, first, installation)
    grant = client.activate(original)
    with patch('time.time', return_value=end - 30 * 86400 - 1):
        assert not renewal_due(grant)
    with patch('time.time', return_value=end - 30 * 86400):
        assert renewal_due(grant)
        second, extended = db.issue()
        client.activate(register(home, second, installation))
        with pytest.raises(LicenseError, match='shorter'):
            client.activate(original)
        assert client.check()['expires'] == extended
