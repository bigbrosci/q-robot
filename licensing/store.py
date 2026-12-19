"""Private issuer records. Each new installation consumes one of three seats."""
from contextlib import closing
import hashlib
import re
import secrets
import sqlite3
import time


class Denied(Exception):
    """Public error code safe to return to the viewer."""


def digest(key):
    return hashlib.sha256(key.strip().upper().encode('ascii')).hexdigest()


class Store:
    def __init__(self, path):
        self.path = path
        with closing(sqlite3.connect(path)) as db:
            db.executescript("""
                CREATE TABLE IF NOT EXISTS licenses(
                    id INTEGER PRIMARY KEY, digest TEXT UNIQUE NOT NULL,
                    revoked INTEGER NOT NULL DEFAULT 0);
                CREATE TABLE IF NOT EXISTS seats(
                    seat INTEGER PRIMARY KEY AUTOINCREMENT, license INTEGER NOT NULL REFERENCES licenses(id),
                    installation TEXT NOT NULL, last_seen INTEGER NOT NULL,
                    UNIQUE(installation));
            """)

    def issue(self):
        key = 'QR-' + '-'.join(secrets.token_hex(4).upper() for _ in range(4))
        with closing(sqlite3.connect(self.path)) as db, db:
            row = db.execute('INSERT INTO licenses(digest) VALUES(?)', (digest(key),))
            return row.lastrowid, key

    def revoke(self, number):
        with closing(sqlite3.connect(self.path)) as db, db:
            if not db.execute('UPDATE licenses SET revoked=1 WHERE id=?', (number,)).rowcount:
                raise Denied('unknown')

    def records(self):
        with closing(sqlite3.connect(self.path)) as db:
            return db.execute("""SELECT id, revoked, count(installation) FROM licenses
                LEFT JOIN seats ON license=id GROUP BY id ORDER BY id""").fetchall()

    def activate(self, key, installation):
        if not isinstance(key, str) or not key.isascii() or not isinstance(installation, str) or not re.fullmatch('[a-f0-9]{64}', installation):
            raise Denied('invalid')
        with closing(sqlite3.connect(self.path)) as db, db:
            # Serialize count + allocation, including across issuer processes.
            db.execute('BEGIN IMMEDIATE')
            row = db.execute('SELECT id FROM licenses WHERE digest=? AND revoked=0',
                             (digest(key),)).fetchone()
            if not row:
                raise Denied('invalid')
            number, = row
            current = db.execute('SELECT license FROM seats WHERE installation=?', (installation,)).fetchone()
            if current and current != row:
                db.execute('DELETE FROM seats WHERE installation=?', (installation,))
            seats = db.execute('SELECT installation FROM seats WHERE license=?', (number,)).fetchall()
            if (installation,) not in seats and len(seats) >= 3:
                raise Denied('limit')
            db.execute('''INSERT INTO seats(license,installation,last_seen) VALUES(?,?,?)
                       ON CONFLICT(installation) DO UPDATE SET last_seen=excluded.last_seen''',
                       (number, installation, int(time.time())))
            seat, = db.execute('SELECT seat FROM seats WHERE license=? AND installation=?',
                               (number, installation)).fetchone()
            return number, seat

    def seats(self, number):
        with closing(sqlite3.connect(self.path)) as db:
            return [row[0] for row in db.execute('SELECT seat FROM seats WHERE license=?', (number,))]

    def release(self, number, seat):
        with closing(sqlite3.connect(self.path)) as db, db:
            if not db.execute('DELETE FROM seats WHERE license=? AND seat=?', (number, seat)).rowcount:
                raise Denied('unknown')

    def check(self, installation, release=False):
        with closing(sqlite3.connect(self.path)) as db, db:
            db.execute('BEGIN IMMEDIATE')
            row = db.execute("""SELECT license, seat FROM seats JOIN licenses ON licenses.id=seats.license
                                WHERE installation=? AND revoked=0""", (installation,)).fetchone()
            if not row:
                raise Denied('inactive')
            if release:
                db.execute('DELETE FROM seats WHERE seat=?', (row[1],))
            else:
                db.execute('UPDATE seats SET last_seen=? WHERE seat=?', (int(time.time()), row[1]))
            return row
