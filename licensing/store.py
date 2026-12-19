"""Local ledger of annual purchases and up to three installation IDs per purchase."""
from contextlib import closing
from datetime import datetime, timezone
import json
import re
import sqlite3
import time


class Denied(Exception):
    pass


def anniversary(start):
    date = datetime.fromtimestamp(start, timezone.utc)
    try:
        end = date.replace(year=date.year + 1)
    except ValueError:  # February 29
        end = date.replace(year=date.year + 1, day=28)
    return int(end.timestamp())


class Store:
    def __init__(self, path):
        self.path = path
        with closing(sqlite3.connect(path)) as db:
            # Preserve any old online pilot data without granting annual licenses for it.
            db.executescript("""
                CREATE TABLE IF NOT EXISTS purchases(
                    id INTEGER PRIMARY KEY, issued INTEGER NOT NULL, expires INTEGER NOT NULL);
                CREATE TABLE IF NOT EXISTS registrations(
                    purchase INTEGER NOT NULL, installation TEXT NOT NULL, seat INTEGER NOT NULL,
                    PRIMARY KEY(purchase, installation), UNIQUE(purchase,seat),
                    CHECK(seat BETWEEN 1 AND 3));
            """)

    def issue(self):
        now = int(time.time())
        end = anniversary(now)
        with closing(sqlite3.connect(self.path)) as db, db:
            row = db.execute('INSERT INTO purchases(issued,expires) VALUES(?,?)', (now, end))
            return row.lastrowid, end

    def records(self):
        with closing(sqlite3.connect(self.path)) as db:
            return db.execute("""SELECT id, expires, count(installation) FROM purchases
                LEFT JOIN registrations ON purchase=id GROUP BY id ORDER BY id""").fetchall()

    def register(self, number, installation):
        if not re.fullmatch('[0-9a-f]{32}', installation):
            raise Denied('Invalid registration ID')
        with closing(sqlite3.connect(self.path)) as db, db:
            db.execute('BEGIN IMMEDIATE')
            row = db.execute('SELECT issued,expires FROM purchases WHERE id=?', (number,)).fetchone()
            if not row:
                raise Denied('Unknown purchase')
            issued, expires = row
            if not issued <= time.time() < expires:
                raise Denied('Purchase is outside its annual term')
            seats = dict(db.execute('SELECT installation,seat FROM registrations WHERE purchase=?',
                                    (number,)))
            if installation not in seats:
                if len(seats) >= 3:
                    raise Denied('All three registrations are in use')
                seats[installation] = len(seats) + 1
                db.execute('INSERT INTO registrations VALUES(?,?,?)',
                           (number, installation, seats[installation]))
            grant = dict(product='q-robot-annual-v1', license=number, seat=seats[installation],
                         installation=installation, issued=issued, expires=expires)
            return json.dumps(grant, separators=(',', ':')).encode()
