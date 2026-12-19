# Q-Robot local licensing pilot

Run from the repository root. Install `cryptography>=41` in both the issuer
and viewer Python environments. The Community viewer needs neither a server
nor that dependency. For the macOS setup in this checkout, the viewer uses
`viewer/.venv-macos/bin/python` by default.

## One-session demo

```sh
python -m licensing demo
```

Enter the temporary key printed in that terminal in any locked feature.
Activation loads all five panels. Settings → General shows the license
and seat numbers and lets you release this installation. The demo uses
a temporary database, signing key, port and client directory. They are
discarded on normal exit. Start a new demo to get a new test key.

## Test across launches

For a persistent local test, use the same user account and run the first
two commands only once. Keep the server running in the first terminal.

```sh
python -m licensing init
python -m licensing issue
python -m licensing serve
```

Save the displayed **test** key privately. It cannot be retrieved from the
database. In a second terminal in the repository, launch with the public
verification file. Repeat this launch command to check a saved installation.

```sh
QROBOT_PILOT_PUBLIC_KEY="$HOME/.qrobot-pilot-issuer/pilot.pub" bin/qr
```

After activation, reopening with that command requires a fresh server
response. Stop the server and reopen to verify Community fallback.
Restart the server and reopen to restore access. A normal `qr` launch
without pilot configuration always opens Community.

Use `python -m licensing list` to check license numbers, status and seat IDs.
For example, `python -m licensing release 1 2` releases seat 2 from license 1.
`python -m licensing revoke 1` permanently disables test license 1.
Release or revocation takes effect on the next launch. An open session
continues so users can save their work.

## Scope and limits

- This pilot binds to 127.0.0.1 only. Use only disposable keys on a trusted
  computer. Local HTTP is unencrypted. Never expose this test server to a
  network or use it for paying customers.
- The issuer stores key and installation token hashes in SQLite. Keep the
  entire private `~/.qrobot-pilot-issuer` directory outside version control.
  Only `pilot.pub` is intended for the viewer. The viewer keeps a random
  token in `~/.qrobot-pilot-client/installation`. Treat it as private.
- Three distinct installation tokens are allowed per license. Reusing a
  token consumes no extra seat. Copying a token duplicates the identity.
  Deleting it can orphan a seat. Release that seat by number if necessary.
  No hardware fingerprint, user documents or calculation data are sent.
- The viewer checks a signed response tied to a fresh request at startup.
  It saves no offline grant. This is a desktop workflow demonstration.
  Existing public source, command-line tools and license notices remain
  available. Review distribution rights and service design before any
  commercial rollout.
