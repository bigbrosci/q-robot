# Annual offline licensing pilot

Q-Robot checks a signed registration locally each time it opens. No license
server or internet connection is required. Install `cryptography>=41` in both
the issuer and viewer Python environments. Ordinary Community use needs neither
the library nor a registration.

## Try it on one computer

From the checkout, run `python -m licensing demo`. Copy the entire temporary
code beginning with `QR1-` from the terminal, open **Activate** below **Support** and
choose **Paste**, then **Activate**. Settings → General shows the expiry in UTC. Normal demo exit
removes the temporary purchase, issuer and client files. Use the steps below
to test repeated launches.

## Register a purchase

1. On the operator's computer, run `python -m licensing init` **once**.
   Keep a private backup of `~/.qrobot-pilot-issuer`, including the signing
   key and SQLite ledger. An existing pilot issuer can reuse these files.
   Previous online pilot records do not confer annual access.
2. Give the customer only the public verification file `pilot.pub` from
   that directory through a trusted channel. On the viewer computer set
   `QROBOT_PILOT_PUBLIC_KEY` to its absolute path for every launch. For
   a local macOS test in a terminal, run the following.

   ```sh
   export QROBOT_PILOT_PUBLIC_KEY="$HOME/.qrobot-pilot-issuer/pilot.pub"
   bin/qr
   ```

3. The customer opens **Activate**, selects **Copy ID** in step 2 and
   sends it to the operator. The ID is derived from a random installation
   token and contains no hardware serial number or calculation data.
4. After confirming payment separately, the operator runs
   `python -m licensing issue` once per purchase. Save the purchase number
   with the order. The year starts immediately at issuance. Use
   `python -m licensing list` to see purchase numbers, expiries and counts.
5. For each installation run `python -m licensing register NUMBER ID` on
   the operator's computer. Replace NUMBER with the same purchase number
   and ID with the customer's 32-character registration ID. Return the
   printed code privately. Repeating an ID reprints its code without
   consuming another slot. A fourth distinct ID is refused.
6. The customer selects **Paste** and then **Activate** in step 5. Restarting with the
   same verification file checks the stored registration offline. All three
   installations expire together at the next UTC anniversary. February 29
   purchases expire February 28 at the same time the following year.

## Renewal and limits

A startup reminder appears in the final 30 days. Use Settings → General →
Renew Professional to paste an updated code. The first launch at or after
expiry shows the renewal dialog. Cancel keeps Structure available. An open
session continues until closed.

The separate License Manager extends an active subscription from its existing
expiry and keeps the same registered IDs. Regenerate a code per installation.
After expiry, the manager starts a fresh term. The standalone pilot command
`python -m licensing issue` always starts a separate term immediately.
Do not mix the two ledgers for a customer.

Keep the client directory `~/.qrobot-pilot-client` private. Deleting it
loses the installation identity. Copying it can duplicate that identity.
The pilot trusts the local clock and counts installations, not physical
devices. There is no remote revocation or seat transfer during a term.
Keep one authoritative issuer ledger to enforce the three-registration cap.

This is an opt-in desktop pilot. It does not process payments, secure existing
public source or restrict CLI tools. Commercial distribution still requires
review of the inherited licenses and a trusted distribution of the public key.
