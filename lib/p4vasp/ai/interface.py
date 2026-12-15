"""The p4vasp window as AI tools: find a function, open it, read what the window shows.

Shared by V1 and V2 (no GTK here).  The GUI passes an adapter with three methods:
  commands() -> list of dict(id=str, label=str, group=str, keywords=str)
  run(command_id) -> str      does what a click on that menu item / Ctrl+K entry does
  state() -> dict             open file, atoms, frame, selection, current page ...
V2 lists its Ctrl+K functions, V1 its menu bar.  The adapter is called from the assistant's
worker thread; :func:`in_main_thread` runs a function in the GTK main loop and waits.
Opening a function writes nothing to disk; its own dialogs still ask the user.
"""
import threading

MAX_RESULTS = 40


def in_main_thread(schedule, function, timeout=60):
    """Run function() through schedule (GLib.idle_add) and return its result or raise its error."""
    done, box = threading.Event(), {}

    def call():
        try:
            box['value'] = function()
        except Exception as error:  # reported to the model as a tool error
            box['error'] = error
        finally:
            done.set()
        return False
    schedule(call)
    if not done.wait(timeout):
        raise TimeoutError('The window did not answer in time.')
    if 'error' in box:
        raise box['error']
    return box.get('value')


def find(commands, query):
    words = (query or '').lower().split()
    rows = []
    for command in commands:
        text = ' '.join(str(command.get(k, '')) for k in ('label', 'group', 'keywords', 'id')).lower()
        if all(word in text for word in words):
            rows.append({k: command[k] for k in ('id', 'label', 'group')})
    if not words:
        groups = {}
        for row in rows:
            groups[row['group']] = groups.get(row['group'], 0) + 1
        return {'groups': groups, 'functions': rows[:MAX_RESULTS], 'more': max(0, len(rows)-MAX_RESULTS),
                'hint': 'Search with words from a label or group to see more.'}
    return {'functions': rows[:MAX_RESULTS], 'more': max(0, len(rows)-MAX_RESULTS)}
