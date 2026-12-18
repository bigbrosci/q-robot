"""Conversations of the AI assistant, shared by the 1.x and V2 panels (no GTK).

Each calculation folder has a list of conversations (FolderChats); ``current`` is the one
the panel shows. A conversation holds its assistant (made on the first question), the
lines the panel shows and a change waiting for the user's confirmation.
"""
import os


class Conversation:
    def __init__(self, folder, number=1):
        self.folder = folder
        self.number = number
        self.assistant = None
        self.made_with = None   # settings the assistant was made with
        self.entries = []       # (kind, text): 'user', 'assistant', 'tool', 'error', 'note'
        self.busy = False
        self.pending = None     # dict(tool, arguments, event, answer) while a change waits

    def title(self, empty='(empty)'):
        """'2. first question…' for the conversation list."""
        first = next((text for kind, text in self.entries if kind == 'user'), '')
        first = ' '.join(first.split())
        return '%d. %s' % (self.number, (first[:40]+'…' if len(first) > 40 else first) or empty)


class FolderChats:
    """The conversations of one calculation folder."""

    def __init__(self, folder):
        self.folder = folder
        self.items = [Conversation(folder)]
        self.current = self.items[0]
        self.made = 1

    def new(self):
        """Start another conversation (an empty current one is reused); earlier ones stay."""
        if not self.current.entries:
            return self.current
        self.made += 1
        self.current = Conversation(self.folder, self.made)
        self.items.append(self.current)
        return self.current

    def choose(self, number):
        for item in self.items:
            if str(item.number) == str(number):
                self.current = item
                return item
        return None

    def delete(self, conversation):
        """Remove a conversation; the folder always keeps one."""
        if conversation in self.items:
            self.items.remove(conversation)
        if not self.items:
            self.made += 1
            self.items.append(Conversation(self.folder, self.made))
        if self.current not in self.items:
            self.current = self.items[-1]
        return self.current


# ---- copy and save a whole conversation -------------------------------------------------------
SPEAKERS = {'user': 'You', 'assistant': 'AI', 'tool': 'Tool', 'note': 'Note', 'error': 'Error'}


def transcript(conversation, model='', tr=lambda text: text, when=None):
    """The whole conversation as Markdown text (for Copy all and Save)."""
    import datetime
    when = when or datetime.datetime.now()
    lines = ['# %s' % tr('Q-Robot AI conversation'), '',
             '- %s: %s' % (tr('Folder'), conversation.folder),
             '- %s: %s' % (tr('Date'), when.strftime('%Y-%m-%d %H:%M'))]
    if model:
        lines.append('- %s: %s' % (tr('Model'), model))
    for kind, text in conversation.entries:
        text = str(text).rstrip()
        if kind in ('user', 'assistant'):
            lines += ['', '**%s:**' % tr(SPEAKERS[kind]), '', text]
        else:
            lines += [''] + ['> ' + line if line else '>' for line in ('%s: %s' % (tr(SPEAKERS.get(kind, kind)), text)).splitlines()]
    return '\n'.join(lines) + '\n'


def save(conversation, model='', tr=lambda text: text, when=None):
    """Write the conversation to <folder>/p4vasp_ai/chats/chat-YYYYMMDD-HHMMSS.md (never overwrites); returns
    the path.  1.18.3: chats have their own folder, apart from the structures."""
    import datetime
    from pathlib import Path
    from p4vasp.ai.layout import AI_FOLDER, CHAT_FOLDER
    when = when or datetime.datetime.now()
    if not conversation.folder:
        raise OSError('No calculation folder.')
    target = Path(conversation.folder)/AI_FOLDER/CHAT_FOLDER
    target.mkdir(parents=True, exist_ok=True)
    stem, n = 'chat-' + when.strftime('%Y%m%d-%H%M%S'), 1
    path = target/(stem + '.md')
    text = transcript(conversation, model, tr, when)
    while True:
        try:
            with path.open('x', encoding='utf-8', newline='\n') as handle:
                handle.write(text)
            return path
        except FileExistsError:
            n += 1
            path = target/('%s-%d.md' % (stem, n))


def chat_folder(folder, last):
    """The folder whose conversations to show for the current system's folder.

    1.18.1 (user request): a structure opened from the assistant's own output folder (p4vasp_ai and
    its subfolders) or from a direct subfolder of the folder in use (an NEB image 01/) keeps the
    conversation going instead of starting an empty one.  Other folders have their own
    conversations, as before.
    """
    if not (folder and last) or folder == last or not os.path.isdir(last):
        return folder
    try:
        relative = os.path.relpath(os.path.realpath(folder), os.path.realpath(last))
    except ValueError:  # different drives on Windows
        return folder
    parts = relative.split(os.sep)
    if parts[0] in ('.', '..') or not (parts[0] == 'p4vasp_ai' or len(parts) == 1):
        return folder
    return last
