"""Conversations of the AI assistant, shared by the 1.x and V2 panels (no GTK).

Each calculation folder has a list of conversations (FolderChats); ``current`` is the one
the panel shows. A conversation holds its assistant (made on the first question), the
lines the panel shows and a change waiting for the user's confirmation.
"""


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
