"""The object the GUI holds for one calculation folder."""
from dataclasses import dataclass, field

from p4vasp.ai.providers import ProviderError, make_provider
from p4vasp.ai.tools import ToolBox


@dataclass
class Reply:
    text: str
    tool_calls: list = field(default_factory=list)   # (name, arguments, is_error)
    error: str = ''                                   # shown instead of text when set
    written: list = field(default_factory=list)       # files the tools wrote (relative to the folder)


class Assistant:
    """ask(text) -> Reply.  confirm(tool, arguments) -> bool asks the user before a file changes.

    Blocking: the GUI runs ask() in a worker thread and shows the Reply when it returns.
    """

    def __init__(self, settings, folder, confirm, provider=None, interface=None):
        self.settings = settings.validate()
        self.toolbox = ToolBox(folder, interface)
        self.confirm = confirm
        self.provider = provider or make_provider(settings)

    def ask(self, text):
        if not self.settings.enabled:
            return Reply('', error='The AI assistant is off. Turn it on in Settings.')
        start = len(self.toolbox.written)
        try:
            answer, calls = self.provider.ask(text, self.toolbox, self.confirm)
        except ProviderError as error:
            return Reply('', error=str(error), written=self._written(start))
        return Reply(answer, calls, written=self._written(start))

    def _written(self, start):
        paths = []
        for group in self.toolbox.written[start:]:
            paths.extend(p for p in group if p not in paths)
        return paths
