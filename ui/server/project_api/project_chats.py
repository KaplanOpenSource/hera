"""The saved LLM chats of one project, one JSON file per chat."""
from __future__ import annotations

import json
import os
import re
from typing import Any, Dict, List, Optional

from project_api.folder_state import folder_state
from project_api.folder_state_enum import FolderStateEnum

# The chat id form of the client's makeChatId: chat-YYYY-MM-DDTHH-MM-SS-mmm-XXXX.
CHAT_ID_PATTERN = re.compile(r"chat-\d{4}-\d{2}-\d{2}T\d{2}-\d{2}-\d{2}-\d{3}-[A-Z0-9]{4}")
CHATS_FOLDER = ".chats"
CHAT_EXTENSION = ".json"
# Files folder states where we may not save chats.
NO_SAVE_STATES = {FolderStateEnum.NO_FOLDER, FolderStateEnum.MISSING, FolderStateEnum.NOT_A_FOLDER,
                  FolderStateEnum.UNREADABLE}


class ProjectChats:
    """The chat folder under one project's files folder, and the chats in it.

    Lives for one request. An empty files folder means the project cannot save chats.
    """

    def __init__(self, filesDirectory: str, projectName: str):
        self.filesDirectory = filesDirectory
        self.projectName = projectName

    @staticmethod
    def is_chat_id(chatId: str) -> bool:
        """True when the id has the chat id form, so it cannot point outside the chat folder."""
        return bool(CHAT_ID_PATTERN.fullmatch(chatId))

    def can_save(self) -> bool:
        """True when the files folder is there and readable; we never make a missing one."""
        return folder_state(self.filesDirectory) not in NO_SAVE_STATES

    def chats_root(self) -> str:
        """The .chats folder in the files folder."""
        return os.path.join(self.filesDirectory, CHATS_FOLDER)

    def folder(self) -> str:
        """The project's own chat folder; a shared files folder gets a subfolder per project."""
        if os.path.basename(os.path.normpath(self.filesDirectory)) == self.projectName:
            return self.chats_root()
        return os.path.join(self.chats_root(), self.projectName)

    def path(self, chatId: str) -> str:
        return os.path.join(self.folder(), chatId + CHAT_EXTENSION)

    def chat_ids(self) -> List[str]:
        """The ids of the saved chats, newest first; other files are skipped."""
        if not self.filesDirectory or not os.path.isdir(self.folder()):
            return []
        ids = []
        for name in os.listdir(self.folder()):
            chatId = name[: -len(CHAT_EXTENSION)]
            if name.endswith(CHAT_EXTENSION) and self.is_chat_id(chatId) and os.path.isfile(self.path(chatId)):
                ids.append(chatId)
        # The id starts with its creation time, so sorting by id sorts by time.
        ids.sort(reverse=True)
        return ids

    def summaries(self) -> List[Dict[str, Any]]:
        """Each saved chat: its id, its first question as a title, and its number of turns."""
        answer = []
        for chatId in self.chat_ids():
            turns = self.read(chatId)["turns"]
            title = ""
            if turns and isinstance(turns[0], dict):
                title = str(turns[0].get("question", ""))
            answer.append({"chatId": chatId, "title": title, "turnCount": len(turns)})
        return answer

    def read(self, chatId: str) -> Optional[Dict[str, Any]]:
        """One saved chat, or None when there is none by this id."""
        if not self.filesDirectory or not self.is_chat_id(chatId) or not os.path.isfile(self.path(chatId)):
            return None
        with open(self.path(chatId)) as handle:
            return json.load(handle)

    def write(self, chatId: str, turns: List[Any]) -> None:
        """Write the whole chat, making the chat folders when needed."""
        os.makedirs(self.folder(), exist_ok=True)
        # Write aside, then swap in, so a reader never sees a half-written chat.
        partial = self.path(chatId) + ".partial"
        with open(partial, "w") as handle:
            json.dump({"turns": turns}, handle)
        os.replace(partial, self.path(chatId))

    def delete(self, chatId: str) -> bool:
        """Remove one chat file. Answers whether it was there."""
        if not self.filesDirectory or not self.is_chat_id(chatId) or not os.path.isfile(self.path(chatId)):
            return False
        os.remove(self.path(chatId))
        return True

    def remove_all(self) -> None:
        """Remove this project's chats, then its chat folder and .chats when they are empty."""
        for chatId in self.chat_ids():
            os.remove(self.path(chatId))
        for folder in (self.folder(), self.chats_root()):
            if self.filesDirectory and os.path.isdir(folder) and not os.listdir(folder):
                os.rmdir(folder)
