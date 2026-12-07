# LLM chat save - plan

Issue: #543 (a "Later" item of `plans/ui/LLM_CHAT_PLAN.md`)

Comes after `plans/ui/LLM_CHAT_TABS_PLAN.md` (many chats in tabs, client only).
It builds on that plan: the chat id, one tab per chat, and the chat store by chat id stay as they are.

## Goal

The chat stays after a page refresh. It lives on the server, in the project's files folder.
Chats are not Hera documents. They get their own "Chats" part in the left panel.

## Where

- One JSON file per chat: `<project folder>/.chats/<chat id>.json`.
- When the folder's last part is not the project name (for example `/app`), add the project name:
  `/app/.chats/<project name>/<chat id>.json`. So projects that share a folder do not mix their chats.
- The file name is the chat id from the tabs plan, plus `.json`.
  Example: `chat-2026-12-07T10-15-00-123-A5H9.json`.
- The file holds the chat's turns, as `ChatObj` keeps them (plain data): question, answer, tokens, pieces,
  answer state, error and pair counts. So each turn looks the same after a refresh.
- The token numbers are saved too. They cannot be worked out again later: the RAG and Ollama sent them,
  and the project and the RAG index may have changed since.
- The file has no chat id inside: the file name is the id.
- The server checks that `turns` is a list. It does not check inside a turn.
- The token numbers get a shorter shape: `estimate` (from the RAG, plus the live answer count) and `real` (from Ollama).
  `ChatTurnTokens` changes to this same shape, so the file holds the turns just as `ChatObj` keeps them.

Sample file:

```json
{
  "turns": [
    {
      "question": "What datasources does this project have?",
      "answer": "The project has two datasources: YAVNEEL and ...",
      "tokens": {
        "estimate": { "prompt": 1830, "pieces": 1200, "project": 410, "history": 0, "answer": 96 },
        "real": { "prompt": 1795, "answer": 98 }
      },
      "pieces": [ { "...": "one RAG piece, as the server sent it" } ],
      "answerState": "done",
      "error": null,
      "sentPairs": 0,
      "promptPairs": 0
    }
  ]
}
```

## Server

1. Find the chat folder from the project's files folder (rules above).
2. `GET /llm/chats/{project}`: the chats in the project's chat folder, newest first,
   and whether the project can save (item 6).
   Each item: chat id, first question (as a title), number of turns. Files that do not match the chat id form are skipped.
3. `GET /llm/chats/{project}/{chat id}`: one chat by its id, or 404.
   Check the id matches the chat id form, so it cannot point outside the chat folder.
4. `PUT /llm/chats/{project}/{chat id}`: write the whole chat (create or replace). Same id check.
   Make the folders when needed.
5. `DELETE /llm/chats/{project}/{chat id}`: remove the chat file, or 404. Same id check.
6. The project "can save" only when its files folder is there and is a folder we can read
   (folder state not `noFolder`, `missing`, `notAFolder` or `unreadable`). We do not make a missing folder.
7. Chats count as files in `folder_state`, so a folder with chats is "has files".
   Bulk project delete then never removes chats without asking.
8. Deleting a project removes its own chat folder only when "delete files" is on.
   Then it removes `.chats` too when it is empty, so the empty files folder can still be removed.

## Client

What changes from the tabs plan:

1. On opening a project, list its chats (server item 2). Do not open any chat tab by itself.
2. After each answer ends (done, error, failed, cut or stopped), save the whole chat.
3. Closing a chat tab drops its turns from the store, but the saved file and its list item stay.
   When its answer is still running, it stops first, saves the chat, and only then drops the turns.
   A chat that was never saved leaves the list on close.
4. When the project cannot save, show a small warning above the prompt box:
   "This chat is kept in memory only. It is not saved." Such chats still work as in the tabs plan.
5. A "Chats" part in the left panel, under the repositories. It lists the chats by first question.
   A click opens the chat in its own tab, or selects its tab when it is open (tab id = chat id).
   It has a "+" new chat icon button next to its title, like the repositories.
6. A "Delete chat" icon button in the chat tab, on the row of the project switch. It asks the user first.
   Then it calls the same `deleteChat(chatId)`: the file is deleted, the chat leaves the store list,
   and its tab closes like any removed chat. The list has no delete buttons.

### Design

- The store has one list of chats by chat id. Each chat has its title and question count,
  and its turns only while its tab is open. A new chat that is not saved yet is in the list too.
- A chat tab holds only its chat id. It reads its turns from the store, and loads them from the server when missing.
- When a tab closes, `ProjectLayout` already gets the notice. It tells the store to drop that chat's turns.
- The chats list opens chats like the tree opens documents: it calls the tree's `onSelectItem(chat id)`.
  `ProjectLayout` sees the id is a chat id (it starts with `chat-`) and opens or selects the chat tab.
- A deleted chat closes its tab like a deleted document does (`closeMissingDocuments`): the layout closes chat tabs
  whose chat is no longer in the store list.
- No React context for the layout.
- No chat handlers go through `LayoutPanel`, `TabRenderContext`, `TreeTab` or `ProjectTreeView`.
  Keep the chat feature in its own code; shared layout code must not know about chats.

### Who owns what

- `LayoutModel` does only generic tab work and never names chats: open or select a tab (next to a given tab,
  or in the details panel), close a tab, rename a tab, list the tabs of one kind.
  On a layout reset it keeps the tabs of kinds that ask to be kept, not "chat tabs" by name.
- `ProjectLayout` does no chat work. It only passes on generic events: a tab was closed, a tab was selected,
  an item id was picked (`onSelectItem`), the header chat button was pressed. Each is one call into chat code.
  For close and select it asks the tab's kind (`tabForId`), so `ChatTab` handles its own tabs.
- Chat code (under `components/chat/`, `io/savedChats.ts`, `useChatStore`) owns the rest:
  where a chat tab opens, the last chat tab used, tab names from the first question, closing tabs of removed chats,
  stop-save-drop on tab close, the save listener, and what happens when the project changes.

## Tests

The subagents choose the tests. Cover the server routes, the folder rules and the client save and load, reasonably.

## Later

- Hide the `.chats` folder in the project files view.
