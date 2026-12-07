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

## Client

What changes from the tabs plan:

1. On opening a project, list its chats (server item 2), then open the newest one in a tab.
   On load, a turn saved as Running becomes Stopped (a `ChatObj` method).
2. After each answer ends (done, error, cut or stopped), save the whole chat.
3. Closing a chat tab drops it from the store, but the saved file stays.
4. When the project cannot save, show a small warning above the prompt box:
   "This chat is kept in memory only. It is not saved." Such chats still work as in the tabs plan.
5. A "Delete chat" button in the chat tab. It asks first, deletes the file, and closes the tab.
6. A "Chats" part in the left panel, under the repositories. It lists the saved chats (server item 2), by first question.
   A click opens the chat in its own tab, or selects its tab when it is open (tab id = chat id).
   The list updates after a save or a delete.
