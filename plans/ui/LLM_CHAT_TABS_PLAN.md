# LLM chat tabs - plan

Issue: #543. Main plan: `plans/ui/LLM_CHAT_PLAN.md`.

## Goal

Many chats at once, each in its own tab. Client only: nothing is saved, a refresh loses them.
Saving on the server comes later, see `plans/ui/LLM_CHAT_SAVE_PLAN.md`.

## Chat id

- Made by the client when the chat is created.
- `chat-` + the time with milliseconds + `-` + 4 random upper case letters or digits.
  Example: `chat-2026-12-07T10-15-00-123-A5H9`.
- The tab id is the chat id. It never changes. The later save uses it as the file name.

## Client

1. The chat store keeps many chats, by chat id. Each chat holds its pairs and their token numbers, as today.
2. Each chat tab shows one chat, found by the tab id.
3. "New chat" opens a new chat tab with a new chat id. The old tab stays.
4. The header chat button selects the last chat tab used, or opens a new one when none is open.
5. The tab name is "Chat" until the first question, then the start of that question (cut short).
6. Closing a chat tab drops that chat from the store.
7. Opening another project closes all chat tabs and empties the store.
8. Each tab keeps its own answer state (busy, stop, pieces), so one tab can stream while you read another.
