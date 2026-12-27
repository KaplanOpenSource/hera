# LLM chat - Step 1 plan (chat panel, answers only)

Issue: #543. Main plan: `plans/ui/LLM_CHAT_PLAN.md`.

## The chat tab

- A button in the header opens the chat.
- The chat opens as a tab in the details tabset, like the other dock tabs.
- Only one chat tab. If it is open, the button just selects it.
- The tab has a prompt box at the bottom and the results above it.

## Phase 1 - Search only, no LLM

1. Server: `POST /llm/chat` with the question (first named `/llm/search`).
   It calls the RAG `/search` with `no_llm=true` and returns the found pieces as JSON.
   The server reads the RAG address from `RAG_API_URL`.
2. Client: a new chat tab kind, opened by the header button.
3. Client: the user types a question. The tab shows the pieces as a table
   (score, source, section, type, excerpt). The table is always shown.
4. If the RAG is down, show a clear message (the LLM status already knows this).

Done when: the user asks a question and sees the matching doc pieces.

## Phase 1.5 - Foldable pieces

1. Client: the pieces table can be folded. It starts open.

Done when: the user can fold and unfold the table.

## Phase 2 - LLM answer, word by word

1. The RAG is not changed. The Hera server uses what it has today:
   `POST /search` with `no_llm=true` for the pieces, then `GET /stream?q=...` for the words.
   So the search runs twice. That is accepted for now.
2. Server: `POST /llm/chat` gets the `llm` flag, and streams instead of one JSON reply.
   Each message is a small JSON on its own line: pieces, a word, done, or an error.
   It sends the pieces first. When `llm` is true and pieces were found, it reads the RAG `/stream`
   (`data: <word>` lines, then `[DONE]` or `[ERROR: ...]`) and sends each word on.
   It always streams, so the client reads every answer the same way.
3. Known limit: if the LLM writes `[DONE]` as a word, the answer ends there. Words with line breaks are kept.
   Phase 2.5 removes this limit.
4. Client: show the pieces, then the answer as it comes in.
   The pieces table now starts folded.
5. Client: a "Stop" button that ends the stream.

Done when: the answer shows up word by word under the pieces.

## Phase 2.5 - One RAG call for pieces and words

1. RAG: add a new `POST /chat`. Only add it; change nothing else in the RAG.
   `GET /stream` stays exactly as it is, for the docs page.
2. `POST /chat` searches once. It sends the pieces, then the LLM words, then done.
   Each message is a small JSON on its own line, the same as `/llm/chat` sends:
   `{"kind":"pieces"}`, `{"kind":"token","text":"..."}`, `{"kind":"done"}`, or `{"kind":"error"}`.
3. The end is a JSON `done`, not the text `[DONE]`. So an LLM word `[DONE]` no longer ends the answer.
   The `done` message stays: without it, a broken connection looks like a finished answer.
4. Server: `/llm/chat` calls `POST /chat` instead of `/search` plus `GET /stream`.
   It passes the messages on almost as they are. The SSE splitter is no longer needed.

Done when: the RAG searches only once per question.

## Phase 3 - Add the project details

The detailed plan: `plans/ui/LLM_CHAT_PHASE3_PLAN.md`.

1. Server: build a short summary of the open project
   (toolkits, documents by type and name, settings). No document data.
2. RAG: `/stream` accepts this summary and puts it in the prompt next to the question.
3. Client: send the open project name with the question.

Done when: "This is a risk project, what should I do now?" gets an answer about this project.

## Open questions

- How big may the project summary be before the prompt gets too long?
