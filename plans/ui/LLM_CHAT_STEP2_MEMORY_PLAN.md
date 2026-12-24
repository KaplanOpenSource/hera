# LLM chat memory - plan

Issue: #543 (Step 2 of `plans/ui/LLM_CHAT_PLAN.md`)

## Goal

Follow-up questions like "and after that?" work.

## Client

1. Keep the chat in a store: a plain list of question and answer pairs, per project.
   Plain data makes "save chats" (see Later) a small change.
2. Show all pairs in the chat tab, not only the last answer.
3. A "New chat" button clears the chat. (Changed by `plans/ui/LLM_CHAT_TABS_PLAN.md`: it opens a new chat tab.)
4. Opening another project starts a new chat. (Changed by the tabs plan: it closes all chat tabs.)
5. Send the earlier pairs with each new question. Old answers go as text only.
6. Each pair in the chat keeps its own token numbers (guesses, live count, Ollama counts) and shows its token line.
   They live in the store next to the pair, but are not sent to the server.

## Server

1. Pass the earlier pairs on to the RAG. The server keeps no chat.

## RAG

1. Search the doc pieces with all questions in the chat, not just the current one.
   - One search per question, then merge the results.
   - Drop repeats, keep the best scores. On a tie, the newest question wins.
   - Keep the usual number of pieces (`top_k`).
2. Add an "Earlier chat" block to the prompt: old questions and answer text.
   No old pieces. The project details go in once, for the current question.
3. Limit by tokens: drop the oldest pairs until the prompt fits (`PromptBudget`).
4. Add the history size to the prompt estimate, and show it in the token line.

## Choices

- No hard cap on pairs. The token limit is the only limit.
- When old pairs are dropped, the RAG says how many pairs it sent, and the client shows "Older messages not sent".

## Later (not now)

- Many chats, each in its own tab (client only). See `plans/ui/LLM_CHAT_TABS_PLAN.md`.
- Keep the chat after a page refresh. See `plans/ui/LLM_CHAT_SAVE_PLAN.md`.
