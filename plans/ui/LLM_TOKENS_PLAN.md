# LLM token counter - plan

Issue: #543. Part of the chat tab, see `plans/ui/LLM_CHAT_STEP1_PLAN.md`.

## Goal

The chat tab shows how many tokens the LLM used for each answer.
Every number has a label that says what it is and where it comes from.

## Where the numbers come from

- Ollama sends the exact counts only once, in its last stream message (`done: true`):
  - `prompt_eval_count`: tokens in the prompt (instructions + doc pieces + question).
  - `eval_count`: tokens in the answer.
- `prompt_eval_count` can be missing (Ollama skips it when the prompt is cached). Then send null.
- Before the end, the client counts the word messages it got. Ollama sends about one token per message.
  So this live count is close, not exact.

## Steps

1. RAG (`hera/utils/rag/search.py`): add a new function that streams from Ollama
   and also gives the last message's counts. Do not change `_ollama_generate`, `GET /stream` or `/search`.
2. RAG (`hera/utils/rag/serve.py`), `POST /chat` only: use the new function.
   Before `done`, send one more line:
   `{"kind":"usage","prompt_tokens":N,"answer_tokens":M}`.
   Only when the LLM ran.
3. Server (`ui/server/rag_chat.py`): add `USAGE` to `RagMessageKind`. Lines already pass through.
   Fake RAG (`ui/server/tests/fake_rag.py`): can send a usage line.
4. Client (`ServerApi.ts`): add `LlmChatKind.Usage` and the two fields to `LlmChatMessage`.
5. Client (`ChatPanel.tsx`): a small line of numbers under the answer, each with its label:
   - while it streams and after: `Answer tokens, counted in the browser (about): N`,
   - at the end, from Ollama:
     - `Prompt tokens, from Ollama: N`,
     - `Answer tokens, from Ollama: M`,
     - `Total tokens, from Ollama: N + M`.
   - A missing prompt count shows `unknown`, and the total is not shown.
   - Reset all numbers on a new question.

## Tests

- RAG: `hera/tests/unit/test_utils_rag_serve.py`, the usage line comes before done; none without the LLM.
- Server: `ui/server/tests/test_rag_chat.py`, the usage line passes on.
- Client: a new file `ui/client/tests/chatTokens.test.tsx` for the live count, the end numbers, and a missing prompt count.
- Run only these files, plus `npx tsc --noEmit`. No full vitest suite and no vite build.

## Phase 2 - The RAG guesses the prompt size first

Ollama sends nothing while it reads the prompt. So the user sees no number until the answer starts.

1. Labels: drop "(instructions + doc pieces + question)" from the prompt label.
2. RAG (`POST /chat` only): build the prompt, then send right after the pieces, before calling Ollama:
   `{"kind":"prompt_estimate","prompt_tokens":N}`, with N = prompt length in characters / 4, rounded up.
   About 4 characters per token for English text. Only when the LLM will run.
3. Server: add `PROMPT_ESTIMATE` to `RagMessageKind`. Fake RAG can send it.
4. Client: add `LlmChatKind.PromptEstimate`. Show it at once:
   `Prompt tokens, guessed by the RAG (about): N`. It stays after Ollama's exact numbers come.
   Reset on a new question.
5. Tests: the same three test files as above.

## Phase 3 - Show the numbers in a small table

Replace the label lines in `ChatTokens.tsx` with a small MUI table (size small), under the answer.

|        | Guess (about)          | Real (from Ollama) |
|--------|------------------------|--------------------|
| Prompt | RAG guess              | Ollama prompt      |
| Answer | counted in the browser | Ollama answer      |
| Total  | sum of the two guesses | sum of the two     |

- A number not here yet shows `-`. A prompt count Ollama skipped shows `unknown`.
- A total shows only when both its numbers are there; else `-`.
- The table shows once any number is there. Reset on a new question, as now.
- Tests: update `ui/client/tests/chatTokens.test.tsx`. No change on the server or the RAG.

## Phase 4 - A nicer, smaller token table

The numbers matter less than the answer, so the table should be small and quiet.

1. A title above the table: `Token usage` (small caption, grey).
2. A thin border box around the title and the table (outlined, rounded corners, small padding).
3. Smaller: smaller font and less cell padding, grey text. Width fits the content, not the panel.
4. Tests: update `ui/client/tests/chatTokens.test.tsx` to check the title. No other change.

## Phase 5 - Turn the table on its side

|                   | Prompt | Answer | Total |
|-------------------|--------|--------|-------|
| Guess (about)     | ...    | ...    | ...   |
| Real (from Ollama)| ...    | ...    | ...   |

1. Rows are Guess and Real; columns are Prompt, Answer, Total. Same numbers and rules as before.
2. The `Token usage` title moves into the top-left cell, in bold. No title above the table anymore.
3. Keep the box, the small grey text and the fit-to-content width.
4. Tests: update `ui/client/tests/chatTokens.test.tsx`.

## Phase 6 - Styling fixes

1. Remove the padding inside the box around the table (the `p: 1` on the outlined Paper). Keep the border and the top margin.

## Phase 7 - One short line; the table on hover

1. Normally the box shows one short line: `Token usage: prompt + answer = total`.
   - Before Ollama's counts come, use the guesses (RAG prompt guess, browser answer count),
     and add `(about)`: `Token usage (about): 120 + 45 = 165`.
   - Once Ollama's counts come, use the real numbers: `Token usage: 130 + 47 = 177`.
   - A number not there yet shows `-`. A total shows only when both numbers are there, else `-`.
   - If Ollama skipped the prompt count, the prompt shows `unknown` and the total `-`.
2. Hovering over the box swaps the short line for the full table (Phase 5), in the same place. No tooltip.
   Leaving the box shows the short line again.
3. Keep the small grey style and the thin box.
4. Tests: update `ui/client/tests/chatTokens.test.tsx` for the line (guess, real, missing numbers)
   and for the table showing on hover.

## Phase 8 - No `-` for the answer before the first word

Before the first answer word, the line read `Token usage (about): 411 + - = -`. That looks broken.
The browser count is a real count that starts at 0, so show 0: `Token usage (about): 411 + 0 = 411`.
The same in the table's Guess row. Tests: update `ui/client/tests/chatTokens.test.tsx`.
