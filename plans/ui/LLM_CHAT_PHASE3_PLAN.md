# LLM chat - Phase 3 plan (add the project details)

Issue: #543. Part of `plans/ui/LLM_CHAT_STEP1_PLAN.md`. Main plan: `plans/ui/LLM_CHAT_PLAN.md`.

Goal: the LLM knows what is in the open project, so its answer is about this project.

## Flow

```
Client {question, llm, projectName} -> /llm/chat (Hera server)
Hera server: reads the project, builds the summary
Hera server {query, llm, project} -> RAG POST /chat
RAG: search uses the question only; the prompt gets the pieces, the project, then the question
```

## Steps

1. Client: `/llm/chat` sends the open project's name with the question:
   `{question, llm, projectName}`.
2. Server: read the project's documents with `ProjectApi.documents()`
   (the same data `/projects/documents` serves).
3. Server: build the summary as normal JSON, compact (no spaces, no line breaks).
   - Top: the project name once, and its settings (the `<project>__config__` document).
   - Then one entry per document.
4. Server: keep only these fields per document:
   - the collection (Measurements, Simulations, Cache),
   - `type`,
   - `dataFormat`,
   - a short part of `desc`.
5. Server: drop these fields:
   - `_id`: a database id, no use to the LLM.
   - `projectName`: the same on every document; it is said once at the top.
   - `resource`: file paths or the data itself, can be huge.
6. RAG: `POST /chat` gets a new optional field `project` (text).
   It goes in the prompt between the found pieces and the question.
   The search still uses only the question.
   Only add to the RAG; do not change `GET /stream` or `/search`.

Done when: "This is a risk project, what should I do now?" gets an answer about this project.

Example summary (shown with line breaks here; sent compact):

```json
{"project":"RISK_DEMO",
 "settings":{"defaultCRS":2039},
 "documents":[
  {"collection":"Measurements","type":"ToolkitDataSource","dataFormat":"parquet","desc":{"datasourceName":"YAVNEEL"}},
  {"collection":"Cache","type":"MyResult","dataFormat":"JSON_dict","desc":{"param":1}}]}
```

## Why compact JSON

We measured a sample project with 30 documents (GPT-4's tokenizer, close to llama3's):

- CSV: 455 tokens. Shortest, but every row must have the same columns.
- JSON with field names in a top row and each row an array: 483 tokens.
- Normal JSON, compact: 710 tokens.
- YAML: 800 tokens. Fewer characters than JSON, but the spaces and dashes cost tokens.
- Normal JSON, indented: 1,206 tokens.

Normal compact JSON was picked: it is standard, and we do not invent a format.
What makes the summary small is which fields we keep, not the format.

## How to see the prompt

This prints the exact prompt the RAG sends to the LLM (today, without the project):

```
docker compose exec rag python -c "from hera.utils.rag.search import retrieve, _build_prompt; q = 'How do I add a datasource to a toolkit?'; print(_build_prompt(q, retrieve(q)))"
```

Use it to check how big the prompt is once the project is in it.

## Not decided yet

### How to cut `desc`

`desc` can be very big (workflows hold the whole graph).
Options: keep a few known keys per type, or cut it to a fixed length.

### Many documents of the same type

A project can have hundreds of cache documents.
Option: list each type once with a count, instead of one entry per document.

### The prompt size limit

- llama3 takes about 8,000 tokens in total: the prompt and the answer together.
- The RAG sends no `num_ctx` (Ollama's size setting) today.
  So Ollama uses its own default, 2,048 or 4,096 tokens, depending on its version.
- When the prompt is longer, Ollama cuts the start of it without a warning.
  The start is where the instructions are.
- The instructions plus 5 doc pieces may already be near that limit, before the project is added.
- Fix: the RAG sends `"options": {"num_ctx": ...}` to Ollama. The value comes from a setting.
  This changes `_ollama_generate` in `hera/utils/rag/search.py`.

### A bigger model

- `llama3` (8B): about 4.7 GB, takes 8,000 tokens.
- `llama3.1:8b`: about 4.9 GB, takes up to 128,000 tokens. Same speed class.
- Memory: about 5-6 GB for the model, plus about 1 GB per 8,000 tokens of `num_ctx`.
  So llama3.1 with 32,000 tokens needs about 9 GB.
- llama3 was never chosen on purpose. It is the default in `hera/utils/rag/config.py`
  since the first RAG commit.
- To switch: the compose file passes `RAG_OLLAMA_MODEL` only to the `rag` service.
  The Hera server (`ui/server/llm_download.py`) would still download llama3.
  Pass the same variable to the server too.

### Let the model ask (tool calling)

- There is no context outside the prompt. Everything the LLM uses counts toward the limit:
  the instructions, the doc pieces, the project, earlier messages. A system message counts too.
- Another way: give the LLM a tool to ask for project details, only when it needs them.
  Then the project is not sent up front.
- This needs a model that supports tools. llama3.1 does; llama3 does not.

### How small is small enough

How many tokens may the project summary take? It depends on `num_ctx` and the model above.

## Decided (2026-12-07)

These answer the open points above. Where they differ, this part wins.

### What goes in the summary

- One entry per document. No grouping by type.
- Nothing is cut: `desc` is sent whole, as normal JSON. Cutting may come later, chosen by the user.
- A big project is not shrunk. If the prompt is too big, it is not sent (see below).

### A switch to leave the project out

- The chat tab has a switch "Send project details", on by default.
- Off, or no open project: the client sends no `projectName`, and the server sends no `project`.
- Client sends `{question, llm, projectName?}`.

### The model's real size limit

- The Hera server asks Ollama `POST /api/show` for the model, on the first chat question, and keeps the answer.
  Not at server start: Ollama may not be up yet, or the model may still be downloading.
  The limit is the `model_info` key that ends in `.context_length` (8192 for llama3). Key missing: 2048.
  Ollama not reachable: keep nothing, ask again on the next question, and send no limit to the RAG.
- Same Ollama address and model name as `ui/server/llm_download.py` (`OLLAMA_HOST`, `RAG_OLLAMA_MODEL`).
- The server sends the RAG two numbers with the question:
  `num_ctx` (the limit) and `max_prompt_tokens` (the limit - 1000, room for the answer).
- The RAG passes `num_ctx` to Ollama as `options.num_ctx`, so Ollama uses the full limit, not its small default.
- The RAG has no `/api/show` call and no new settings.

### Too big: show an error, do not send

- Room for the answer: 1000 tokens, decided in the server. So the prompt may be at most 7192 for llama3.
- The RAG guesses the prompt size (length / 4, as now). Over `max_prompt_tokens`: it does not call Ollama.
  It sends the prompt guess, then an error: `The prompt is too big for this model (about N tokens, the limit is M). Turn off the project details or use a bigger model.`
- Without the two numbers, the RAG works as before: no `num_ctx`, no check.
- Known risk: the guess is rough, so a prompt just under the limit may still be cut by Ollama.

### Project tokens in the token box

- The `prompt_estimate` message gets a new field `project_tokens`: the project part's length / 4. Null without a project.
- Ollama gives no project count, so the project has only a guess.
- Short line: `Token usage (about): 411 (project 180) + 123 = 534`. Without a project, no `(project ...)` part.
- The table gets a `Project` column. Its Real cell is `-`.

### Where the code goes

- RAG (`hera/utils/rag/`), kept as small as we can: `ChatRequest` gets `project: Optional[str]`,
  `num_ctx: Optional[int]` and `max_prompt_tokens: Optional[int]`. The project is a string (compact JSON); the RAG does not read it. `_build_prompt` gets an optional `project`
  that goes between the pieces and the question; with no project, the prompt is exactly as today.
  Only `POST /chat` uses it. Do not change `GET /stream`, `/search` or `_ollama_generate`.
- Server (`ui/server/`): `LlmChatPayload` gets `projectName: Optional[str]`. A new class builds the summary
  from `ProjectApi.documents()`. `RagChat.stream` passes `project`, `num_ctx` and `max_prompt_tokens` on.
  A new class (own file) asks Ollama `/api/show` and keeps the limit.
- Client: the switch in `ChatPanel.tsx`; the open project from `useProjectStore`; `ServerApi.llmChat` sends `projectName`;
  `ChatTokens.tsx` and `ChatTokensTable.tsx` show the project guess.

### Tests

- RAG: `hera/tests/unit/test_utils_rag_serve.py` (project in the prompt, `num_ctx` passed to Ollama, too big gives the error and no Ollama call, no numbers works as before).
- Server: the `/api/show` class against a fake Ollama (found, key missing, not reachable, asked only once).
- Server: summary fields kept and dropped, `desc` whole, project passed to the RAG.
- Client: the switch, `projectName` sent or not, the project guess in the line and the table.
- Run only these files and `npx tsc --noEmit`. No full vitest suite and no vite build.

## Change (2026-12-07, later): the RAG owns the size limit

This replaces the server parts of "The model's real size limit" and "Too big" above.

1. `ModelContextLength` moves to `hera/utils/rag/model_context_length.py`. The RAG uses it in `POST /chat`.
   - It asks Ollama `POST /api/show` (`settings.ollama_base_url`, `settings.ollama_model`) on the first chat with the LLM, and keeps the answer per model.
   - Key ending in `.context_length`; missing key: 2048.
   - If Ollama fails, no try/except: the error goes to the chat stream like any other, and nothing is kept, so the next chat asks again.
   - The RAG sends the limit to Ollama as `options.num_ctx`.
   - Remove `ui/server/model_context_length.py`, its test, and its wiring in the server.
2. Room for the answer comes from the server as a request: `answer_room_tokens: Optional[int]` in the `/chat` body.
   - The server sends 1000 (a constant in `rag_chat.py`).
   - The RAG uses it: max prompt = limit - answer_room_tokens.
   - Not given: max prompt = limit - 1000 - 10% of the limit (about 6390 for llama3).
   - `num_ctx` and `max_prompt_tokens` leave the `/chat` body.
3. `_ollama_stream_with_usage` keeps the `with client.stream(` call over several lines, as before.
4. Tests: move the class tests to `hera/tests/unit/` with a fake Ollama `/api/show`. Update RAG and server chat tests.

## Change (2026-12-07, later): one class for the token numbers in the RAG

Move the token math out of `hera/utils/rag/serve.py` into a new class `PromptBudget` in `hera/utils/rag/prompt_budget.py`.

- It holds: the token guess (length / 4), the prompt and project guesses, the limit (from `ModelContextLength`),
  the answer room (given, or 1000 + 10% of the limit), the max prompt size, the "too big" check and its error text.
- The limit is asked only when needed, after the prompt guess is sent, as now.
- `/chat` only calls the class and sends its messages. What `/chat` sends does not change.
- `ModelContextLength` stays its own class.
- Tests: a new `hera/tests/unit/test_utils_rag_prompt_budget.py` for the math. `test_utils_rag_serve.py` keeps the stream tests.

## Change (2026-12-07, later): source for the 4 characters per token

- The comment on `PromptBudget.token_guess` gets a link that supports "about 4 characters per token for English text".

## Fix (2026-12-07): the new RAG test files fail when run alone

- `test_utils_rag_model_context_length.py` and `test_utils_rag_prompt_budget.py` import `hera.utils.rag`, which needs `qdrant_client`.
  Only `test_utils_rag_serve.py` stubs the RAG stores, so the new files pass only after it. In CI (no RAG packages; files run in name order) they fail.
- Fix: move the stub of the RAG stores to one shared place used by all three files, without changing what the tests check.

## Change (2026-12-07, later): no 10%

- When the server sends no `answer_room_tokens`, the RAG keeps 1000 tokens for the answer. No extra 10%.

## Change (2026-12-07, later): split the prompt guess into its parts

The prompt is made of three parts: the question with the instructions, the doc pieces, and the project.

1. RAG: the `prompt_estimate` message gets `pieces_tokens`: the guess (length / 4) of the doc pieces as they sit in the prompt.
   `PromptBudget` computes it. The question + instructions part is not sent; the client gets it as prompt - pieces - project.
2. Short line while working (guesses):
   `Token usage (about): 1121 (121 + 200 + 800) + 47 = 1168`, i.e. prompt (question + instructions, pieces, project) + answer = total.
   Without a project: `(121 + 200)`, only two parts.
3. Short line once Ollama's counts come: `Token usage: 1155 + 47 = 1202`. No parts: Ollama does not split the prompt.
4. Table columns: Prompt, Question + instructions, Pieces, Project, Answer, Total.
   Guess row: all guesses. Real row: Prompt, Answer, Total from Ollama; the three parts are `-`.
   Without a project, the Project cells are `-`.
5. Tests: RAG (`pieces_tokens` in the estimate), server fake RAG if needed, client line and table.

## Change (2026-12-07, later): one-word column name

- The table column `Question + instructions` becomes `Question`. It still holds the question with the instructions.

## Change (2026-12-07, later): show the parts inside Prompt in the table

- One header row, as now: Prompt, Question, Pieces, Project, Answer, Total. No double header.
- The three part columns (Question, Pieces, Project), header and cells, get a lighter color (theme `text.disabled`),
  so they read as parts of Prompt. No hard-coded colors.
- The short line does not change.
