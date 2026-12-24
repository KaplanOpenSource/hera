# RAG status - plan

Issue: #543 (follows `plans/ui/LLM_STATUS_PLAN.md`)

## Goal

Settings shows the RAG state below the LLM model lines, only when it applies.

## Limits

- The RAG code is tested by another team. We do not change it.
- It only has `GET /health`, which answers `{"status": "ok", "model": "llama3"}`.
- While it builds its index on first start, its server is not up yet. So we cannot show index progress.

## Server

1. Read `RAG_API_URL` (compose sets `http://rag:8765`). Not set: no RAG.
2. On each `/llm/status` call, ask the RAG's `/health` with a short connect timeout.
3. Add a `rag` part to the `/llm/status` answer:
   - not set: `"rag": null`,
   - no answer: `"rag": { "up": false, "model": null }`,
   - up: `"rag": { "up": true, "model": "llama3" }`.

## Client

Settings, one line below the model lines:

- `rag` is null: nothing,
- not up: `RAG: not running yet (it may still be building its index)`,
- up, and its model is ready in Ollama: `RAG: ready, uses llama3`,
- up, but its model is not ready: `RAG: ready, but its model phi3 is not downloaded`.

Keep asking every 2 s while the RAG is not up, the same as while a model downloads.

## Tests

- Server: against a fake RAG `/health` (not set, no answer, up).
- Client: each of the four lines above.

## Open questions

- Should Settings keep asking forever when the RAG never comes up? Or stop after a while?
  - Decided: keep asking every 2 s while the RAG is not up, but only while Settings is open. The status lines live in the Settings dialog and stop asking when it closes.
